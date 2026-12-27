"""Exhaustive symbolic examples and independent coverage/direction audits."""
import argparse
from collections import Counter,defaultdict
import csv
import gzip
from itertools import combinations,product
import os
from pathlib import Path
import re
import struct
import subprocess
import sys
from tempfile import TemporaryDirectory

from port_counts import SOURCE, DATA, ROOT, compile_cpp, check, rows

HEADER = 'edge a b c d ab ac bc u'.split()


def mapping(folder,panel):
    ref = 'nuclear' if panel.startswith('z24') else 'onekp' if panel.startswith('onekp') else 'chen'
    reg = list(rows(folder/f'{ref}-registry.tsv'))
    inputs = {r['sample']:int(r['entry']) for r in reg}
    anchors = {r['anchor']:int(r['entry']) for r in reg if r['anchor']}
    peers = defaultdict(list)
    for r in rows(folder/f'{panel}.tsv'):
        e = int(r['optima'])
        peers[e].append((int(r['query']),inputs[r['sample']]))
    local = {e:[i for _,i in sorted(items)] for e,items in peers.items()}
    size = len(reg)+len(list(rows(DATA/SOURCE[panel]/'outgroups.tsv')))
    whole = (1<<size)-1
    sub = defaultdict(int)
    result = {}
    for r in reversed(list(rows(folder/f'{ref}-tree.tsv'))):
        k = int(r['edge'])
        if r['sample']:
            sub[k] |= 1<<(anchors[r['sample']]-1)
        lower = sub[k]
        for leaf in local.get(k,()):
            sub[k] |= 1<<(leaf-1)
        if len(local.get(k,()))>=2:
            result[k] = whole^sub[k],lower,local[k]
        sub[int(r['parent'])] |= sub[k]
    return size,result


# For a direct comparison on large panels, fix d and root each observed
# topology there. The telescoping LCA formula counts AB|CD by summing
# a_i b_i (c_parent(i) - c_i) over all nonroot vertices i.
def probe(tree,colour,accum):
    parent = [0]
    sub = [0]
    k = tip = 0
    for part in re.findall(r'\d+|[()]',tree):
        if part==')':
            sub[parent[k]]+=sub[k]
            k=parent[k]
        elif part=='(':
            parent.append(k)
            k=len(parent)-1
            sub.append(0)
        else:
            code=colour[int(part)]
            if code<0:
                tip=len(parent)
                code=0
            sub[k]+=code
            parent.append(k)
            sub.append(code)
    total=sub[1]
    if not tip or not total & (1<<64):
        return
    prev=below=0
    while tip:
        p=parent[tip]
        old=sub[tip]
        parent[tip]=prev
        sub[tip]=total-below
        prev=tip
        below=old
        tip=p
    # Four disjoint 16-bit channels for U,D,local 2,local 3.
    for i,p in enumerate(parent):
        if not sub[p] & (1<<64):
            continue
        z=sub[i]
        if not z:
            continue
        x=[(z>>s)&65535 for s in (0,16,32,48)]
        if z & (1<<64):
            w=sub[p]-z
            diff=[(w>>s)&65535 for s in (0,16,32,48)]
            for (a,b),v in accum.items():
                v[1]+=x[a]*diff[b]
                v[2]+=x[b]*diff[a]
        else:
            for (a,b),v in accum.items():
                v[0]+=x[a]*x[b]


def full(panel,positions,folder):
    n,groups=mapping(positions,panel)
    check(n<=32768,'unexpected label count')
    selected=max(groups,key=lambda e:(len(groups[e][2]),-e)) if groups else None
    test={}
    if selected and len(groups[selected][2])>=4:
        up,down,query=groups[selected]
        colour=[0]*(n+1)
        for i in range(1,n+1):
            bit=1<<(i-1)
            if bit & up:
                colour[i]=1
            if bit & down:
                colour[i]=1<<16
        for j,i in enumerate(query[:4]):
            colour[i]=(1<<(32+16*j)) if j<3 else -1
        test={k:[0]*3 for k in combinations(range(4),2)}
    masks=[]
    for r in rows(DATA/SOURCE[panel]/'topologies.tsv.gz'):
        tree=r['tree']
        buf=bytearray((n+7)//8)
        for x in re.findall(r'\d+',tree):
            i=int(x)-1
            buf[i//8]|=1<<(i%8)
        masks.append(int.from_bytes(buf,'little'))
        if test:
            probe(tree,colour,test)
    count=zero=probes=0
    types=Counter()
    with gzip.open(folder/f'{panel}.tsv.gz','rt',encoding='ascii') as f:
        check(next(f).rstrip('\n').split('\t')==HEADER,'header')
        for edge in sorted(groups):
            up,down,query=groups[edge]
            upper=[(up&m).bit_count() for m in masks]
            lower=[(down&m).bit_count() for m in masks]
            weights=[upper,lower,[a*b for a,b in zip(upper,lower)]]
            hit=[0,0]+[sum(1<<i for i,m in enumerate(masks) if m & (1<<(s-1))) for s in query]
            for a,b,c,d in combinations(range(len(query)+2),4):
                *key,x,y,z,u=map(int,next(f).split())
                check(key==[edge,a,b,c,d] and min(x,y,z,u)>=0,(panel,key))
                ix=hit[c]&hit[d]
                if b>=2:
                    ix &= hit[b]
                if a>=2:
                    total=(ix&hit[a]).bit_count()
                    kind=4
                else:
                    kind=2 if b==1 else 3
                    w=weights[2 if b==1 else a]
                    total=0
                    while ix:
                        low=ix & -ix
                        total+=w[low.bit_length()-1]
                        ix-=low
                check(x+y+z+u==total,(panel,key,total,x,y,z,u))
                if test and edge==selected and (c,d)==(4,5):
                    check(test[a,b]==[x,y,z],(panel,key,test[a,b],x,y,z))
                    probes+=1
                types[kind]+=total
                count+=1
                zero+=not total
        check(f.read()=='','trailing records')
    print(panel,'all rows',count,'empty',zero,'2/3/4',*(types[i] for i in (2,3,4)),
          'probe edge',selected,'keys',probes,flush=True)


def contraction(a,b,positions,folder):
    # Only compare a key if its query labels AND BOTH external sets are
    # identical in the two placement scenarios.
    n,left=mapping(positions,a)
    m,right=mapping(positions,b)
    check(n==m,'different domains')
    same={k for k,g in left.items() if g==right.get(k)}
    def records(panel):
        with gzip.open(folder/f'{panel}.tsv.gz','rt',encoding='ascii') as f:
            next(f)
            for line in f:
                vals=tuple(map(int,line.split()))
                if vals[0] in same:
                    yield vals[:5],vals[5:]
    count=loss=0
    for (key,x),(k,y) in zip(records(a),records(b),strict=True):
        check(key==k and sum(x)==sum(y) and all(i>=j for i,j in zip(x[:3],y[:3])),
              ('contraction',a,b,key,x,y))
        count+=1
        loss+=y[3]-x[3]
    print(a,b,'same groups',len(same),'rows',count,'new unresolved',loss,flush=True)


# The six queries have intentionally scrambled entry numbers. The two
# additional queries below/above edge 2 must be counted as port observations.
SAMPLE = [(2,4),(3,2),(2,6),(3,0),(2,1),(4,0),(2,3),(5,5),(5,0),(0,0)]
PORTS = [(8,9,10),(2,4,6),(5,),(7,),(1,),(3,)]


def add_leaf(tree,leaf):
    if isinstance(tree,tuple):
        yield tree+(leaf,)
        for i,child in enumerate(tree):
            yield tree[:i]+((child,leaf),)+tree[i+1:]
            for new in add_leaf(child,leaf):
                yield tree[:i]+(new,)+tree[i+1:]


def shapes(leaves):
    # Every unrooted tree comes from a unique predecessor by deleting
    # the last leaf and suppressing any resulting degree-two vertex.
    if len(leaves)==3:
        yield tuple(leaves)
    else:
        for t in shapes(leaves[:-1]):
            yield from add_leaf(t,leaves[-1])


def distances(tree):
    paths={}
    def walk(t,p):
        if isinstance(t,int):
            paths[t]=set(p)
        else:
            for i,child in enumerate(t):
                walk(child,p+[(id(t),i)])
    walk(tree,[])
    return {(i,j):len(paths[i]^paths[j]) for i in paths for j in paths}


def oracle(tree,totals):
    dist=distances(tree)
    count=0
    for key,cell in totals.items():
        sides=[[i for i in PORTS[k] if (i,i) in dist] for k in key]
        for a,b,c,d in product(*sides):
            scores=[dist[a,b]+dist[c,d],dist[a,c]+dist[b,d],dist[b,c]+dist[a,d]]
            check(scores.count(max(scores))>=2,'bad tree')
            cell[3 if min(scores)==max(scores) else scores.index(min(scores))]+=1
            count+=1
    return count


def send(binary,trees,cells):
    header='10 5 '+str(len(trees))+'\n0 1 2 2 1\n'+''.join(f'{e} {q}\n' for e,q in SAMPLE)
    packet=header+''.join(str(t).replace(' ','')+';\n' for t in trees)
    result=subprocess.check_output([binary,cells],input=packet,text=True).splitlines()
    check(result[0].split()==HEADER,'test header')
    return [tuple(map(int,line.split())) for line in result[1:]]


def small(binary):
    from port_counts import unique_edge
    for text in ('','1,2','1-2','2,2','0','6'):
        try:
            unique_edge(dict(panel='toy',query=1,optima=text,optima_edges='1',unique_projected='1'),5)
        except ValueError:
            continue
        raise AssertionError(text)
    check(unique_edge(dict(panel='toy',query=1,optima='4',optima_edges='1',unique_projected='1'),5)==4,
          'ordinary unique edge')
    groups=[[] for _ in range(37)]
    for n,expected in [(3,1),(4,4),(5,26),(6,236),(7,2752)]:
        sample=[1,5,8,3,2,7,10][:n]
        generated=list(shapes(sample))
        check(len(generated)==expected,n)
        for i,t in enumerate(generated):
            groups[(i*11+n)%len(groups)].append(t)
    # All missing-leaf patterns on four observed terminals and all four
    # resolutions (including the unresolved star) for each.
    for i,labels in enumerate(combinations(range(1,11),4)):
        for j,t in enumerate(shapes(labels)):
            groups[(i+j*7)%len(groups)].append(t)
    groups.extend([[(1,2,3)], [tuple(range(1,11))],
                   [((5,7),(1,3),((2,8),6),4,9,10)],
                   [((1,4),(8,6),(2,3),(5,7),9,10)]])
    checks=0
    cells=binary.parent/'toy.u32'
    for trees in groups:
        total={q:[0]*4 for q in combinations(range(6),4)}
        scratch=bytearray()
        for tree in trees:
            per_tree={q:[0]*4 for q in total}
            checks+=oracle(tree,per_tree)
            for q,values in per_tree.items():
                scratch.extend(struct.pack('<4I',*values))
                for j,v in enumerate(values):
                    total[q][j]+=v
        expected=[(2,*q,*cell) for q,cell in total.items()]
        got=send(binary,trees,cells)
        check(cells.read_bytes()==scratch,'per-locus stream disagrees with direct quartet enumeration')
        check(got==expected,('small',got,expected))
    print('small',len(groups),'batches',sum(map(len,groups)),'trees',checks,'quartets',flush=True)


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--positions',type=Path,default=DATA/'positions/g10')
    cli.add_argument('--folder',type=Path,default=ROOT/'.work/ports/g10')
    cli.add_argument('--panel',action='append',choices=SOURCE)
    cli.add_argument('--small-only',action='store_true')
    opt=cli.parse_args()
    if os.getpriority(os.PRIO_PROCESS,0)<19:
        os.setpriority(os.PRIO_PROCESS,0,19)
    csv.field_size_limit(sys.maxsize)
    work=ROOT/'.work/ports'
    work.mkdir(exist_ok=True,parents=True)
    with TemporaryDirectory(dir=work) as temp:
        small(compile_cpp(Path(temp)))
    if not opt.small_only:
        for panel in opt.panel or SOURCE:
            full(panel,opt.positions,opt.folder)
        for a,b in [('chen','chen50'),('onekpraw','onekp'),('z24raw','z24cut'),
                    ('z24retained','z24')]:
            if not opt.panel or (a in opt.panel and b in opt.panel):
                contraction(a,b,opt.positions,opt.folder)


if __name__=='__main__':
    main()
