"""Synthetic-only audit. Rebuild every legal candidate, then compare edge splits."""
from collections import Counter
import argparse
from itertools import combinations
import os
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from check_port_counts import shapes

ROOT=Path(__file__).resolve().parents[1]


def require(ok,detail):
    if not ok:
        raise AssertionError(detail)


def references(lo,n):
    if n==1:
        yield lo
    else:
        for k in range(1,n):
            for a in references(lo,k):
                for b in references(lo+k,n-k):
                    yield a,b


def index(tree):
    nodes=[None]
    rows=[]
    def visit(t,p):
        k=len(nodes)
        nodes.append(t)
        rows.append((p,t if isinstance(t,int) else 0))
        if isinstance(t,tuple):
            for child in t:
                visit(child,k)
    visit(tree,0)
    return nodes,rows


def splits(tree):
    """Unrooted splits coded by directed descendant sets, either side allowed."""
    edges=[]
    def visit(t):
        if isinstance(t,int):
            return 1<<t
        mask=sum(visit(child) for child in t)
        edges.append(mask)
        return mask
    all_tips=visit(tree)
    return [i for i in range(all_tips.bit_length()) if all_tips>>i&1],edges


def resolution(edges,mask):
    for edge in edges:
        pair=edge&mask
        if pair.bit_count()==2:
            return min(pair,pair^mask)
    return 0


def observations(genes):
    counts=Counter()
    for gene in genes:
        tips,edges=splits(gene)
        for labels in combinations(tips,4):
            mask=sum(1<<x for x in labels)
            pair=resolution(edges,mask)
            if pair:
                counts[mask,pair]+=1
    return counts


def candidates(nodes,rows,x):
    pos=rows[nodes.index(x)-1][0]
    def rebuild(t,edge):
        if t==x:
            return None
        if isinstance(t,int):
            sub=t
        else:
            children=[rebuild(c,edge) for c in t]
            sub=next(c for c in children if c is not None) if None in children else tuple(children)
        return (x,sub) if t==nodes[edge] else sub
    return pos,{i:rebuild(nodes[1],i) for i in range(1,len(nodes)) if rows[i-1][0]!=pos}


def audit(binary,table,tree,bound,queries,genes,block=0):
    nodes,rows=index(tree)
    n=(len(nodes))//2
    seq=[f'{bound} {len(rows)}',*(f'{p} {x}' for p,x in rows),
         str(len(queries)),' '.join(map(str,queries))]
    seq.extend(f'L{i} '+str(t).replace(' ','')+';' for i,t in enumerate(genes))
    packet='\n'.join(seq)+'\n'
    cmd=[binary,'--table',table]
    if block:
        cmd.extend(['--columns',str(block)])
    stdout=subprocess.check_output(cmd,input=packet,text=True)
    if block:
        require(stdout==subprocess.check_output([binary],input=packet,text=True),'blocking changes output')
    answers=stdout.splitlines()
    require(answers[0]=='tip\toriginal\tbest\tgain\tgap' and len(answers)==1+len(queries),'header or width')
    actual=[list(map(int,line.split('\t'))) for line in table.read_text().splitlines()]
    require(len(actual)==len(rows) and all(r[0]==i and len(r)==len(queries)+1
                                          for i,r in enumerate(actual,1)),'table dimensions')
    obs=observations(genes)
    tested=0
    for j,x in enumerate(queries):
        original,options=candidates(nodes,rows,x)
        scores={}
        for edge,candidate in options.items():
            # A fixed exterior subtree may add constant agreements.
            _,cuts=splits((candidate,*range(n+1,bound+1)))
            scores[edge]=sum(w for (mask,pair),w in obs.items() if resolution(cuts,mask)==pair)
            tested+=1
        require(set(splits(options[original])[1])==set(splits(tree)[1]),'original reconstruction')
        for i,row in enumerate(actual,1):
            expected=scores.get(i,scores[original])-scores[original]
            require(row[j+1]==expected,(tree,x,i,row[j+1],expected))
        ranked=sorted(set(scores.values()),reverse=True)
        best=','.join(str(i) for i,s in scores.items() if s==ranked[0])
        gap=str(ranked[0]-ranked[1]) if len(ranked)>1 else ''
        expected=[str(x),str(original),best,str(ranked[0]-scores[original]),gap]
        require(answers[j+1].split('\t')==expected,(answers[j+1],expected))
    return tested


def run(binary,table):
    batches=trees=checked=0
    def test(t,bound,queries,genes,block=0):
        nonlocal batches,trees,checked
        checked+=audit(binary,table,t,bound,queries,genes,block)
        trees+=len(genes)
        batches+=1
    # All labelled unrooted topologies and all masks of at least three tips
    # for six possible labels. Split into asymmetric pools to avoid cancellation.
    pools=[[] for _ in range(7)]
    serial=0
    for n,k in [(3,1),(4,4),(5,26),(6,236)]:
        for labels in combinations([6,1,4,2,5,3],n):
            choices=list(shapes(labels))
            require(len(choices)==k,'shape enumeration')
            for choice in choices:
                pools[serial%7].append(choice)
                serial+=1
    require(serial==472,serial)
    for n in range(2,6):
        for t in references(1,n):
            for k,pool in enumerate(pools):
                test(t,6,list(range(n,0,-1)),pool,2 if k==0 else 0)
    # No exterior. Also test each quartet individually on four ingroup
    # leaves plus an exterior, without any chance of cancellation.
    test(((1,2),(3,4)),4,[3,1,4,2],list(shapes((4,2,1,3))),1)
    for labels in combinations(range(1,6),4):
        for gene in shapes(labels):
            test((1,((2,3),4)),5,[2,4,1,3],[gene])
    test(((1,(2,3)),(4,5)),8,[1,5,3],[(2,3,4),(1,2,3,4,5,6,7,8)],1)
    test(((1,(2,3)),(4,5)),8,[1,5,3],[(1,(3,4),(5,(6,7)),8),((2,5),(3,6),7,8)],1)
    start='5 5\n0 0\n1 1\n1 0\n3 2\n3 3\n'
    for bad in ['0','2 1 1 L (1,2,3);','1 4 L (1,2,3);','1 1','1 1 L (1,2,3); L (1,2,4);',
                '1 1 L (1,1,3);','1 1 L (1,2,6);','1 1 L ((1,2),3);']:
        proc=subprocess.run([binary],input=start+bad+'\n',text=True,capture_output=True)
        require(proc.returncode==1 and not proc.stdout,bad)
    print('batches',batches,'tree appearances',trees,'legal moves',checked,'invalid packets',8)


def scale(binary):
    n,q=9512,2111
    bound=n+12
    packet=[f'{bound} {2*n-1}']
    def build(lo,hi,parent):
        pos=len(packet)
        if lo==hi:
            packet.append(f'{parent} {lo}')
            return str(lo)
        packet.append(f'{parent} 0')
        mid=(lo+hi)//2
        return '('+build(lo,mid,pos)+','+build(mid+1,hi,pos)+')'
    tree=build(1,n,0)
    packet.append(str(q)+' '+' '.join(str(1+4*i) for i in range(q)))
    packet.append('synthetic ('+tree+','+','.join(str(i) for i in range(n+1,bound+1))+');')
    cmd=[binary]
    if os.uname().sysname=='Darwin':
        cmd=['/usr/bin/time','-l',binary]
    output=subprocess.check_output(cmd,text=True,input='\n'.join(packet)+'\n')
    rows=output.splitlines()[1:]
    require(len(rows)==q,'scale row count')
    for j,r in enumerate(rows):
        x,p,o,g,h=r.split('\t')
        require(int(x)==1+4*j and p==o and g=='0' and int(h)>0,'scale original')
    print(q,'unique original')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--scale',action='store_true',help='also run a large synthetic tree')
    args=parser.parse_args()
    if os.getpriority(os.PRIO_PROCESS,0)<19:
        os.setpriority(os.PRIO_PROCESS,0,19)
    with TemporaryDirectory() as temp:
        binary=Path(temp)/'poly_regraft'
        subprocess.run(['c++','-std=c++17','-Wall','-Wextra','-O3',ROOT/'tools/poly_regraft.cpp','-o',binary],
                       check=True)
        run(binary,Path(temp)/'table')
        if args.scale:
            scale(binary)
