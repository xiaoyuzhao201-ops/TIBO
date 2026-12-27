"""Independent target-rooted triple audit of the primary transfer panel."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
import csv
import gzip
import hashlib
import io
import json
from math import comb,fsum
import os
from pathlib import Path
import re
import subprocess
import sys
from tempfile import TemporaryDirectory

ROOT=Path(__file__).resolve().parents[1]
DATA=ROOT/'data'
WORK=ROOT/'.work/transfer-independent'
LOCI=('4471','4954')
KEYS=('same','conflict','unresolved')


def check(ok,detail):
    if not ok:
        raise ValueError(detail)


def rows(path):
    with (gzip.open if path.suffix=='.gz' else open)(path,'rt',encoding='utf8',newline='') as f:
        yield from csv.DictReader(f,delimiter='\t')


def registry(folder):
    # Re-derive the accepted-name groups without importing the classifier.
    excluded={r['wcvp_id'] for r in rows(DATA/'parent_audit.tsv')}
    by_name=defaultdict(list)
    valid=set()
    for path in ('taxonomy/wcvp_names','reference/additional'):
        for r in rows(DATA/(path+'.tsv.gz')):
            key=r['plant_name_id']
            species=r['taxon_rank']=='Species' and key not in excluded
            if species and r['taxon_status']=='Accepted':
                valid.add(key)
            by_name[r['taxon_name']].append(r['accepted_plant_name_id'] if species and
                                             r['taxon_status'] in ('Accepted','Synonym') else '')
    def accepted(name):
        keys=by_name[name]
        if len(keys)!=1 or keys[0] not in valid or not re.fullmatch('[A-Z][a-z-]+ [a-z][a-z-]+',name):
            return ''
        return '' if name.split()[1] in 'sp spp spec unknown indet cf aff nov hybrid undetermined'.split() else keys[0]
    roster={(r['genealogy'],r['sample']):(r['record'],r['unit']) for r in rows(DATA/'extent/roster.tsv.gz')}
    groups=defaultdict(lambda:[[],[]])
    sides=[]
    for idx,stem in enumerate(('kew4/kew4','genetic/nuclear')):
        label={r['sample']:r['scientific_name'] for r in rows(DATA/(stem+'_samples.tsv.gz'))}
        side={}
        for r in rows(DATA/(stem+'.tsv.gz')):
            x=r['sample']
            if not x:
                continue
            record,unit=roster['gen.'+stem.split('/')[1],x]
            code=accepted(label[x])
            side[x]=(str(len(side)+1),record,unit,label[x],code)
            if code:
                groups[code][idx].append(x)
        check(len({r[2] for r in side.values()})==len(side),'nonunique within-study unit')
        sides.append(side)
    ka,zb=sides
    common=[(r['kew'],r['nuclear']) for r in rows(DATA/'paired-loci/materials.tsv')]
    right={v[2]:x for x,v in zb.items()}
    check(len(common)==7401 and set(common)=={(k,right[v[2]]) for k,v in ka.items() if v[2] in right},
          'shared identities')
    contrast=[]
    ambiguous=[]
    for code in sorted(groups,key=int):
        a,b=groups[code]
        if not a or not b or {ka[k][2] for k in a}&{zb[z][2] for z in b}:
            continue
        if len(a)==len(b)==1:
            contrast.append((a[0],b[0]))
        else:
            ambiguous.append((code,','.join(a),','.join(b)))
    check(ambiguous==[(r['accepted'],r['kew4'],r['nuclear']) for r in rows(folder/'nonunique.tsv')],'ambiguous')
    both=[unit for k,z in contrast for unit in (ka[k][2],zb[z][2])]
    set_blocked=set(both)
    kept=[p for p in common if ka[p[0]][2] not in set_blocked]
    check(set(common)-set(kept)=={(r['kew'],r['nuclear']) for r in rows(folder/'removed.tsv')},'removed')
    print('controls kept names ambiguous name_units repeated',len(common),len(kept),len(contrast),len(ambiguous),
          len(set_blocked),[u for u,v in Counter(both).items() if v>1],flush=True)
    for mode,pairs,limit in [('controls',common,len(common)),('contrast',kept+contrast,len(kept))]:
        table=list(rows(folder/(mode+'.tsv')))
        for i,(obs,(k,z)) in enumerate(zip(table,pairs,strict=True),1):
            check(obs['pair']==str(i) and obs['kind']==('control' if i<=limit else 'name_only'),i)
            for x,key,short,side in [(k,'kew','k',ka),(z,'nuclear','z',zb)]:
                check(obs[key]==x and tuple(obs[short+s] for s in ('','_record','_unit','_name','_accepted'))==side[x],
                      (mode,i,x))
        yield mode,table,limit


def graph(text):
    # Negative internal IDs. No LCA table or preorder numbering.
    adj=defaultdict(list)
    stack=[]
    v=0
    for token in re.findall(r'[()]|[0-9]+',text):
        if token==')':
            stack.pop()
            continue
        if token=='(':
            v-=1
            node=v
        else:
            node=int(token)
        if stack:
            adj[stack[-1]].append(node)
            adj[node].append(stack[-1])
        if token=='(':
            stack.append(node)
    check(not stack,'tree parse')
    return adj


def root(adj,x):
    order=[x]
    parent={x:None}
    for i in order:
        for j in adj[i]:
            if j!=parent[i]:
                parent[j]=i
                order.append(j)
    return order,parent


def triple(left,right,k,z,shared):
    # Orient both trees at the target. Every other retained leaf is a control.
    order,p=root(right,z)
    n=len(shared)
    size=Counter(shared.values())
    resolved=0
    for v in reversed(order[1:]):
        size[p[v]]+=size[v]
    check(size[z]==n and k not in shared and z not in shared.values(),'target exclusion')
    for v in order[1:]:
        resolved+=comb(size[v],2)*(size[p[v]]-size[v])
    # For each left sibling pair X,Y store counts of X,Y inside each
    # right descendant set. Accumulate a,b across X and Y and a third
    # leaf outside X union Y in the right incoming-edge sibling set.
    walk,up=root(left,k)
    sets={}
    same=0
    for u in reversed(walk[1:]):
        if u in shared:
            v=shared[u]
            d={}
            while v is not None:
                d[v]=1
                v=p[v]
            sets[u]=d
        else:
            children=[sets.pop(i) for i in left[u] if i!=up[u] and i in sets]
            if not children:
                continue
            if len(children)==1:
                sets[u]=children[0]
                continue
            a,b=sorted(children,key=len)
            for v,x in a.items():
                y=b.get(v,0)
                if y and v!=z:
                    w=p[v]
                    outside=size[w]-size[v]-a[w]-b[w]+x+y
                    same+=x*y*outside
            for v,x in a.items():
                b[v]=b.get(v,0)+x
            sets[u]=b
    check(0<=same<=resolved<=comb(n,3),'triple bound')
    return same,resolved-same,comb(n,3)-resolved


def totals(dest,mode,people):
    markers={r['locus']:r for r in rows(dest/'markers.tsv')}
    check(len(markers)==353,'marker count')
    if mode=='controls':
        for prior in rows(DATA/'paired-loci/loci.tsv'):
            r=markers[prior['locus']]
            check((r['controls'],r['agreement'],r['conflict'],r['unresolved'])==
                  (prior['tips'],prior['same'],prior['conflict'],prior['unresolved']),'global labels')
    totals=defaultdict(Counter)
    focus=defaultdict(dict)
    for r in rows(dest/'selected.tsv'):
        loc,pair=r['locus'],r['pair']
        person=people[int(pair)-1]
        check(loc in markers and loc not in focus[pair] and person['kew']==r['kew'] and
              person['nuclear']==r['nuclear'],'focus row')
        if r['both']=='1':
            values=tuple(int(r[key]) for key in KEYS)
            n=int(markers[loc]['controls'])-int(person['kind']=='control')
            check(int(r['references'])==n and min(values)>=0 and sum(values)==comb(n,3),'focus count')
            focus[pair][loc]=values
        else:
            check(r['both']=='0' and not any(r[key] for key in (*KEYS,'references')),'focus absence')
            focus[pair][loc]=(0,0,0)
    check(len(focus)==(3 if mode=='controls' else 5),'focus sample size')
    for person,row in zip(people,rows(dest/'observations.tsv'),strict=True):
        check(person['pair']==row['pair'],'observation order')
        a,b,c=(int(row[key]) for key in KEYS)
        check(a+b+c==int(row['opportunities']),'opportunities')
        if row['pair'] in focus:
            obs=focus[row['pair']]
            check(obs.keys()==markers.keys() and tuple(map(sum,zip(*obs.values())))==(a,b,c),'focus integer sum')
            for key,weight,include in [('mean','loci',3),('mean_resolved','informative',2)]:
                scores=[t[0]/sum(t[:include]) for t in obs.values() if sum(t[:include])]
                check(len(scores)==int(row[weight]) and
                      row[key]==(f'{fsum(scores)/len(scores):.10f}' if scores else ''),'focus mean')
        for key,num,den in [('pooled',a,a+b+c),('resolved',a,a+b),('star_rate',c,a+b+c)]:
            check(row[key]==(f'{num/den:.10f}' if den else ''),key)
        totals[person['kind']].update({key:int(row[key]) for key in (*KEYS,'loci','informative','opportunities')})
    summary=json.loads((dest/'summary.json').read_text())['counts']
    for group,cnt in totals.items():
        check(all(summary[group][key]==val for key,val in cnt.items()),'summary')
        control=group=='control'
        n=sum(int(r['controls' if control else 'queries'])*comb(int(r['controls'])-int(control),3)
              for r in markers.values())
        check(n==cnt['opportunities'],'group opportunities')
    for field,key in zip(KEYS,('agreement','conflict','unresolved')):
        check(totals['control'][field]==4*sum(int(r[key]) for r in markers.values()),'incidence sum')
    return markers


def run(folder,exe):
    trees=[]
    for path in ('loci','z24-loci'):
        table={}
        for r in rows(DATA/path/'topologies.tsv.gz'):
            if r['locus'] in LOCI:
                table[r['locus']]=r['tree']
            if len(table)==len(LOCI):
                break
        trees.append(table)
    for mode,people,limit in registry(folder):
        dest=folder/mode/'z24'
        markers=totals(dest,mode,people)
        packet=[f'20485 9524 {limit} {len(people)}',*(r['k']+' '+r['z'] for r in people),
                *(f'{l} {trees[0][l]} {trees[1][l]}' for l in LOCI)]
        raw=subprocess.check_output([exe],input='\n'.join(packet)+'\n',text=True)
        cells=defaultdict(dict)
        for line in raw.splitlines():
            l,i,n,a,b,c=line.split()
            cells[l][int(i)]=tuple(map(int,(n,a,b,c)))
        for l in LOCI:
            left,right=(graph(table[l]) for table in trees)
            shared={int(r['k']):int(r['z']) for r in people[:limit] if int(r['k']) in left and int(r['z']) in right}
            present={int(r['pair']) for r in people if int(r['k']) in left and int(r['z']) in right}
            check(present==cells[l].keys(),'presence')
            digest=hashlib.sha256()
            for i in sorted(present):
                digest.update((' '.join(map(str,(i,*cells[l][i])))+'\n').encode())
            check(digest.hexdigest()==markers[l]['digest'],'marker digest')
            for detail in rows(dest/'selected.tsv'):
                if detail['locus']!=l:
                    continue
                i=int(detail['pair'])
                r=people[i-1]
                k,z=int(r['k']),int(r['z'])
                check((i in present)==bool(int(detail['both'])),'visibility')
                if i not in present:
                    check(not any(detail[key] for key in (*KEYS,'references')),'absence')
                    continue
                refs={x:y for x,y in shared.items() if x!=k}
                result=triple(left,right,k,z,refs)
                check((len(refs),*result)==cells[l][i]==tuple(int(detail[key]) for key in ('references',*KEYS)),
                      (mode,l,i,result,cells[l][i]))
                yield dict(roster=mode,locus=l,pair=i,kind=r['kind'],kew=r['kew'],nuclear=r['nuclear'],
                           references=len(refs),**dict(zip(KEYS,result)))


if __name__=='__main__':
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--folder',type=Path,default=DATA/'transfer')
    parser.add_argument('--output',type=Path)
    opt=parser.parse_args()
    if os.getpriority(os.PRIO_PROCESS,0)<19:
        os.setpriority(os.PRIO_PROCESS,0,19)
    csv.field_size_limit(sys.maxsize)
    WORK.mkdir(exist_ok=True,parents=True)
    with TemporaryDirectory(dir=WORK) as d:
        exe=Path(d)/'compare'
        subprocess.run(['c++','-O3','-std=c++17',ROOT/'tools/paired_tips.cpp','-o',exe],check=True)
        result=list(run(opt.folder,exe))
    buffer=io.StringIO()
    writer=csv.DictWriter(buffer,fieldnames=list(result[0]),delimiter='\t',lineterminator='\n')
    writer.writeheader()
    writer.writerows(result)
    if opt.output:
        opt.output.write_text(buffer.getvalue())
    else:
        check((ROOT/'docs/research/119-transfer.tsv').read_text()==buffer.getvalue(),'audit table changed')
    print('verified',len(result),'rows')
