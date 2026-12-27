"""Audit G10 placements independently by rooting each locus at the query."""
import argparse
import csv
from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
import gzip
import io
import json
import os
from pathlib import Path
import re
import subprocess
import sys
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT/'data'
WORK = ROOT/'.work/insertion-audit'
PANELS = {'chen': 'chen-loci', 'chen50': 'chen-contracted', 'onekp':'onekp-loci',
          'onekpraw':'onekp-uncontracted','z24raw':'z24-raw'}
SETS = ('optima','even','odd','normalized_bound','union','intersection')

# No production parser, projection, median formula, difference array or ranking routine.
KERNEL = r"""
#include <algorithm>
#include <cassert>
#include <functional>
#include <iostream>
#include <vector>
#include <string>
#include <numeric>
#include <cstdint>
using namespace std;
using I=int64_t;
struct Arc { int up,leaf,left=0,right=0; };
struct Mark {int v,count;};
struct Colour { int a=0,b=0; };
using Row=vector<I>;
int m, entries, lab;
vector<Arc> arcs;
vector<int> anchor;
vector<string> genes;
struct Gene {
    vector<int> up,size,at;
    explicit Gene(const string &s):up(1),size(1),at(lab+1) {
        int p=0;
        for(size_t j=0;j<s.size();) {
            char c=s[j++];
            if(c==')') p=up[p];
            if(c=='(' || ('0'<=c && c<='9')) {
                int v=up.size();
                up.push_back(p);size.push_back(0);
                if(c=='(') {p=v; continue;}
                int x=c-'0';
                while(s[j]>='0' && s[j]<='9') x=10*x+s[j++]-'0';
                assert(1<=x && x<=lab && !at[x]);
                at[x]=v;
                size[v]=(x>entries || anchor[x]);
            }
        }
        assert(!p);
        for(int v=int(up.size())-1;v>1;--v) size[up[v]]+=size[v];
    }

    // Reroot at the query. A triple agrees with an incoming candidate
    // above v iff the two tips from v's children form the rooted cherry.
    Row score(int query) {
        int k=at[query];
        if(!k) return {};
        int all=size[1],ext=0;
        for(int i=entries+1;i<=lab;++i) ext+=at[i]!=0;
        I n=all-ext;
        I total=n*(n-1)*(n-2+3*ext)/6;
        if(!total) return {0};
        int prev=0,below=0;
        while(k) {
            int parent=up[k],old=size[k];
            up[k]=prev;size[k]=all-below;
            below=old;prev=k;k=parent;
        }
        vector<vector<Mark>> sets(m+1);
        vector<Colour> colour(size.size());
        Row scores(m+1);
        I base=0;
        for(int i=m;i>0;--i) {
            Arc arc=arcs[i];
            auto &s=sets[i];
            if(arc.leaf) {
                for(int w=at[arc.leaf];w;w=up[w]) s.push_back({w,1});
                continue;
            }
            auto &l=sets[arc.left], &r=sets[arc.right];
            if(l.empty() || r.empty()) {s.swap(l.empty()?r:l);continue;}
            s.swap(l);
            for(auto a:s) colour[a.v].a=a.count;
            for(auto b:r) {
                colour[b.v].b=b.count;
                if(!colour[b.v].a) s.push_back(b);
            }
            vector<Mark>().swap(r);
            Colour sum=colour[at[query]];
            int c=all-sum.a-sum.b;
            I ab=0,ac=0,bc=0;
            for(auto &h:s) {
                int w=h.v,p=up[w];
                auto d=colour[w],f=colour[p];
                h.count=d.a+d.b;
                if(!p || !f.a || !f.b) continue;
                // w is the child containing a (or b) at p=LCA(a,b).
                I ab_pairs=I(d.a)*(f.b-d.b);
                ab+=ab_pairs*(c-size[p]+f.a+f.b);
                ac+=ab_pairs*(size[w]-h.count);
                bc+=I(d.b)*(f.a-d.a)*(size[w]-h.count);
            }
            for(auto h:s) colour[h.v]={};
            assert(ab>=0 && ac>=0 && bc>=0 && ab+ac+bc<=I(sum.a)*sum.b*c);
            base+=ab;
            scores[arc.left]=bc-ab;
            scores[arc.right]=ac-ab;
        }
        scores[0]=total;
        scores[1]=base;
        for(int i=2;i<=m;++i) scores[i]+=scores[arcs[i].up];
        assert(*min_element(scores.begin(),scores.end())>=0 && *max_element(scores.begin(),scores.end())<=total);
        return scores;
    }
};

vector<int> winners(const Row &s) {
    I best=*max_element(s.begin()+1,s.end());
    vector<int> out;
    for(int j=1;j<=m;++j) if(s[j]==best) out.push_back(j);
    return out;
}
void print(const vector<int> &set) {
    for(int i:set) cout<<i<<",";
    cout<<"\t";
}
void audit(int x) {
    vector<Row> by_gene;
    vector<int> ordinal;
    Row score(m+1),half[2]={Row(m+1),Row(m+1)},norm(m+1);
    int present=0,varying=0;
    for(int j=0;j<int(genes.size());++j){
        Row val=Gene(genes[j]).score(x);
        if(val.empty()) continue;
        ++present;
        if(!val[0]) continue;
        varying+=!all_of(val.begin()+1,val.end(),[&](I a){return a==val[1];});
        for(int i=0;i<=m;++i) {
            score[i]+=val[i];half[j%2][i]+=val[i];
            I t=(val[i]-val[1])*(I(1)<<26);
            norm[i]+=t/val[0]-(t%val[0]<0);
        }
        by_gene.push_back(std::move(val));
        ordinal.push_back(j);
    }
    vector<int> best=winners(score),any,all,bound;
    I top=score[best.front()],second=-1;
    I cutoff=*max_element(norm.begin()+1,norm.end());
    int valid=by_gene.size();
    for(int i=1;i<=m;++i) {
        if(score[i]<top) second=max(second,score[i]);
        if(!valid || cutoff-norm[i]<valid) bound.push_back(i);
    }
    int changed=0,disjoint=0;
    vector<pair<int,vector<int>>> dropped;
    vector<int> freq(m+1);
    Row left(m+1);
    for(size_t k=0;k<by_gene.size();++k) {
        const auto &g=by_gene[k];
        transform(score.begin(),score.end(),g.begin(),left.begin(),minus<I>());
        auto w=winners(left);
        changed+=w!=best;
        if(w!=best) dropped.emplace_back(ordinal[k],w);
        disjoint+=none_of(w.begin(),w.end(),[&](int e){return score[e]==top;});
        for(int i:w) ++freq[i];
    }
    for(int i=1;i<=m;++i) if(freq[i]) {
        any.push_back(i);
        if(freq[i]==valid) all.push_back(i);
    }
    cout<<x<<"\t"<<present<<"\t"<<valid<<"\t"<<varying<<"\t"<<score[0]<<"\t"<<score[1]<<"\t"<<top;
    cout<<"\t"<<(second<0?-1:top-second)<<"\t"<<changed<<"\t"<<disjoint<<"\t";
    print(best); print(winners(half[0]));print(winners(half[1]));print(bound);print(any);print(all);
    if(bound.size()>1 && varying) {
        for(auto &g:by_gene) {
            cout<<g[0];
            for(int i:bound) cout<<","<<g[i]-g[1];
            cout<<";";
        }
    }
    cout<<"\t";
    for(const auto &d:dropped) {
        cout<<d.first<<"=";
        for(int i:d.second) cout<<i<<",";
        cout<<";";
    }
    cout<<endl;
}
int main() {
    ios::sync_with_stdio(false);
    int queries;
    if(!(cin>>entries>>lab>>m>>queries)) return 1;
    anchor.resize(entries+1);arcs.resize(m+1);
    for(int i=1;i<=m;++i) {
        int p,x;cin>>p>>x;
        arcs[i].up=p;arcs[i].leaf=x;
        if(x) anchor[x]=1;
        if(p) (arcs[p].left?arcs[p].right:arcs[p].left)=i;
    }
    vector<int> ids(queries);
    for(int &x:ids)cin>>x;
    string tree;
    while(cin>>tree)genes.push_back(tree);
    for(int x:ids)audit(x);
}
"""


def check(ok, why):
    if not ok:
        raise ValueError(why)


def rows(path):
    with (gzip.open if path.suffix=='.gz' else open)(path,'rt',encoding='utf-8-sig') as stream:
        yield from csv.DictReader(stream,delimiter='\t')


def unpack(text):
    s = set()
    for piece in text.split(','):
        if not piece:
            continue
        a,*b = map(int,piece.split('-'))
        s.update(range(a,1+(b[0] if b else a)))
    return s


def compile_kernel(tmp):
    binary = tmp/'rooted'
    subprocess.run(['c++','-std=c++17','-O3','-x','c++','-','-o',binary],input=KERNEL,text=True,check=True)
    return binary


def run(binary,path):
    with path.open('rb') as stream:
        proc = subprocess.Popen([binary],stdin=stream,stdout=subprocess.PIPE,text=True)
        for line in proc.stdout:
            a = line.rstrip('\n').split('\t')
            entry,present,valid,varying,trials,base,top,gap,changed,disjoint = map(int,a[:10])
            values = dict(present=present,valid=valid,varying=varying,trials=trials,best=top-base,
                          gap=gap if gap>=0 else '',changed=changed,disjoint=disjoint)
            values.update({name:unpack(cell) for name,cell in zip(SETS,a[10:16],strict=True)})
            bound = sorted(values['normalized_bound'])
            exact = set(bound)
            if a[16]:
                sums = [Fraction(0) for _ in bound]
                for g in a[16].rstrip(';').split(';'):
                    n,*d = map(int,g.split(','))
                    for j,x in enumerate(d):
                        sums[j]+=Fraction(x,n)
                exact = {e for e,s in zip(bound,sums) if s==max(sums)}
                if exact!=set(bound):
                    print('loose bound',entry,bound,exact,[float(x-max(sums)) for x in sums],flush=True)
            changes = [(int(i),unpack(w)) for pair in a[17].split(';') if pair
                       for i,w in [pair.split('=')]]
            check(len(changes)==changed,entry)
            yield entry,values,base,top,exact,changes
        check(proc.wait()==0,'counter failed')


def compare(expected,values):
    for key,value in values.items():
        check((unpack(expected[key])==value if key in SETS else expected[key]==str(value)),
              (expected['query'],key,expected[key],value))


def verify_panel(name,folder,binary,tmp,base_path,details):
    source = DATA/PANELS[name]
    label = 'chen' if name.startswith('chen') else 'onekp' if name.startswith('onekp') else 'nuclear'
    registry = list(rows(folder/f'{label}-registry.tsv'))
    tree = list(rows(folder/f'{label}-tree.tsv'))
    answer = list(rows(folder/f'{name}.tsv'))
    anchor = {r['anchor']:int(r['entry']) for r in registry if r['anchor']}
    queries = {int(r['query']):int(r['entry']) for r in registry if r['query']}
    ext = list(rows(source/'outgroups.tsv'))
    check_projection(folder,base_path,name,registry,tree,answer,ext)
    if name=='z24raw':
        # Fixed G10 probes: endpoints, midpoint, and the first two rows
        # with changed omissions and a non-singleton normalized shortlist.
        answer = [answer[i] for i in (0,173,212,len(answer)//2,-1)]
    path = tmp/'input'
    with path.open('w') as stream:
        print(len(registry),len(registry)+len(ext),len(tree),len(answer),file=stream)
        for row in tree:
            print(row['parent'],anchor[row['sample']] if row['sample'] else 0,file=stream)
        print(*(queries[int(r['query'])] for r in answer),file=stream)
        for line,record in zip(rows(source/'topologies.tsv.gz'),rows(source/'manifest.tsv'),strict=True):
            check(line['locus']==record['locus'], 'gene order')
            print(line['tree'],file=stream)
    total = Counter()
    loci = [r['locus'] for r in rows(source/'manifest.tsv')]
    for expected,(entry,values,base,top,exact,changes) in zip(answer,run(binary,path),strict=True):
        check(entry==queries[int(expected['query'])],entry)
        compare(expected,values)
        check(unpack(expected['normalized'])==exact,entry)
        omissions = ';'.join(loci[i]+'='+','.join(map(str,sorted(w))) for i,w in changes)
        check(omissions==expected['omissions'],(entry,omissions))
        total.update(queries=1,baseline=base,score=top,trials=values['trials'],valid=values['valid'],
                     changed=values['changed'],disjoint=values['disjoint'],
                     loose=exact!=values['normalized_bound'],disagree=exact!=values['optima'])
        if details or name=='z24raw' or int(expected['query']) in (1,len(answer)):
            print(name,expected['sample'],values['optima'],base,top,'normalized',exact,flush=True)
    print(name,dict(total),flush=True)


def check_projection(folder,base,name,registry,tree,answer,ext):
    meta = json.loads((folder/f'{name}.json').read_text())
    label = meta['reference']
    roster = DATA/'extent/roster.tsv.gz'
    for p,key in ((base,'reference_tree'),(roster,'materials'),(folder/f'{label}-registry.tsv','membership'),
                  (DATA/PANELS[name]/'topologies.tsv.gz','input')):
        check(sha256(p.read_bytes()).hexdigest()==meta[key],p)
    records = list(rows(roster))
    shared = {r['unit']:r['sample'] for r in records if r['genealogy']=='gen.kew4'}
    peer = {r['sample']:r for r in records if r['genealogy']=='gen.'+label}
    original = [r['sample'] for r in rows(DATA/'genetic'/f'{label}.tsv.gz') if r['sample']]
    check(original==[r['sample'] for r in registry] and len(peer)==len(original),label)
    check([int(r['tip']) for r in ext]==list(range(len(original)+1,len(original)+len(ext)+1)),label)
    check(len(ext)=={'chen':4,'onekp':486,'nuclear':12}[label],label)
    expected = {s:shared.get(peer[s]['unit'],'') for s in original}
    universe = {x for x in expected.values() if x}
    check(len(universe)==sum(bool(x) for x in expected.values()),'material collision')
    # Name each edge by the bitset of all observed anchors below it.
    # Equal nonempty masks are a chain. Its deepest node represents the edge.
    bits = {x:1<<i for i,x in enumerate(sorted(universe))}
    reference = list(rows(base))
    check(set(shared.values())=={r['sample'] for r in reference if r['sample']},'universe')
    masks = defaultdict(int)
    owner = {}
    for r in reversed(reference):
        k = r['id']
        masks[k] |= bits.get(r['sample'],0)
        if masks[k]:
            owner.setdefault(masks[k],k)
        masks[r['parent']] |= masks[k]
    check(len(tree)==len(owner)==2*len(bits)-1,'projected size')
    numbered = {}
    tip = {}
    path = []
    for i,r in enumerate(tree,1):
        mask = masks[r['node']]
        while path and mask & path[-1]!=mask:
            path.pop()
        check(owner[mask]==r['node'] and i==int(r['edge']) and mask not in numbered,'edge')
        check(int(r['parent'])==(numbered[path[-1]] if path else 0),'projected parent')
        if r['sample']:
            check(int(r['tip'])==len(tip)+1 and mask==bits[r['sample']],'tip')
            tip[r['sample']]=int(r['tip'])
        path.append(mask)
        numbered[mask]=i
    positions = Counter()
    for r,p in zip(reference,rows(folder/f'{label}-positions.tsv.gz'),strict=True):
        k = r['id']
        if not masks[k]:
            masks[k]=masks[r['parent']]
        e = numbered[masks[k]]
        check(k==p['node'] and e==int(p['edge']),('projected position',k))
        positions[e]+=1
    pending = []
    for i,r in enumerate(registry,1):
        s=r['sample']
        check(r['anchor']==expected[s] and int(r['entry'])==i and
              all(peer[s][f]==r[f] for f in ['record','unit']),s)
        if not expected[s]:
            pending.append(r)
        check(r['query']==('' if expected[s] else str(len(pending))) and
              int(r['local'])==tip.get(expected[s],len(bits)+len(ext)+len(pending)),s)
    for r,t in zip(answer,pending,strict=True):
        check(all(r[k]==t[k] for k in ('query','sample','record','unit')) and r['panel']==name,r)
        d={k:unpack(r[k]) for k in (*SETS,'normalized')}
        for k,g in d.items():
            check(g<=positions.keys() and len(g)==int(r[k+'_edges']) and
                  sum(positions[z] for z in g)==int(r[k+'_positions']),k)
        first=d['optima']
        flags=dict(unique_projected=len(first)==1,
                   fixed_deletion=int(r['valid'])>0 and int(r['changed'])==0,
                   agrees_half=d['even']==d['odd']==first,agrees_bound=d['normalized_bound']==first,
                   agrees_normalized=d['normalized']==first)
        check(all(int(r[k])==v for k,v in flags.items()),r['sample'])
        node=tree[next(iter(first))-1]['node'] if int(r['optima_positions'])==1 else ''
        check(r['exact_position']==node,r['sample'])
    check(len(answer)==meta['queries'] and len(bits)==meta['shared'] and len(reference)==meta['positions'],label)


def maxima(v):
    return {i+1 for i,x in enumerate(v) if x==max(v)}


def known_profile(profiles,width):
    valid = [(j,n,s) for j,(n,s) in enumerate(profiles) if n>0]
    def sum_scores(selected):
        return [sum(s[i] for j,n,s in selected) for i in range(width)]
    score = sum_scores(valid)
    norm = [sum(((s[i]-s[0])<<26)//n for j,n,s in valid) for i in range(width)]
    exact = [sum(Fraction(s[i],n) for j,n,s in valid) for i in range(width)]
    first = maxima(score)
    left = [maxima([x-y for x,y in zip(score,s)]) for j,n,s in valid]
    union = set().union(*left)
    inter = set.intersection(*left) if left else set()
    ranked = sorted(set(score),reverse=True)
    target = dict(present=sum(n>=0 for n,s in profiles),valid=len(valid),
                  varying=sum(len(set(s))>1 for j,n,s in valid),trials=sum(n for j,n,s in valid),
                  best=max(score)-score[0],gap=ranked[0]-ranked[1] if len(ranked)>1 else '',
                  optima=first,even=maxima(sum_scores([g for g in valid if g[0]%2==0])),
                  odd=maxima(sum_scores([g for g in valid if g[0]%2==1])),
                  normalized_bound={i+1 for i,t in enumerate(norm) if t+max(1,len(valid))>max(norm)},
                  changed=sum(w!=first for w in left),disjoint=sum(not w&first for w in left),
                  union=union,intersection=inter)
    return target,[(x-score[0],y) for x,y in zip(score,norm)],maxima(exact)


def fixtures(binary,tmp):
    # Each vector is a hand-count of absolute agreements at every insertion.
    # -1 means absent query, 0 means present but without admissible triples.
    a=(1,[0,1,0])
    b=(1,[0,0,1])
    z=(1,[0,0,0])
    none=(-1,[])
    invalid=(0,[])
    cases=[
        (2,1,[('(1,2,3);',[none])]),
        (2,1,[('(1,3,4);',[invalid])]),
        (2,1,[('(1,2,3,4);',[z])]),
        (2,1,[('((1,4),2,3);',[a])]),
        (2,1,[('((1,4),2,3);',[a]),('((2,4),1,3);',[b])]),
        (2,1,[('(1,2,3);',[none]),('((2,4),1,3);',[b]),('(1,2,3,4);',[z])]),
        (2,1,[('((1,5),2,3,4);',[z,a]),('((4,5),1,2,3);',[z,z])]),
        (2,2,[('((1,3),(2,4),5);',[(2,[0,1,1])]),('((1,5),2,3,4);',[(2,[0,2,0])])]),
        (2,3,[('((3,6),1,2,4,5);',[(3,[1,0,0])])]),
        (3,0,[('((1,2),3,4);',[(1,[1,1,0,0,1])]),('((1,4),2,3);',[(1,[0,0,1,0,0])])]),
    ]
    prod=tmp/'production'
    subprocess.run(['c++','-std=c++17','-O2',ROOT/'tools/insert_panel.cpp','-o',prod],check=True)
    for i,(n,e,genes) in enumerate(cases):
        arcs = '0 0\n1 1\n1 2\n' if n==2 else '0 0\n1 0\n2 1\n2 2\n1 3\n'
        q=len(genes[0][1])
        limit=n+e+q
        width=2*n-1
        text=f'{limit} {width}\n'+arcs+f'{e}\n'+''.join(f'{10+2*j} {s}\n' for j,(s,_) in enumerate(genes))
        out=subprocess.check_output([prod,'--full'],text=True,input=text)
        lines,tab=out.split('query\t',1)
        by_key={(int(j),int(edge)):(int(delta),int(scaled)) for j,edge,delta,scaled in
                (line.split('\t') for line in lines.splitlines())}
        reported=list(csv.DictReader(io.StringIO('query\t'+tab),delimiter='\t'))
        path=tmp/'test'
        # Fixtures with two queries use a single external tip. Put the query
        # labels before that tip for the independent reader's source format.
        path.write_text(f'{n+q} {limit} {width} {q}\n'+arcs+' '.join(map(str,range(n+1,n+q+1)))+
                        '\n'+''.join(re.sub(r'\d+',lambda m:str(int(m[0])+q if n<int(m[0])<=n+e
                                else int(m[0])-e if int(m[0])>n+e else int(m[0])),s)+'\n' for s,_ in genes))
        for j,(r,(_,actual,base,top,exact,changes)) in enumerate(zip(reported,run(binary,path),strict=True)):
            target,full,ex=known_profile([v[j] for _,v in genes],width)
            compare(r,target)
            check(actual==target and ex==exact and base==sum(v[j][1][0] for _,v in genes if v[j][0]>0),
                  ('fixture',i,j))
            check(full==[by_key[j+1,k+1] for k in range(width)],('full scores',i,j))
    print('fixtures',len(cases),flush=True)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--folder',type=Path,default=DATA/'positions/g10')
    parser.add_argument('--base',type=Path,default=DATA/'inference/scores/candidate.tsv.gz')
    parser.add_argument('--panel',action='append',choices=PANELS)
    parser.add_argument('--fixtures-only',action='store_true')
    parser.add_argument('--details',action='store_true',help='print absolute totals for every checked query')
    args=parser.parse_args()
    if os.getpriority(os.PRIO_PROCESS,0)<15:
        os.setpriority(os.PRIO_PROCESS,0,15)
    csv.field_size_limit(sys.maxsize)
    WORK.mkdir(exist_ok=True,parents=True)
    with TemporaryDirectory(dir=WORK) as path:
        tmp=Path(path)
        binary=compile_kernel(tmp)
        fixtures(binary,tmp)
        if not args.fixtures_only:
            for panel in args.panel or ['chen','onekp','z24raw']:
                verify_panel(panel,args.folder,binary,tmp,args.base,args.details)


if __name__=='__main__':
    main()
