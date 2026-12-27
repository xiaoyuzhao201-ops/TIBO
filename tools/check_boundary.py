"""Against every actual relocation, check one required split and the legal optima."""
from itertools import combinations
from pathlib import Path
from random import Random
import argparse
import sys
from tempfile import TemporaryDirectory

sys.path.insert(0,str(Path(__file__).resolve().parent))
from regraft import run,Topology,adjacency,move,insertion_edges,compile_cpp,ensure
from optimize_spr import choose,moved,visible
from check_agreement import quartets,remap,valid,random_tree


def ok(tree,m):
    # Root-independent criterion. Every two-on-each-side quartet agrees.
    return all(partition==0 for (a,b,c,d),partition in quartets(tree.adj).items() if b<=m<c)


def check(binary,ncases,seed):
    rng=Random(seed)
    count=trials=permitted=improved=ties=0
    for iteration in range(ncases):
        n=rng.randint(4,11)
        m=rng.randint(2,n-2)
        tips=list(range(1,n+1))
        left,right=tips[:m],tips[m:]
        rng.shuffle(left)
        rng.shuffle(right)
        a,b=[random_tree(v,rng,2,"x")[:-1] for v in (left,right)]
        t=Topology(adjacency(f"({a},{b});"),rng.choice(right))
        ensure(ok(t,m),"missing original boundary")
        trees=[random_tree(rng.sample(tips,rng.randint(4,n)),rng,3,"") for _ in range(rng.randint(1,8))]
        genes="".join(f"{i+1}\t{x}\n" for i,x in enumerate(trees)).encode()
        obs=[quartets(remap(x)) for x in trees]
        before=sum(valid(t,obs))
        rows=run(t,tips,genes,binary,block=rng.randint(1,n),ingroup=m)
        for x,r in zip(tips,rows,strict=True):
            values={}
            for edge in insertion_edges(t,x):
                after=move(t,x,edge)
                trials+=1
                if ok(after,m):
                    values[edge]=sum(valid(after,obs))
                    permitted+=1
            levels=sorted(set(values.values()),reverse=True)
            count+=1
            ensure(values[r["best_edge"]]==levels[0]==before+r["gain"] and
                   r["best_count"]==list(values.values()).count(levels[0]),"wrong legal optimum")
            ensure((r["gap"] is None and len(levels)==1) or
                   levels[0]-levels[1]==r["gap"] and values[r["lower_edge"]]==levels[1],
                   "wrong legal runner-up")
            improved+=r["gain"]>0
            ties+=r["best_count"]>1
        batch,gain,_=choose(t,rows)
        t2=moved(t,batch)
        ensure(ok(t2,m) and sum(valid(t2,obs))==before+gain,"batch changed the required split or score")
        filtered=visible(t2,{k:None for k in t2.edges},m)
        for k in t2.edges:
            for option in (1,2):
                ensure(ok(t2.changed([(k,option)]),m)==(k in filtered),"wrong allowed NNI")
    print("trees",ncases,"queries",count,"positions",trials,"legal",permitted,"gainful",improved,"ties",ties)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--binary",type=Path)
    p.add_argument("--times",type=int,default=300)
    p.add_argument("--seed",type=int,default=372012)
    a=p.parse_args()
    with TemporaryDirectory() as d:
        exe=a.binary.resolve() if a.binary else Path(d)/"test"
        if not a.binary:
            compile_cpp(exe)
        check(exe,a.times,a.seed)
