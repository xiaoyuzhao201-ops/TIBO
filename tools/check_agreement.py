"""Compare quartet agreement and NNI predictions against explicit four-tip distances."""
from itertools import combinations
from pathlib import Path
from random import Random
import argparse
import subprocess
import sys
from tempfile import TemporaryDirectory
sys.path.insert(0,str(Path(__file__).resolve().parent))
from topology_search import Topology,adjacency,score,ensure


def random_tree(values,rng,roots,prefix):
    pool=[prefix+str(i) for i in values]
    while len(pool)>roots:
        a=pool.pop(rng.randrange(len(pool)))
        b=pool.pop(rng.randrange(len(pool)))
        pool.append(f"({a},{b})")
    return "("+",".join(pool)+");"


def quartets(adj):
    tips=sorted(i for i in adj if i>0)
    d={}
    for x in tips:
        todo=[(x,0,0)]
        while todo:
            i,parent,dist=todo.pop()
            if i>0:
                d[x,i]=dist
            todo.extend((v,i,dist+1) for v in adj[i] if v!=parent)
    result={}
    for t in combinations(tips,4):
        a,b,c,u=t
        pairs=[d[a,b]+d[c,u],d[a,c]+d[b,u],d[a,u]+d[b,c]]
        result[t]=pairs.index(min(pairs))
    return result


def remap(s):
    import re
    labels=[int(v) for v in re.findall("[0-9]+",s)]
    leaves=iter(range(1,len(labels)+1))
    adj=adjacency(re.sub("[0-9]+",lambda m:"x"+str(next(leaves)),s))
    def label(u):
        return labels[u-1] if u>0 else u
    return {label(v):[label(u) for u in nbr] for v,nbr in adj.items()}


def valid(tree,gene_maps):
    x=quartets(tree.adj)
    return [sum(x[q]==t for q,t in m.items()) for m in gene_maps]


def audit(binary,times,seed):
    rng=Random(seed)
    total=checks=nni=matched=swaps=steps=0
    for case in range(times):
        n=rng.randint(4,12)
        roster=list(range(1,n+1))
        rng.shuffle(roster)
        t=random_tree(roster,rng,2,"x")
        anchor=rng.choice(roster)
        tree=Topology(adjacency(t),anchor)
        trees=[random_tree(rng.sample(roster,rng.randint(4,n)),rng,3,"") for _ in range(rng.randint(3,9))]
        if n>=4:
            trees.append(random_tree(rng.sample(roster,3),rng,3,""))
        data="".join(f"{i+1} {v}\n" for i,v in enumerate(trees)).encode()
        gene_maps=[quartets(remap(s)) if s.count(",")>=3 else {} for s in trees]
        total+=sum(map(len,gene_maps))
        predicted=None
        for step in range(32):
            overall,count,parts,table=score(tree,binary,data)
            correct=valid(tree,gene_maps)
            ensure(correct==[x[1] for x in parts] and count==sum(map(len,gene_maps)),f"wrong global score {t} {trees}")
            ensure(predicted is None or overall==predicted,"predicted score")
            checks+=len(parts)
            if step==0:
                for k,(x,y,z,present) in table.items():
                    for option,f in ((1,y),(2,z)):
                        single=tree.changed([(k,option)])
                        ensure(sum(valid(single,gene_maps))==overall+f-x,"single NNI")
                        nni+=1
            moves,gain,_=tree.select(table)
            if not moves:
                ensure(not gain and all(x>=max(y,z) for x,y,z,_ in table.values()),"wrong optimum")
                break
            # Enumerate all matchings on up to nine candidate internal edges.
            available=[(k,max(y,z)-x) for k,(x,y,z,_) in table.items() if max(y,z)>x]
            best=0
            for take in range(len(available)+1):
                for group in combinations(available,take):
                    if len({v for k,g in group for v in (k,tree.parent[k])})==2*take:
                        best=max(best,sum(g for k,g in group))
            ensure(best==gain,"non-maximal matching")
            matched+=len(moves)>1
            swaps+=len(moves)
            steps+=1
            predicted=overall+gain
            tree=tree.changed(moves)
        else:
            raise ValueError("small-tree search limit")
    print("seed",seed,"trials",times,"input quartets",total,"gene scores",checks,"individual NNI",nni,
          "matching steps",steps,"multiple moves",matched,"swaps",swaps)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--seed",type=int,default=976421)
    p.add_argument("--times",type=int,default=80)
    p.add_argument("--binary",type=Path)
    a=p.parse_args()
    with TemporaryDirectory() as tmp:
        b=a.binary.resolve() if a.binary else Path(tmp)/"agreement"
        if not a.binary:
            subprocess.run(["c++","-std=c++17","-O3","-Wall","-Wextra",str(Path(__file__).with_name("agreement.cpp")),
                            "-o",str(b)],check=True)
        audit(b,a.times,a.seed)
