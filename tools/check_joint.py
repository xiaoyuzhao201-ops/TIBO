"""Independent profile audit for binary supertrees on the Kew, Z24, Chen, OneKP constraints."""
import argparse
import csv
from collections import Counter, defaultdict
from functools import lru_cache
import gzip
import sys
from itertools import product
from pathlib import Path

DATA=Path(__file__).resolve().parents[1]/"data"
MATRICES={"gen.kew4":"kew4","gen.nuclear":"zuntini","gen.chen":"chen"}
FIELDS=("marine","marine_broad","submerged")
SCOPES=("all","direct","screened","direct_screened")


def rows(path):
    with (gzip.open if path.suffix==".gz" else open)(DATA/path,"rt",encoding="utf8") as f:
        yield from csv.DictReader(f,delimiter="\t")


def require(ok,msg):
    if not ok:
        raise ValueError(msg)


def load():
    registry={}
    for r in rows(Path("extent/roster.tsv.gz")):
        require(r["record"] not in registry, "duplicate record key")
        registry[r["record"]]=(r["genealogy"],r["sample"])
    labels={(genealogy,r["sample"]):r for genealogy,name in MATRICES.items()
            for r in rows(Path(f"habitat/{name}.tsv"))}
    require(len(labels)==570,"habitat keys")
    grouped=defaultdict(lambda: defaultdict(list))
    for r in rows(Path("ecology-joint/constraints.tsv.gz")):
        grouped[r["mode"]][r["genealogy"]].append(r)
    require(len(grouped)==8,"missing constraint mode")
    for mode,trees in grouped.items():
        require(set(trees)==set(MATRICES)|{"gen.onekp"},"source coverage")
        seen={}
        ids=sorted({r["sample"] for nodes in trees.values() for r in nodes if r["sample"]})
        bits={s:1<<i for i,s in enumerate(ids)}
        observations=defaultdict(list)
        labelled=set()
        sources=[]
        for study,tree in trees.items():
            kids=defaultdict(list)
            tab={r["id"]:r for r in tree}
            for r in tree:
                kids[r["parent"]].append(r["id"])
            root,=kids[""]
            order=[root]
            for x in order:
                order.extend(kids[x])
            require(len(order)==len(tree)==len(tab),"tree mismatch")
            below={}
            splits={}
            for v in reversed(order):
                r=tab[v]
                if r["sample"]:
                    require(r["record"] not in seen,"duplicate record")
                    seen[r["record"]]=bits[r["sample"]]
                    key=registry[r["record"]]
                    require(key[0]==study and not kids[v],"sample key")
                    below[v]=bits[r["sample"]]
                    if study in MATRICES:
                        observations[below[v]].append(labels[key])
                        labelled.add(key)
                else:
                    parts=tuple(below[x] for x in kids[v])
                    require(len(parts)>=2 and sum(p.bit_count() for p in parts)==sum(parts).bit_count(),"non-tree")
                    below[v]=sum(parts)
                    splits[below[v]]=parts
            sources.append((below[root],splits))
        require(labelled==labels.keys(),"incomplete labelled source")
        require(len(seen)==576 and len(bits)==(364 if mode.endswith("overlap") else 388),"coverage drift")
        yield mode,(1<<len(bits))-1,sources,observations,ids,seen


def code(observations,field,scope):
    masks=[0,0]
    for bit,records in observations.items():
        states={int(r[field]) for r in records if r[field] and not
                ("direct" in scope and r["material_direct"]!="1" or
                 "screened" in scope and r["possible_issues"])}
        require(len(states)<=1, "coding conflict")
        if states:
            masks[states.pop()] |= bit
    return masks


def partition(sources,domain):
    groups=[]
    remainder=domain
    for root,tree in sources:
        relevant=domain & root
        if relevant.bit_count()<2:
            continue
        node=root
        while True:
            children=tree[node]
            child=next((m for m in children if m & relevant == relevant),None)
            if not child:
                break
            node=child
        for child in children:
            block=child & relevant
            if block.bit_count()<2:
                continue
            remainder &= ~block
            keep=[]
            for old in groups:
                if old&block:
                    block |= old
                else:
                    keep.append(old)
            groups=keep+[block]
    while remainder:
        bit=remainder & -remainder
        groups.append(bit)
        remainder ^= bit
    require(len(groups)>=2 and sum(groups)==domain,"incompatible")
    return tuple(sorted(groups))


def compatibility(root,parts):
    """A single BUILD witness suffices to certify hereditary feasibility, not the search domain."""
    todo=[root]
    built={}
    while todo:
        x=todo.pop()
        if x.bit_count()>1:
            built[x]=parts(x)
            todo.extend(built[x])
    return built


def branches(parts,root,zeros,ones):
    """Explicit binary supertree alternatives. Only monocolour domains are represented by a leaf."""
    @lru_cache(None)
    def visit(domain):
        has0,has1=bool(domain&zeros),bool(domain&ones)
        if domain!=root and not (has0 and has1):
            return (domain,)
        blocks=parts(domain)
        require(len(blocks)<=14,"mixed domain too large for the small audit")
        trees=[]
        for subset in range((1<<(len(blocks)-1))-1):
            a=blocks[0] | sum(m for i,m in enumerate(blocks[1:]) if subset>>i&1)
            b=domain ^ a
            trees.extend(product(visit(a), visit(b)))
        return tuple(trees)
    reduced=visit(root)
    visit.cache_clear()
    return reduced


def contributions(tree,zeros,ones):
    """All count pairs on the reduced tree, no dominance pruning until its root."""
    def below(v):
        if isinstance(v,int):
            # A compressed tip includes its edge from the parent.
            return {(int(bool(v&ones)),0)}, {(0,int(bool(v&zeros)))}
        a,b=map(below,v)
        raw=[{(x+s,y+t) for x,y in a[i] for s,t in b[i]} for i in (0,1)]
        if v is tree:
            return raw
        u,w=raw
        return u | {(x+1,y) for x,y in w}, w | {(x,y+1) for x,y in u}

    def front(items):
        return tuple(sorted((g,l) for g,l in items if not any(
            x<=g and y<=l and (x<g or y<l) for x,y in items)))
    return tuple(map(front,below(tree)))


def classify(sides,root,gain,loss):
    scored=[(gain*g+loss*l,s,(g,l)) for s in range(2) if s==root or root=="free" for g,l in sides[s]]
    best=min(x[0] for x in scored)
    return best, tuple(sorted({s for c,s,p in scored if c==best})), tuple(sorted({p for c,s,p in scored if c==best}))


def witnesses(root,sources,parts):
    """Complete monochrome blocks with deterministic binary resolutions and verify display."""
    @lru_cache(None)
    def fill(mask):
        if mask.bit_count()==1:
            return mask
        a,*others=parts(mask)
        node=fill(a)
        for b in others:
            node=(node,fill(b))
        return node

    def check(tree,ids=None,states=None):
        clusters=set()
        def walk(v,expand):
            if isinstance(v,int):
                if expand and v.bit_count()>1:
                    return walk(fill(v),False)
                return v
            a,b=walk(v[0],expand),walk(v[1],expand)
            require(a&b==0,"repeated unit")
            clusters.add(a|b)
            return a|b
        require(walk(tree,True)==root and len(clusters)==root.bit_count()-1,"incomplete tree")
        for leaves,required in sources:
            require(required.keys()<={m&leaves for m in clusters},"source cluster not displayed")
        if ids is not None:
            # Separate full-tree DP for the counterexample: fixed root 0, gain 1, loss 2.
            def score(v,expand):
                if isinstance(v,int):
                    if expand and v.bit_count()>1:
                        return score(fill(v),False)
                    return [set() if states[1-i]&v else {(0,0)} for i in (0,1)]
                out=[{(0,0)},{(0,0)}]
                for child in v:
                    subtree=score(child,expand)
                    for i in (0,1):
                        options={(g+int(i<j),l+int(i>j)) for j in (0,1) for g,l in subtree[j]}
                        low=min(g+2*l for g,l in options)
                        out[i]={(g+a,l+b) for g,l in options if g+2*l==low for a,b in out[i]}
                return out
            require(score(tree,True)[0]=={(4,0)}, "full witness cost differs")
            def newick(v,expand):
                if isinstance(v,int):
                    if expand and v.bit_count()>1:
                        return newick(fill(v),False)
                    return ids[v.bit_length()-1]
                return "(" + newick(v[0],expand) + "," + newick(v[1],expand) + ")"
            return newick(tree,True)+";"
        return clusters
    return check


def local_test(record, zero, one, trees):
    """The informative 3-tip split is constant inside each monochrome completion class."""
    r=record["tbm014958"]
    outcomes=Counter()
    for p_id,q_id in product(("tbm014956","tbm014957"), ("tbm005315","tbm014187")):
        p,q=record[p_id],record[q_id]
        require(len({p,q,r})==3 and zero&r and one&p and one&q, "check triple identity")
        for clades,profile in trees:
            split, = {m & (p|q|r) for m in clades if (m & (p|q|r)).bit_count()==2}
            key={p|q:"PQ|R",p|r:"PR|Q",q|r:"QR|P"}[split]
            cost,states,pairs=classify(profile,0,1,1)
            expected=((2,2),(3,1),(4,0)) if key=="PQ|R" else ((2,2),(3,1))
            require((cost,states,pairs)==(4,(0,),expected), "local split equivalence fails")
            outcomes[key]+=1
    return outcomes


def records(diagnostics,example=None,local=None):
    for mode,domain,sources,obs,ids,record in load():
        parts=lru_cache(None)(lambda d: partition(sources,d))
        built=compatibility(domain,parts)
        check=witnesses(domain,sources,parts)
        for field,scope in product(FIELDS,SCOPES):
            zero,one=code(obs,field,scope)
            trees=branches(parts,domain,zero,one)
            profiles=set()
            marine=[]
            for tree in trees:
                clades=check(tree)
                p=contributions(tree,zero,one)
                profiles.add(p)
                if (field,scope)==("marine","all"):
                    marine.append((clades,p))
                if (example is not None and mode=="prior_screen_overlap"
                    and (field,scope)==("submerged","screened") and classify(p,0,1,2)[0]==4):
                    dropped=built.keys()-clades
                    require(any(d.bit_count()==7 for d in dropped), "expected missing 7-unit group")
                    example.add(check(tree,ids,(zero,one)))
            if marine and local is not None:
                local[mode]=local_test(record,zero,one,marine)
            # Independently enforce BUILD's extra clusters and compare that restricted family.
            build_trees=branches(lambda d:partition([(domain,built)],d),domain,zero,one)
            build_only={contributions(t,zero,one) for t in build_trees}
            require(build_only<=profiles,"restricted search outside full family")
            for root,(gain,loss) in product((0,1,"free"),((1,1),(1,2),(2,1))):
                classes={classify(s,root,gain,loss) for s in profiles}
                subset={classify(s,root,gain,loss) for s in build_only}
                key=mode,field,scope,str(root),gain,loss
                diagnostics[key]=(classes,subset,len(trees),len(build_trees))
                for score,states,pairs in sorted(classes):
                    yield tuple(map(str,(*key,domain.bit_count(),(zero|one).bit_count(),one.bit_count(),len(profiles),
                                         score,",".join(map(str,states))," ".join(f"{a}/{b}" for a,b in pairs))))
        parts.cache_clear()


def selfcheck():
    """Independent full enumeration by adding a labelled leaf above every possible vertex."""
    def insert(t, leaf):
        yield t,leaf
        if isinstance(t,tuple):
            for v in insert(t[0],leaf):
                yield v,t[1]
            for v in insert(t[1],leaf):
                yield t[0],v

    def masks(t):
        if isinstance(t,int):
            return t,set()
        a,x=masks(t[0])
        b,y=masks(t[1])
        return a|b,x|y|{a|b}

    def walk(t,z,o,s):
        if isinstance(t,int):
            return set() if t & (z if s else o) else {(0,0)}
        possible=set()
        for a,b in product((0,1),repeat=2):
            for (g,l),(h,k) in product(walk(t[0],z,o,a),walk(t[1],z,o,b)):
                possible.add((g+h+(a+b if not s else 0),l+k+(2-a-b if s else 0)))
        return possible

    trees=[1]
    for leaf in (2,4,8,16):
        trees=[v for t in trees for v in insert(t,leaf)]
    require(len({frozenset(masks(t)[1]) for t in trees})==105, "toy enumeration")
    # ab|c and cd|e, plus an unconstrained profile and an incompatible pair.
    examples=[[],[(7,{7:(3,4),3:(1,2)}),(28,{28:(12,16),12:(4,8)})]]
    for sources in examples:
        def parts(x):
            return partition(sources,x)
        compatibility(31,parts)
        valid=[t for t in trees if all(tab.keys()<={c&d for c in masks(t)[1]} for d,tab in sources)]
        require(valid, "empty toy family")
        for z,o in ((1,30),(3,24),(4,8),(0,0),(0,31),(17,6)):
            brute=[[walk(t,z,o,s) for s in (0,1)] for t in valid]
            computed=[contributions(t,z,o) for t in branches(parts,31,z,o)]
            for r,(g,l) in product((0,1,"free"),((1,1),(2,1),(1,2))):
                require({classify(x,r,g,l) for x in brute}=={classify(x,r,g,l) for x in computed},
                        "toy class mismatch")
    try:
        partition([(7,{7:(3,4),3:(1,2)}),(7,{7:(5,2),5:(1,4)})],7)
    except ValueError:
        return
    raise ValueError("incompatible triples accepted")


HEADER="mode field scope root gain loss units coded positive signatures minimum root_states pairs".split()


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--compare",type=Path,help="compare to a joint-classes.tsv file")
    group=parser.add_mutually_exclusive_group()
    group.add_argument("--tsv",action="store_true",help="emit independently reconstructed rows")
    group.add_argument("--witness",action="store_true",help="emit a checked 364-unit non-BUILD tree as Newick")
    args=parser.parse_args()
    selfcheck()
    diagnostics={}
    example=set()
    local={}
    output=list(records(diagnostics,example,local))
    require(len(local)==8 and all(v=={"PQ|R":4,"PR|Q":4,"QR|P":4} for v in local.values()),
            "incomplete local orientation check")
    require(len(diagnostics)==864 and len(example)==1, "incomplete grid or missing witness")
    if args.compare:
        with args.compare.open(encoding="utf8",newline="") as f:
            reader=csv.reader(f,delimiter="\t")
            require(next(reader)==HEADER,"unexpected schema")
            wanted,got=Counter(output),Counter(map(tuple,reader))
        require(wanted==got, f"missing {next(iter(wanted-got),None)}, extra {next(iter(got-wanted),None)}")
        print("Matched",len(output),"rows,",len(HEADER),"columns.",file=sys.stderr)
    if args.tsv:
        w=csv.writer(sys.stdout,delimiter="\t",lineterminator="\n")
        w.writerow(HEADER)
        w.writerows(output)
    elif args.witness:
        print(example.pop())
    else:
        same=defaultdict(set)
        differences=Counter()
        lowered=0
        for key,(all_classes,restricted,_,_) in diagnostics.items():
            same[key[1:]].add(frozenset(all_classes))
            if all_classes!=restricted:
                differences[key[1:3]+key[-2:]]+=1
                lowered+=int(min(all_classes)[0]<min(restricted)[0])
        print("settings",len(diagnostics),"classes",len(output))
        print("reduced local comparisons",sum(local.values(),Counter()))
        print("class cardinality",Counter(len(d[0]) for d in diagnostics.values()))
        print("settings differing across modes",sum(len(v)>1 for v in same.values()))
        print("BUILD-only omissions",sum(differences.values()),dict(differences),"lower minima",lowered)
        for key,(classes,subset,n,m) in diagnostics.items():
            if key[0]=="prior_screen_overlap" and key[3]=="0" and (key[-2:]==(1,1) or subset!=classes):
                print(key[1:],n,m,sorted(classes),"BUILD",sorted(subset))


if __name__=="__main__":
    main()
