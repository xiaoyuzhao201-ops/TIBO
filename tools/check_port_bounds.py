"""Synthetic exhaustive audit of quartet regret bounds. No project imports."""
from functools import lru_cache
from itertools import combinations, product
from random import Random


def pair(a,b):
    return tuple(sorted((a,b)))


def split(a,b,c,d):
    return tuple(sorted((pair(a,b),pair(c,d))))


def resolutions(q):
    a,b,c,d = q
    return (split(a,b,c,d),split(a,c,b,d),split(a,d,b,c))


@lru_cache(None)
def rooted(leaves):
    """Return all collections of descendant sets for rooted binary trees."""
    if len(leaves)==1:
        return ((leaves,),)
    out = []
    for bits in product((0,1),repeat=len(leaves)-1):
        a = leaves[:1]+tuple(x for x,bit in zip(leaves[1:],bits) if bit)
        b = tuple(x for x in leaves if x not in a)
        if b:
            out.extend((leaves,)+l+r for l in rooted(a) for r in rooted(b))
    return tuple(out)


@lru_cache(None)
def trees(v):
    # Hang the first leaf outside each rooted tree on the others.
    out = []
    for clades in rooted(v[1:]):
        choices = set()
        for q in combinations(v,4):
            for side in clades:
                inside = set(side).intersection(q)
                if len(inside)==2:
                    choices.add(split(*inside,*(set(q)-inside)))
        assert len(choices)==len(tuple(combinations(v,4)))
        out.append((clades,choices))
    return out


def forced(a,b):
    return {split(x,y,u,v) for x,y in combinations(a,2) for u,v in combinations(b,2)}


def triples(r,a,b):
    return sum(min(sum(r[split(x,y,z,w)] for w in b)
                   for x,y,z in ((i,j,k),(j,k,i),(k,i,j))) for i,j,k in combinations(a,3))


def bound(v,r,a,b):
    free = sorted(set(v)-a-b)
    c = sum(r[t] for t in forced(a,b))
    base = c+triples(r,a,b)+triples(r,b,a)
    unary = {}
    for x in free:
        # Keep old 3+1 groups intact. Only newly formed triples containing x enter.
        def cost(left,right):
            return (sum(r[split(x,y,u,w)] for y in left for u,w in combinations(right,2))
                    +triples(r,left|{x},right)-triples(r,left,right))
        unary[x] = [cost(a,b),cost(b,a)]
    u = base+sum(map(min,unary.values()))
    edges = {}
    constant = base
    for x,y in combinations(free,2):
        aa = sum(r[split(x,y,k,l)] for k,l in combinations(b,2))
        bb = sum(r[split(x,y,k,l)] for k,l in combinations(a,2))
        ab = sum(r[split(x,k,y,l)] for k in a for l in b)
        ba = sum(r[split(y,k,x,l)] for k in a for l in b)
        aa = min(aa,ab+ba)
        bb = min(bb,ab+ba-aa)
        constant += aa
        unary[x][1] += ba-aa
        unary[y][1] += bb-ba
        edges[x,y] = ab+ba-aa-bb
    # Exhaust all cuts, independently of any max-flow implementation.
    cut = min(constant+sum(unary[x][d[x]] for x in free)
              +sum(w for (x,y),w in edges.items() if d[x]==0 and d[y]==1)
              for d in (dict(zip(free,bits)) for bits in product((0,1),repeat=len(free))))
    assert c<=base<=u<=cut
    return c,base,u,cut


def pack(v,r,a,b,static=False):
    residual = r.copy()
    lower = 0
    for trio in combinations(v[2:],3):
        block = v[:2]+trio
        required = forced(a.intersection(block),b.intersection(block))
        price = min(sum(residual[t] for t in q) for _,q in trees(block) if static or required<=q)
        # A fixed partition of the original costs. Each block pays at least
        # its price and at least the slice already forced by this cut.
        cheap = max(price,sum(min(price,residual[t]) for t in required))
        local = min(sum(min(price,residual[t]) for t in q) for _,q in trees(block) if required<=q)
        assert local>=cheap
        lower += local
        for q in combinations(block,4):
            for t in resolutions(q):
                residual[t] = max(0,residual[t]-price)
    assert lower+sum(residual[t] for t in forced(a,b))>=sum(r[t] for t in forced(a,b))
    return lower+bound(v,residual,a,b)[-1]


def audit(v,r):
    opts = [(clades,sum(r[t] for t in q)) for clades,q in trees(v)]
    counts = [0]*7
    for states in product((0,1,2),repeat=len(v)-1):
        a = {v[0]} | {i for i,d in zip(v[1:],states) if d==0}
        b = {i for i,d in zip(v[1:],states) if d==1}
        if not b:
            continue
        optimum = min(cost for clades,cost in opts if any(
            b.issubset(side) and a.isdisjoint(side) for side in clades))
        c,t,u,g = bound(v,r,a,b)
        p = pack(v,r,a,b)
        f = pack(v,r,a,b,True)
        assert max(g,p,f)<=optimum
        for i,flag in enumerate((True,t>c,u>t,g>u,f>g,p>g,max(g,p,f)==optimum)):
            counts[i] += flag
    return counts


def panel(path):
    """Optional static block certificate for the largest group in a counts file."""
    import csv
    import gzip
    from collections import Counter

    def records():
        with gzip.open(path,"rt") as f:
            yield from csv.DictReader(f,delimiter="\t")

    counts = Counter(row["edge"] for row in records())
    edge = max(counts,key=counts.get)
    costs = {}
    largest = [0,0,0]
    maximum = 0
    seen = set()
    for row in records():
        if row["edge"]!=edge:
            continue
        q = tuple(int(row[k]) for k in "abcd")
        assert q not in seen and len(set(q))==4 and tuple(sorted(q))==q and min(q)>=0
        seen.add(q)
        w = [int(row[k]) for k in ("ab","ac","bc")]
        maximum += max(w)
        j = len({0,1}.intersection(q))
        largest[j] = max(largest[j],max(w)-min(w))
        costs.update((t,max(w)-score) for t,score in zip(resolutions(q),w))
    v = tuple(range(max(max(q) for q in seen)+1))
    assert len(v)<=31 and seen==set(combinations(v,4))
    lower = blocks = 0
    templates = trees(tuple(range(5)))
    for trio in combinations(v[2:],3):
        window = v[:2]+trio
        price = min(sum(costs[((window[a],window[b]),(window[c],window[d]))]
                        for (a,b),(c,d) in q) for _,q in templates)
        if price:
            lower += price
            blocks += 1
            for q in combinations(window,4):
                for t in resolutions(q):
                    costs[t] = max(0,costs[t]-price)
    print(path,"edge",edge,"k",len(v)-2,"max gaps",largest,
          "sum of maxima",maximum,"positive blocks",blocks,"loss >=",lower)


def main():
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--panel",action="append",default=[])
    args = parser.parse_args()
    if args.panel:
        for path in args.panel:
            panel(path)
        return
    rng = Random(109)
    totals = [0]*7
    for n in range(4,8):
        v = tuple(range(n))
        assert len(trees(v))=={4:3,5:15,6:105,7:945}[n]
        for scale in (1,10000):
            r = {}
            for q in combinations(v,4):
                w = [rng.randrange(8)*scale**len(set(q)&{0,1}) for _ in range(3)]
                r.update((t,max(w)-x) for t,x in zip(resolutions(q),w))
            totals = [x+y for x,y in zip(totals,audit(v,r))]
    print("cases, triples, unary, cut, static, adaptive, tight",totals)
    v = tuple(range(5))
    r = {t:0 for q in combinations(v,4) for t in resolutions(q)}
    for x,y in ((2,3),(3,4),(4,2)):
        for t in resolutions((0,1,x,y)):
            r[t] = 7*int(t!=split(0,x,1,y))
    assert pack(v,r,{0},{1})==min(sum(r[t] for t in q) for _,q in trees(v))==7
    print("port cycle OK")


if __name__=="__main__":
    main()
