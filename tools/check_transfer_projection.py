"""Independently restrict and enumerate tip-conditioned comparisons on tiny trees."""
from itertools import combinations,product
import random,sys
from pathlib import Path
HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE),str(HERE.parent)]
from check_paired_tips import shapes,binary,brute,encoded,require
from tibo.systematics.transfer import parse_graph,single


def check():
    randomizer=random.Random(1037)
    counts=[0,0,0,0]
    def audit(s,t,m,bound,n):
        x=[0,*randomizer.sample(range(1,m+1),m)]
        y=[0,*randomizer.sample(range(1,m+1),m)]
        refs={x[i]:y[i] for i in range(1,n+1)}
        expected=brute(s,t,n,bound)
        g=parse_graph(encoded(s,x)+";",m)
        h=parse_graph(encoded(t,y)+";",m)
        counts[0]+=1
        for i in range(1,bound+1):
            r=single(g,h,x[i],y[i],refs)
            require(r["both"]==(i in expected),(s,t,i,"wrong missing indicator"))
            if not r["both"]:
                require("opportunities" not in r,"scored missing observation")
                counts[3]+=1
                continue
            require([r[k] for k in ("references","same","conflict","unresolved")]==expected[i],(s,t,i,r,expected))
            counts[1]+=1
            counts[2]+=r["opportunities"]
    for m in range(3,7):
        trees=list(shapes(list(range(1,m+1))))
        for n in sorted({m,m-1,3}):
            for a,b in product(filter(binary,trees),trees):
                audit(a,b,m,m,n)
    pool=[t for n in range(3,8) for keys in combinations(range(1,8),n) for t in shapes(list(keys))]
    chosen=[g for g in pool if binary(g)]
    for m in range(1,8):
        for n in sorted({0,m,max(0,m-2)}):
            for i in range(500):
                audit(randomizer.choice(chosen),randomizer.choice(pool),7,m,n)
    print(dict(zip(("trees","observed","quartets","missing"),counts)))


if __name__=="__main__":
    check()
