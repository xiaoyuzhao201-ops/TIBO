"""Comparisons of published unrooted gene trees to labelled Kew reference edges.

Only observed topologies enter these calculations. Separate exact counts,
the mean of within-locus fractions, and whole-split concordance.
"""
from fractions import Fraction
from math import fsum, prod

from . import DATA, ensure

LOCI=DATA/"loci"
FOCAL=("k4-n00003","k4-n00063","k4-n00091","k4-n00233","k4-n04683","k4-n06070",
       "k4-n08958","k4-n13437","k4-n20376","k4-n20527","k4-n20555","k4-n35575")
STATES=".123*"
DETAIL=("a","b","c","d","ab","ac","bc")
COUNT=("genes","decisive","ab","ac","bc","other")
METRICS=("f_ab","f_ac","f_bc","q_ab","q_ac","q_bc","gcf","pooled_q_ab",
         "min_without_one","max_without_one")
TOTAL=("quartets_ab","quartets_ac","quartets_bc")


def sides(tree,node):
    """Four incident directions around an original, non-crown internal edge."""
    ensure(node in tree.records and node!=tree.root and len(tree.children[node])==2,
           "need a non-root internal Kew 4.0 node")
    a,b=tree.children[node]
    p=tree.parent[node]
    c,=[s for s in tree.children[p] if s!=node]
    return a,b,c,p


def mark(values):
    a,b,c,d,x,y,z=values
    n=a*b*c*d
    if min(values)<0 or x+y+z!=n:
        raise ValueError("not a complete nonnegative quartet partition")
    return "." if n==0 else "1" if x==n else "2" if y==n else "3" if z==n else "*"


def strict(values, total, n, omit=None):
    """Use exact rationals whenever floating point may change a majority."""
    if not n:
        return ""
    if abs(total-n/2)>1e-10:
        return int(total>n/2)
    parts=[Fraction(r[4],prod(r[:4])) for r in values]
    return int((sum(parts)-(max(parts) if omit is not None else 0))*2>n)


def summary(node,records):
    marks="".join(map(mark,records))
    useful=[r for r,t in zip(records,marks) if t!="."]
    n=len(useful)
    ans=dict(node=node,genes=len(marks),decisive=n,ab=marks.count("1"),
             ac=marks.count("2"),bc=marks.count("3"),other=marks.count("*"),states=marks)
    absolute=[sum(x) for x in zip(*(r[4:] for r in useful))] if n else [0]*3
    ans.update(zip(TOTAL,absolute))
    values=[None]*len(METRICS)
    strict_mean=stable=""
    if n:
        ab,ac,bc=zip(*[(x/(x+y+z),y/(x+y+z),z/(x+y+z)) for _,_,_,_,x,y,z in useful])
        f=[fsum(t) for t in (ab,ac,bc)]
        q=[x/n for x in f]
        strict_mean=strict(useful,f[0],n)
        low=high=None
        if n>1:
            strong=max(ab)
            low=(f[0]-strong)/(n-1)
            high=(f[0]-min(ab))/(n-1)
            stable=strict(useful,f[0]-strong,n-1,ab.index(strong))
        values=[*f,*q,ans["ab"]/n,absolute[0]/sum(absolute),low,high]
    ans.update({k:"" if x is None else format(x,".15g") for k,x in zip(METRICS,values,strict=True)})
    ans.update(strict_mean=strict_mean,strict_after_any_one=stable)
    return ans
