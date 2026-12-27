"""Exact score trade-offs among at most three independent study weights.

Points are integer score vectors. Use the positive orthant, retaining
ties on faces where every coordinate of the weight is strictly positive.
"""
from math import gcd
from . import ensure


def skyline(values):
    """Maxima for product order. A Fenwick tree handles the 3-D sweep."""
    ordered=sorted(set(values),reverse=True)
    ensure(ordered,"empty score vector")
    n=len(ordered[0])
    ensure(0<n<=3 and all(len(x)==n for x in ordered),"require 1..3 sources")
    if n==1:
        return [ordered[0]]
    if n==2:
        result=[]
        for v in ordered:
            if not result or v[1]>result[-1][1]:
                result.append(v)
        return result
    index={q:i+1 for i,q in enumerate(sorted({p[1] for p in ordered},reverse=True))}
    seen=[None]*(len(index)+1)
    answer=[]
    for score in ordered:
        i=index[score[1]]
        higher=False
        while i:
            if seen[i] is not None and seen[i]>=score[2]:
                higher=True
                break
            i-=i&-i
        if higher:
            continue
        answer.append(score)
        i=index[score[1]]
        while i<len(seen):
            if seen[i] is None or seen[i]<score[2]:
                seen[i]=score[2]
            i+=i&-i
    return answer


def primitive(v):
    g=gcd(*v)
    ensure(g and all(x>=0 for x in v),"invalid homogeneous coordinate")
    return tuple(x//g for x in v)


def dot(p,w):
    return sum(a*b for a,b in zip(p,w,strict=True))


def clip(vertices,d):
    """Clip a closed ordered segment or simplex polygon by d.w >= 0.

    Intersection rays are cross-multiplied with integer arithmetic. Preserve
    zero-dimensional faces, as a strict positive weight can lie on such a face.
    """
    out={}
    previous=vertices[-1]
    last=dot(previous,d)
    for vertex in vertices:
        now=dot(vertex,d)
        if last*now<0:
            cross=primitive(tuple(abs(now)*a+abs(last)*b for a,b in zip(previous,vertex,strict=True)))
            out[cross]=True
        if now>=0:
            out[vertex]=True
        previous,last=vertex,now
    return list(out)


def cone(point,competitors):
    """Return one strict witness if it exists, plus the entire closed section."""
    n=len(point)
    region=[tuple(int(i==j) for j in range(n)) for i in range(n)]
    for other in competitors:
        if point==other:
            continue
        d=tuple(x-y for x,y in zip(point,other,strict=True))
        region=clip(region,d)
        if not region:
            return (),()
    total=primitive(tuple(map(sum,zip(*region))))
    return (total if min(total)>0 else ()),tuple(region)


def winners(front):
    """Classify every Pareto point. In 2D only upper-hull neighbours can bind."""
    if len(front[0])!=2:
        return {v:cone(v,front) for v in front}
    chain=[]
    for p in front:
        while len(chain)>=2:
            a,b=chain[-2:]
            # b strictly below the chord from a to p has no supporting ray.
            if (a[0]-b[0])*(p[1]-a[1])<=(a[0]-p[0])*(b[1]-a[1]):
                break
            chain.pop()
        chain.append(p)
    result=dict.fromkeys(front,((),()))
    for i,p in enumerate(chain):
        result[p]=cone(p,chain[max(0,i-1):i+2])
    return result
