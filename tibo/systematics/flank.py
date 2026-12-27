"""Unrooted four-colour counts around a chosen edge, including unresolved cells.

For an ABC triple, its median has three different directions to the selected
tips. The quartet is AB|CD exactly if D is in the direction of C. If D lies
in a fourth direction the quartet stays unresolved. This method only needs
the marginal counts in directions, not an ordering of a multifurcation.
"""
import re
from math import prod
from . import ensure

TOKEN=re.compile(r"[()]|\d+")
ZERO=(0,0,0,0)
UNIT=tuple(tuple(int(i==j) for j in range(4)) for i in range(4))


def quartets(tree,labels):
    """Trusted numeric tree. The mapping omits tips not used in this comparison."""
    # Inactive subtrees are suppressed as we stream numeric Newick.
    # Keep one table per branch point and reconstruct its outward row later.
    stack=[[]]
    tables=[]
    for part in TOKEN.findall(tree):
        if part=="(":
            stack.append([])
        elif part==")":
            branches=stack.pop()
            if not branches:
                continue
            if len(branches)==1:
                stack[-1].append(branches[0])
                continue
            partial=tuple(map(sum,zip(*branches)))
            stack[-1].append(partial)
            if sum(partial[:3])>=2:
                tables.append((partial,branches))
        else:
            colour=labels.get(int(part))
            if colour is not None:
                stack[-1].append(UNIT[colour])
    ensure(len(stack)==1 and len(stack[0])<=1,"inconsistent numeric tree")
    total=stack[0][0] if stack[0] else ZERO
    n=prod(total)
    if not n:
        return total+ZERO
    a,b,c,d=total
    ab=ac=bc=0
    for (a0,b0,c0,d0),cells in tables:
        cells.append((a-a0,b-b0,c-c0,d-d0))
        if len(cells)<3:
            continue
        xy=xz=yz=0
        for x,y,z,_ in cells:
            xy+=x*y
            xz+=x*z
            yz+=y*z
        for x,y,z,w in cells:
            if not w:
                continue
            ab+=z*w*((a-x)*(b-y)-xy+x*y)
            ac+=y*w*((a-x)*(c-z)-xz+x*z)
            bc+=x*w*((b-y)*(c-z)-yz+y*z)
    u=n-ab-ac-bc
    ensure(min(ab,ac,bc,u)>=0,"impossible quartet resolution count")
    return total+(ab,ac,bc,u)


def masks(values):
    while values:
        term=values&-values
        yield term
        values^=term


def away_from_a(tree,tipbits,flanks):
    """For each b and c retain the nested stems on the side away from tip a.

    Bits refer to *matched identities*. Only these bits will be compared.
    A bipartition with every b and c on the side of a cannot bound an arm
    from the median of abc to a, b or c. Hence ignore all such partitions.
    """
    a,b,c=flanks
    ensure(a>0 and a&(a-1)==0 and a&(b|c)==0 and b&c==0,"expected disjoint flanks and one A")
    stack=[0]
    relevant=[]
    tracked=b|c
    for token in TOKEN.findall(tree):
        if token=="(":
            stack.append(0)
        elif token==")":
            group=stack.pop()
            stack[-1]|=group
            if group&(a|tracked):
                relevant.append(group)
        else:
            stack[-1]|=tipbits.get(int(token),0)
    inside,=stack
    if not inside&a:
        return inside,{}
    paths={x:[x,inside^a] for x in masks(inside&tracked)}
    for part in relevant:
        side=part^inside if part&a else part
        for x in masks(side&tracked):
            paths[x].append(side)
    return inside,{x:tuple(sorted(set(v),key=int.bit_count)) for x,v in paths.items()}


def destinations(paths,b,c,other):
    """Return D masks resolving as AB, AC, BC or a star, in this order."""
    def stem(x,y):
        prev=x
        for s in paths[x]:
            if y&s:
                return prev,s
            prev=s
        raise ValueError("lacking common ancestor")
    left,base=stem(b,c)
    right,check=stem(c,b)
    ensure(base==check and left&right==0,"inconsistent MRCA")
    return right&other,left&other,other&~base,other&base&~(left|right)


def compare(first,second,flanks):
    """Matrix of paired resolutions on the very same quartets."""
    common=first[0]&second[0]
    a,b,c=map(lambda m:m&common,flanks)
    d=common&~(a|b|c)
    result=[0]*16
    sides=tuple(q.bit_count() for q in (a,b,c,d))
    if prod(sides):
        for y in masks(b):
            for z in masks(c):
                s=destinations(first[1],y,z,d)
                t=destinations(second[1],y,z,d)
                for k,x in enumerate(s):
                    if x:
                        for j,v in enumerate(t):
                            result[4*k+j]+=(x&v).bit_count()
    ensure(sum(result)==prod(sides),"incomplete resolution matrix")
    return sides,tuple(result)
