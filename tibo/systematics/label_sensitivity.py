"""Exact distance to compatibility of a reference label on a fixed sample hierarchy."""
from . import ensure
from .extensions import bits

POLICIES=("either","target_only","other_only")


def interval(tree,v):
    a,b=tree.bounds[v]
    return ((1<<(b-a+1))-1)<<a


def add(old,new):
    if old is None or old[0]>new[0]:
        return new
    if old[0]<new[0]:
        return old
    return old[0],old[1]+new[1],old[2]&new[2],old[3]|new[3],min(old[4],new[4])


def drop(state,mask):
    score,n,required,possible,example=state
    return score+mask.bit_count(),n,required|mask,possible|mask,example|mask


def optimize(tree,target,other,policy="either"):
    """Count optimal sets of excluded known tips. Preserve >=2 targets and >=1 comparator."""
    ensure(policy in POLICIES and target>=0 and other>=0 and not target&other and
           (target|other).bit_length()<=len(tree.tips),"invalid two-colour partition")
    may_a=policy!="other_only"
    may_b=policy!="target_only"
    best=None
    # The MRCA of the retained targets must branch toward two or more target leaves.
    ancestors=set()
    for i in bits(target):
        p=tree.parent[tree.leaf[tree.tips[i]]]
        while p and p not in ancestors:
            ancestors.add(p)
            p=tree.parent[p]
    for v in tree.pre:
        if v not in ancestors:
            continue
        block=interval(tree,v)
        removed=target&~block
        if (removed and not may_a) or (target&block).bit_count()<2:
            continue
        states={(0,bool(other&~block)):drop((0,1,0,0,0),removed)}
        for c in tree.children[v]:
            region=interval(tree,c)
            a,b=target&region,other&region
            if not a:
                if b:
                    tmp={}
                    for (n,h),entry in states.items():
                        tmp[n,True]=add(tmp.get((n,True)),entry)
                    states=tmp
                continue
            fresh={}
            for (n,h),entry in states.items():
                if not b or may_b:
                    k=(min(2,n+1),h)
                    fresh[k]=add(fresh.get(k),drop(entry,b))
                if b and may_a:
                    k=(n,True)
                    fresh[k]=add(fresh.get(k),drop(entry,a))
            states=fresh
            if not states:
                break
        if (2,True) in states:
            best=add(best,states[2,True])
    return best


def diagnostic(tree,labels,case):
    name=case["name"]
    field="ref_"+case["rank"]
    known={r["unit"]:r for r in labels if r[field]}
    target=other=0
    for u,r in known.items():
        if r[field]==name:
            target|=1<<tree.position[u]
        else:
            other|=1<<tree.position[u]
    def units(mask):
        return sorted(tree.tips[i] for i in bits(mask))
    def results():
        for v in tree.pre:
            if not tree.children[v]:
                continue
            mask=interval(tree,v)
            if target&mask and other&mask and target&~mask:
                yield ((target|other)&mask).bit_count(),tree.n(v),v
    size,n,node=min(results())
    mask=interval(tree,node)
    first=units(mask&target)[0]
    second=units(target&~mask)[0]
    third=units(mask&other)[0]
    basis=dict(rank=case["rank"],label=name,branch=node,known=size,units=n,inside=first,outside=second,
               intervening=third,other_label=known[third][field],inside_name=known[first]["lookup"],
               outside_name=known[second]["lookup"],intervening_name=known[third]["lookup"])
    for policy in POLICIES:
        answer=optimize(tree,target,other,policy)
        score,count,must,may,example=answer if answer else ("",0,0,0,0)
        if answer:
            keep=target&~example
            contrast=other&~example
            ensure(keep.bit_count()>=2 and contrast and example.bit_count()==score and
                   not must&~example and not example&~may,"invalid diagnostic result")
            for v in tree.pre:
                if tree.children[v]:
                    group=interval(tree,v)
                    ensure(not (group&keep and keep&~group and group&contrast),"remaining label crossing")
        yield dict(**basis,policy=policy,minimum=score,solutions=count,required=",".join(units(must)),
                   possible=",".join(units(may)),example=",".join(units(example)))


def review(tree,labels,tests):
    for case in tests:
        if case["status"]=="crossing":
            yield from diagnostic(tree,labels,case)
