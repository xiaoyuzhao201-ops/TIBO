"""G48. Propagate complete nondominated event pairs through uncertain placements."""
from collections import Counter,defaultdict
from dataclasses import replace
from functools import lru_cache

from .character import arms,frontiers,sum2
from .placement_dp import insert,shape
from .systematics import ensure


def local(counts):
    """Separate terminal edges, including multiple labeled leaves in the same block."""
    return (((counts[1],0),),((0,counts[0]),))


@lru_cache(maxsize=32768)
def union(x,y):
    return sum2(x[0],y[0]),sum2(x[1],y[1])


@lru_cache(maxsize=16384)
def edge(x):
    return arms(x,0),arms(x,1)


def dist(space,obs):
    """One minimal mixed-radix witness for every pair of conditional Pareto frontiers."""
    leaves=space.check()
    ensure(obs.keys()<=leaves and all(type(v) is int and v in (0,1) for v in obs.values()),"bad labels")
    fixed=defaultdict(Counter)
    children=defaultdict(list)
    additions=defaultdict(list)
    for u,node in space.anchors.items():
        if u in obs:
            fixed[node][obs[u]]+=1
    for n,p in space.parent.items():
        children[p].append(n)
    multiplicity=1
    code=1
    radix={}
    for b,units in space.blocks.items():
        loc=space.options[b]
        values=Counter(obs[u] for u in units if u in obs)
        if not values:
            multiplicity*=len(loc)
        elif len(loc)==1:
            fixed[loc[0]].update(values)
        else:
            bit=1<<len(radix)
            radix[b]=code
            for j,node in enumerate(loc):
                additions[node].append((bit,local(values),j*code))
            code*=len(loc)
    data={}
    for n in reversed(space.parent):
        current={(0,local(fixed[n])):(1,0)}
        for ch in children[n]:
            dest={}
            child=data.pop(ch)
            for (a,x),(p,k) in current.items():
                for (b,y),(q,j) in child.items():
                    if a&b:
                        continue
                    insert(dest,(a|b,union(x,y)),p*q,k+j)
            current=dest
        for bit,value,idx in additions[n]:
            dest={}
            for (a,x),(p,k) in current.items():
                if a&bit:
                    insert(dest,(a if idx else a^bit,x),p,k)
                else:
                    if idx:
                        insert(dest,(a,x),p,k)
                    insert(dest,(a|bit if idx else a,union(x,value)),p,k+idx)
            current=dest
        if n!=space.root:
            nextrow=data[n]={}
            for (a,x),(p,k) in current.items():
                insert(nextrow,(a,edge(x)),p,k)
    ensure(not data and all(a==0 for a,x in current) and sum(v[0] for v in current.values())==code and
           code*multiplicity==space.count,"incomplete placement product")
    result={}
    for (a,front),(p,k) in current.items():
        owners={b:loc[(k//radix[b])%len(loc) if b in radix else 0] for b,loc in space.options.items()}
        tree=space.realize(owners)
        ensure(frontiers(shape(tree,obs))==front,"wrong frontier witness")
        result[front]=(p*multiplicity,owners)
    return result


def resolve(space,obs,block,places):
    """Restrict only one block. The union may have disconnected components, unlike a single domain."""
    if not block:
        ensure(places==("*",),"unknown unrestricted marker")
        return dist(space,obs)
    ensure(places and len(places)==len(set(places)) and set(places)<=set(space.options[block]),"bad subset")
    if tuple(places)==space.options[block]:
        return dist(space,obs)
    # Connected sets can be solved directly. A disconnected set is a
    # disjoint union of connected components of the restricted owner tree.
    nodes=set(places)
    top={}
    components=defaultdict(list)
    for n in space.options[block]:
        if n in nodes:
            top[n]=top.get(space.parent[n],n)
            components[top[n]].append(n)
    output={}
    for group in components.values():
        allowed=space.options|{block:tuple(group)}
        part=replace(space,options=allowed)
        for key,(count,choice) in dist(part,obs).items():
            if key in output:
                a,ex=output[key]
                output[key]=(a+count,ex)
            else:
                output[key]=(count,choice)
    ensure(sum(x[0] for x in output.values())*len(space.options[block])==space.count*len(places),
           "incomplete subset union")
    return output
