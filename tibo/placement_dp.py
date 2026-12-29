"""G42. Exact histogram of per-placement parsimony and all tied event vectors.

A message consists of costs for a parent in state 0 or 1, accompanied by a
bit set of possible gains at each minimum. Histograms count distinct labeled
block placements. Tied histories are carried as a set and never multiplied.
"""

from collections import defaultdict
from functools import lru_cache
from math import prod

from .character import RATES, ROOTS, frontiers, optimum, roots
from .systematics import ensure

ZERO=(0,1,0,1)


def bits(s):
    while s:
        item=s&-s
        yield item.bit_length()-1
        s-=item


@lru_cache(maxsize=16384)
def sumset(a,b):
    if a.bit_count()>b.bit_count():
        a,b=b,a
    result=0
    for i in bits(a):
        result|=b<<i
    return result


def combine(left,right):
    a,x,b,y=left
    c,z,d,w=right
    return a+c,sumset(x,z),b+d,sumset(y,w)


def best(a,x,b,y):
    if a==b:
        return a,x|y
    return (a,x) if a<b else (b,y)


def transmit(value,rates):
    """Include exactly one edge from a parent to this node; omit it at the actual root."""
    a,x,b,y=value
    gain,loss=rates
    return (*best(a,x,b+gain,y<<1),*best(b,y,a+loss,x))


def terminal(states,rates):
    gain,loss=rates
    pos=states.count(1)
    neg=states.count(0)
    return pos*gain,1<<pos,neg*loss,1


def winners(value,root,rates):
    gain,loss=rates
    eligible=roots(root)
    low=min(value[2*k] for k in eligible)
    vectors=[]
    for k in eligible:
        if value[2*k]!=low:
            continue
        for x in bits(value[2*k+1]):
            y,rem=divmod(low-gain*x,loss)
            ensure(not rem and y>=0,"event vectors cannot be recovered")
            vectors.append((k,x,y))
    ensure(vectors,"empty tie set")
    return low,tuple(vectors)


def insert(d,key,n,assignment):
    if key in d:
        old,one=d[key]
        d[key]=old+n,min(one,assignment)
    else:
        d[key]=n,assignment


def join(left,right):
    """Only combine disjoint placements on distinct child branches."""
    result={}
    for (m,x),(a,r) in left.items():
        for (n,y),(b,s) in right.items():
            if not m&n:
                insert(result,(m|n,combine(x,y)),a*b,r+s)
    return result


def attach(table,bit,value,owner,required):
    """Once we reach a block's top position, the block must have been seen exactly once."""
    result={}
    for (m,s),(n,r) in table.items():
        if m&bit:
            insert(result,(m^bit if required else m,s),n,r)
        else:
            if not required:
                insert(result,(m,s),n,r)
            insert(result,(m if required else m|bit,combine(s,value)),n,r+owner)
    return result


def shape(tree,obs):
    parts={}
    for n in reversed(tree.pre):
        parts[n]=tuple(parts.pop(c) for c in tree.children[n]) if tree.children[n] else obs.get(tree.records[n]["sample"])
    return parts[tree.root]


def score(space,obs,cost):
    """Return the distribution given a cost ratio, separately for each root convention."""
    leaves=space.check()
    ensure(obs.keys()<=leaves and all(type(x) is int and x in (0,1) for x in obs.values()),"illegal observation")
    rates=RATES[cost]
    resident=defaultdict(list)
    for u,n in space.anchors.items():
        resident[n].append(obs.get(u))
    # Mixed-radix assignment code. Zero selects the top, and is also a valid
    # representative for all entirely unknown blocks factored out below.
    variable=defaultdict(list)
    direct={}
    hidden=1
    base=1
    radix={}
    for b in sorted(space.blocks):
        places=space.options[b]
        values=[obs.get(u) for u in space.blocks[b]]
        if len(places)==1:
            resident[places[0]].extend(values)
        elif not any(v is not None for v in values):
            hidden*=len(places)
        else:
            bit=1<<len(radix)
            radix[b]=base
            value=terminal(values,rates)
            for j,n in enumerate(places):
                variable[n].append((bit,value,j*base,j==0))
            base*=len(places)
    ensure(base*hidden==space.count,"wrong mixed-radix projection")
    children=defaultdict(list)
    for node,parent in space.parent.items():
        children[parent].append(node)
    carry={}
    peak=0
    for node in reversed(space.parent):
        table={(0,terminal(resident[node],rates)):(1,0)}
        for child in children[node]:
            table=join(table,carry.pop(child))
            peak=max(peak,len(table))
        for op in variable[node]:
            table=attach(table,*op)
            peak=max(peak,len(table))
        if node!=space.root:
            result={}
            for (mask,state),(n,r) in table.items():
                insert(result,(mask,transmit(state,rates)),n,r)
            carry[node]=result
    ensure(not carry and table and all(mask==0 for mask,state in table) and
           sum(n for n,r in table.values())==base,"unclosed allocation")
    grouped={}
    for root in ROOTS:
        hist={}
        for (_,value),(n,r) in table.items():
            insert(hist,winners(value,root,rates),n*hidden,r)
        ensure(sum(n for n,r in hist.values())==space.count,"incomplete allocation histogram")
        grouped[root]=hist
    examples={}
    for hist in grouped.values():
        for _,r in hist.values():
            ensure(0<=r<base,"out of range placement")
            if r not in examples:
                examples[r]={b:values[(r//radix[b])%len(values) if b in radix else 0] for b,values in space.options.items()}
    for r,choice in examples.items():
        tree=space.realize(choice)
        ensure(leaves==tree.leaf.keys(),"scope changed")
        fixed=frontiers(shape(tree,obs))
        for root,hist in grouped.items():
            for result,(_,example) in hist.items():
                if example==r:
                    ensure(optimum(fixed,root,cost)==result,"independent witness disagreement")
    return grouped,examples,dict(active=len(radix),observable_placements=base,neutral_factor=hidden,peak=peak)
