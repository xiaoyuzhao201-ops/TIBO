"""Exact parsimony classes of all labelled rooted binary resolutions of a soft tree.

A class is a cost and the *set* of tied gain/loss pairs for each of two
root states. Multiplicity counts trees, never internal-state assignments.
For each class and fixed state we also keep the union of all possible
original node states as an integer bitset. This is a marginal report,
not license to choose the states of different vertices independently.
"""
from collections import Counter,defaultdict
from functools import lru_cache
from itertools import product
from math import comb,prod
from .ancestry import _order
from .validate import require


def ways(n):
    """(2n-3)!! for n distinctly labelled children of an unresolved fork."""
    return prod(range(3,2*n-2,2))


def add(out,profile,n,masks):
    if profile in out:
        old,a,b=out[profile]
        out[profile]=(old+n,a|masks[0],b|masks[1])
    else:
        out[profile]=(n,masks[0],masks[1])


def combine_fork(children,edge):
    """Sum disjoint labelled bipartitions, exploiting exchangeable child distributions."""
    groups=defaultdict(list)
    for d in children:
        groups[tuple(sorted((profile,counts[0]) for profile,counts in d.items()))].append(d)
    options=[]
    for kind,items in groups.items():
        group={}
        for profile,weight in kind:
            # Each labelled child could occupy each position of its type. Union the
            # existential state flags for that position, but count its weight only once.
            x=y=0
            for item in items:
                x|=item[profile][1]
                y|=item[profile][2]
            group[profile]=(weight,x,y)
        options.append(group)
    target=tuple(map(len,groups.values()))

    @lru_cache(maxsize=None)
    def join(counts):
        i=next(i for i,n in enumerate(counts) if n)
        if sum(counts)==1:
            return options[i]
        answer={}
        # Place a distinguished labelled child in the left part. No division by symmetry.
        for a in product(*(range(int(i==j),n+1) for j,n in enumerate(counts))):
            if a==counts:
                continue
            b=tuple(n-k for n,k in zip(counts,a))
            mult=prod(comb(n-(i==j),k-(i==j)) for j,(n,k) in enumerate(zip(counts,a)))
            left,right=join(a),join(b)
            for p,v in left.items():
                for q,w in right.items():
                    result=[]
                    flags=[]
                    for state in range(2):
                        c,x,m=edge(p,state)
                        d,y,h=edge(q,state)
                        count=tuple(sorted({(g+k,l+r) for g,l in x for k,r in y}))
                        result.append((c+d,count))
                        flags.append((v[1] if m&1 else 0)|(v[2] if m&2 else 0)|
                                     (w[1] if h&1 else 0)|(w[2] if h&2 else 0))
                    add(answer,tuple(result),v[0]*w[0]*mult,flags)
        return answer

    require(len(children)>=2,"cannot refine a unary fork")
    result=join(target)
    join.cache_clear()
    require(sum(q[0] for q in result.values())==ways(len(children))*prod(
        sum(q[0] for q in d.values()) for d in children),"missing binary completions")
    return result


def infer(children,root,observed,costs=((0,1),(1,0)),allowed=(0,),states=(0,1)):
    """Parsimony is optimized separately on each topology. No topology probability model."""
    order=_order(children,root,())
    require(len(states)==2 and len(set(states))==2 and allowed and set(allowed)<=set(states),"bad root states")
    require(len(costs)==2 and all(len(row)==2 and row[i]==0 and row[1-i]>0 and all(type(x)is int for x in row)
                                for i,row in enumerate(costs)),"requires two positive transition costs")
    require(all(k in order and not children.get(k) and x in states for k,x in observed.items()),
            "expected one state per coded tip")
    require(children.get(root) or root not in observed or observed[root] in allowed,"impossible singleton root")
    index={k:i for i,k in enumerate(order)}

    @lru_cache(maxsize=None)
    def edge(profile,state):
        scores=[(c+costs[state][y],y) for y,(c,counts) in enumerate(profile) if counts]
        best=min(scores)[0]
        ties={y for d,y in scores if d==best}
        counts={(a+int(state<y),b+int(state>y)) for y in ties for a,b in profile[y][1]}
        return best,tuple(sorted(counts)),sum(1<<y for y in ties)

    data={}
    edges={}
    for k in reversed(order):
        child=children.get(k,())
        if child:
            group=combine_fork([data.pop(v) for v in child],edge)
            for v in child:
                edges[v]=dict(parent=k,path="edge" if len(child)==2 else "one_or_more_edges")
        else:
            available=tuple((0,((0,0),)) if k not in observed or s==observed[k] else (0,()) for s in states)
            group={available:(1,0,0)}
        bit=1<<(2*index[k])
        data[k]={p:(n,x|bit,y|(bit<<1)) for p,(n,x,y) in group.items()}

    solutions=Counter()
    possible=0
    for profile,(weight,m0,m1) in data[root].items():
        pool=[i for i,v in enumerate(states) if v in allowed and profile[i][1]]
        score=min(profile[i][0] for i in pool)
        optimal=tuple(i for i in pool if profile[i][0]==score)
        support=tuple(sorted({g_l for i in optimal for g_l in profile[i][1]}))
        require(all(g*costs[0][1]+l*costs[1][0]==score for g,l in support),"cost and count diverge")
        solutions[score,support,optimal]+=weight
        for i in optimal:
            possible|=(m0,m1)[i]
    edge.cache_clear()
    total=sum(solutions.values())
    expected=prod(ways(len(children.get(k,()))) for k in order)
    require(total==expected,"refinement multiplicity drift")
    nodes={k:[states[i] for i in range(2) if possible & (1<<(2*j+i))] for j,k in enumerate(order)}
    require(all(nodes.values()) and all(nodes[k]==[x] for k,x in observed.items()),"empty or inconsistent marginal")
    records=[dict(cost=c,gains_losses=[list(gl) for gl in counts],root_states=[states[i] for i in roots],
                  topologies=str(weight)) for (c,counts,roots),weight in sorted(solutions.items())]
    gains=sorted({g for _,counts,_ in solutions for g,_ in counts})
    mandatory=sorted(set.intersection(*({g for g,_ in pairs} for _,pairs,_ in solutions)))
    return dict(method="binary_refinements",root=root,states=list(states),observed_tips=sorted(observed),
        positive=sum(x==states[1] for x in observed.values()),
        unknown=sum(not children.get(k) for k in order)-len(observed),forks=sum(len(v)>2 for v in children.values()),
        topologies=str(total),classes=records,possible_gains=gains,gains_possible_on_every_tree=mandatory,
        nodes=nodes,edges=edges)


def execute(model,matrix):
    states=model["states"]
    result=infer(matrix.children,matrix.root,matrix.coding(model["field"],model["scope"],states),
                 model["costs"],model.get("root",states),states)
    return dict(model=model["id"],matrix=model["matrix"],field=model["field"],scope=model["scope"],**result)
