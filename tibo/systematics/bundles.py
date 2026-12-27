"""Exact common-edge certificates for a given laminar set of supplemental groups.

No placement orders are inferred here. The restriction is an additional
hypothesis even if all permitted choices survive a study withdrawal.
"""
from . import ensure
from .compatibility import MODES
from .insertion import unpack,packed

REGIMES=("wide","guarded","compatible")


def groups(tree,queries):
    """Use only pure groups in the supplied tree. Return outermost first."""
    q={k:i for i,k in enumerate(queries)}
    result={}
    for k in tree.pre:
        if tree.records[k]["endpoint"]!="P":
            continue
        tips=tree.descendants(k)
        ensure(len(tips)>1 and all(t in q for t in tips),"bundle with anchor or singleton")
        result[k]=frozenset(q[t] for t in tips)
    return result


def options(mode,queries,choices,profiles,total,modes=MODES):
    ensure(mode in REGIMES,"unknown placement assumption")
    for unit,a,b in zip(queries,choices,profiles,strict=True):
        ensure(a["unit"]==unit==b["unit"],"different treatment and query order")
        wide=unpack(a["hull"],total)
        primary=unpack(b["compatible"],total)
        guarded=set.union(*(unpack(b[k],total) for k in modes))
        ensure(primary and primary<=guarded<=wide,"non-nested primary, withdrawal and hull sets")
        yield dict(wide=wide,guarded=guarded,compatible=primary)[mode]


def intersections(families,domains):
    return {k:set.intersection(*(domains[i] for i in g)) for k,g in families.items()}


def pin(families,allowed,edges,domains):
    """Copy each outermost common domain to all members. Empty parents do not block children."""
    ensure(allowed<=families.keys(),"unknown co-insertion")
    owner={}
    below={}
    assigned={}
    for k,g in families.items():
        if k not in allowed:
            continue
        ensure(edges[k],"no common edge")
        inner={below.get(i) for i in g}
        ensure(len(inner)==1,"crossing or disordered group family")
        parent=inner.pop()
        ensure(not parent or g<families[parent],"non-laminar or duplicate group family")
        below.update(dict.fromkeys(g,k))
        prior={owner.get(i) for i in g}
        ensure(len(prior)==1,"crossing bundles")
        largest=prior.pop() or k
        if largest!=k:
            ensure(g<families[largest] and edges[largest]<=edges[k],"non-laminar or inconsistent bundle")
        owner.update(dict.fromkeys(g,largest))
        assigned[k]=largest
    new=[edges[owner[i]] if i in owner else x for i,x in enumerate(domains)]
    ensure(all(x and x<=old for x,old in zip(new,domains,strict=True)),"domain expansion")
    return assigned,owner,new


def certificates(families,edges,assigned):
    for k in sorted(families):
        yield dict(id=k,units=len(families[k]),edges=len(edges[k]),positions=packed(edges[k]),
                   retained=int(k in assigned),largest=assigned.get(k,""))


def placements(queries,old,owner,new):
    for i,(q,before,after) in enumerate(zip(queries,old,new,strict=True)):
        yield dict(unit=q,largest=owner.get(i,""),original=len(before),remaining=len(after),positions=packed(after))
def conditions(tree,queries,families,edges,assigned,old_bounds,new_bounds,reverse,targets):
    """Minimal clauses on groups for each endpoint and candidate in one fit.

    For a crossing unit, any eligible group enclosing it whose common domain
    lies on the required side suffices. Such groups form an ancestor chain.
    Conditions are conjoined across units and disjoined across endpoints.
    """
    from .extensions import bits,fixed
    families_at={}
    for k in assigned:
        for i in families[k]:
            families_at.setdefault(i,[]).append(k)
    preorder={k:i for i,k in enumerate(tree.pre,1)}
    end={}
    for k in reversed(tree.pre):
        end[k]=end[tree.children[k][-1]] if tree.children[k] else preorder[k]
    for name,(key,added) in targets.items():
        v=reverse[key]
        terms={}
        for witness in fixed(new_bounds[key]).get(added,""):
            start=preorder[v]+(witness=="D")
            lo,hi=old_bounds[key][:2] if witness=="D" else old_bounds[key][2:]
            ensure(lo&~added==added&~hi==0,"invalid projection to a wider endpoint")
            clauses={}
            for i in bits(hi^lo):
                want=(added>>i)&1
                opts=[k for k in families_at.get(i,()) if all((start<=p<=end[v])==want for p in edges[k])]
                ensure(opts,"missing group restriction for an ambiguous placement")
                clauses[queries[i]]=opts
            terms[witness]=clauses
        ensure(terms,"no endpoint before assumption audit")
        yield name,terms


def minimal(items):
    selected=[]
    for item in sorted(set(items),key=lambda g:(len(g),sorted(g))):
        if not any(s<=item for s in selected):
            selected.append(item)
    return selected


def dependence(terms):
    """Return all minimal sufficient sets of outer components and essential assertions."""
    import json
    for name,fits in sorted(terms.items()):
        sufficient=[frozenset()]
        essential=set()
        for choices in fits.values():
            local=[]
            individually=[]
            for clauses in choices.values():
                local.append(frozenset(seq[0] for seq in clauses.values()))
                individually.append({seq[0] for seq in clauses.values() if len(seq)==1})
            sufficient=minimal(a|b for a in sufficient for b in local)
            essential.update(set.intersection(*individually))
        required=frozenset.intersection(*sufficient)
        pack=lambda x:json.dumps(x,ensure_ascii=False,sort_keys=True,separators=(",",":"))
        yield dict(id=name,minimum=len(sufficient[0]),necessary=",".join(sorted(required)),
                   essential=",".join(sorted(essential)),components=pack([sorted(v) for v in sufficient]),
                   conditions=pack(fits))
