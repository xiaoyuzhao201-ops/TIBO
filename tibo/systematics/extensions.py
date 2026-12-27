"""Sharp cluster envelopes of independent insertions on a fixed rooted tree.

For a given node, an anchor-bearing cluster can be witnessed at its crown or
at the top of its stem. Either boundary is universal precisely when no query
can choose both inside and outside it. See docs/research/96.
"""
from collections import defaultdict,Counter
from . import DATA,GEN,ensure,rows
from .compare import signature
from .tree import Index


def bits(mask):
    while mask:
        low=mask&-mask
        yield low.bit_length()-1
        mask-=low


def limits(tree,domains):
    """Return forced and possible query masks at both endpoints of each arc.

    Domains use one-based preorder coordinates. The root coordinate denotes
    the virtual stem. Prefix and suffix unions handle even large polytomies.
    """
    at=dict.fromkeys(tree.pre,0)
    for j,positions in enumerate(domains):
        ensure(positions,"empty candidate domain")
        bit=1<<j
        for i in positions:
            ensure(1<=i<=len(tree.pre),"position outside the anchor topology")
            at[tree.pre[i-1]]|=bit
    inside={}
    for v in reversed(tree.pre):
        m=at[v]
        for k in tree.children[v]:
            m|=inside[k]
        inside[v]=m
    all_bits=(1<<len(domains))-1
    ensure(inside[tree.root]==all_bits,"unrepresented query")
    outside={tree.root:0}
    for v in tree.pre:
        excluded=outside.pop(v)
        children=tree.children[v]
        own=at[v]
        parent_side=excluded|own
        left=0
        for k in children:
            outside[k]=parent_side|left
            left|=inside[k]
        right=0
        for k in reversed(children):
            outside[k]|=right
            right|=inside[k]
        lo=all_bits^parent_side
        hi=all_bits^excluded
        ensure(lo&~left==hi&~inside[v]==0 and lo&~hi==0,"incorrect inclusion bounds")
        yield v,(lo,left,hi,inside[v])


def fixed(pair):
    dmin,dmax,imin,imax=pair
    result={}
    if dmin==dmax:
        result[dmin]="D"
    if imin==imax:
        result[imin]=result.get(imin,"")+"I"
    return result


def agreed(tests):
    """A different endpoint may witness the same set on another optimum."""
    options=[fixed(item) for item in tests]
    ensure(options,"empty backbone comparison")
    return {mask:",".join(v[mask] for v in options) for mask in sorted(set.intersection(*(set(v) for v in options)))}


def anchor_map(tree,bindings):
    """Map all clades to exact anchor membership keys and verify uniqueness."""
    below={}
    keys={}
    for v in reversed(tree.pre):
        sample=tree.records[v]["sample"]
        mask=1<<bindings[sample] if sample else sum(below.pop(k) for k in tree.children[v])
        below[v]=mask
        keys[v]=mask
    ensure(keys[tree.root]==(1<<len(bindings))-1 and len(set(keys.values()))==len(tree.pre),"ambiguous anchor masks")
    return keys


def peer_test(tree,units,sample_map):
    """Compare to every actual peer sample in that study, including additions."""
    present=[sample_map[u] for u in units if u in sample_map]
    n=len(present)
    if n<2:
        return ("singleton" if n else "unseen"),n,"",""
    if n==len(tree.tips):
        return "no_context",n,"",""
    v=tree.mrca(present)
    if tree.n(v)==n:
        return "same",n,v,""
    ids=set(present)
    for c in tree.children[v]:
        below=set(tree.descendants(c))
        if not ids.isdisjoint(below) and below-ids:
            return "crossing",n,v,c
    return "unresolved",n,v,""


class Universe:
    def __init__(self,units,extent=None):
        self.units=units
        self.anchors={r["kew4"]:k for k,r in units.items() if r["kew4"]}
        self.order=sorted(self.anchors)
        self.labels={s:i for i,s in enumerate(self.order)}
        self.queries=sorted(k for k,r in units.items() if not r["kew4"])
        ensure(len(self.anchors)+len(self.queries)==len(units),"non-injective anchor register")
        self.sources={k:r["materials"].split(",") for k,r in units.items()}
        self.peers={}
        self.sample_map={}
        for label in ("nuclear","chen","onekp","kew4"):
            folder=DATA/"kew4" if label=="kew4" else GEN
            tree=Index(dict(id=r["id"],parent=r["parent"],sample=r["sample"]) for r in rows(folder/(label+".tsv.gz")))
            mapping={k:r[label] for k,r in units.items() if r[label]}
            ensure(len(mapping)==len(tree.tips) and set(mapping.values())==tree.leaf.keys(),"peer sample mismatch")
            self.sample_map[label]=mapping
            self.peers[label]=tree
        self.previous={r["id"] for r in rows((extent or DATA/"extent")/"hierarchy.tsv.gz") if r["parent"] and not r["sample"]}

    def candidates(self,anchor,additions):
        return frozenset([self.anchors[self.order[i]] for i in bits(anchor)]+[self.queries[i] for i in bits(additions)])

    def decisions(self,basis,tests):
        """Keep one row per distinct anchor-bearing group, preserving all witnesses."""
        for mask,(source,uid) in basis.items():
            ensure(all(mask in trial for trial in tests),"anchor absent from tied backbone")
            for additions,witnesses in agreed([trial[mask] for trial in tests]).items():
                group=self.candidates(mask,additions)
                if len(group)==1:
                    continue
                members=[item for u in group for item in self.sources[u]]
                node="tbg"+signature(members)
                record=dict(id=node,anchor=source,anchor_id=uid,anchors=mask.bit_count(),
                            additions=additions.bit_count(),units=len(group),occurrences=len(members),
                            endpoint=witnesses,previous=int(node in self.previous))
                conflict=False
                for label,tree in self.peers.items():
                    status,n,v,c=peer_test(tree,group,self.sample_map[label])
                    record[label]=status
                    record[label+"_tips"]=n
                    record[label+"_mrca"]=v
                    record[label+"_crossing"]=c
                    if label!="kew4" and status=="crossing":
                        conflict=True
                outcome="root" if len(group)==len(self.units) else "peer_crossing" if conflict else "retained"
                yield dict(**record,decision=outcome),group

    def hierarchy(self,states):
        """A child links only to its smallest strict superset."""
        parents={k:"" for k in self.units}
        inserted=set()
        major=[(r,m) for r,m in states if r["decision"]!="peer_crossing"]
        for r,group in sorted(major,key=lambda pair:(-len(pair[1]),pair[0]["id"])):
            above={parents[x] for x in group}
            node=r["id"]
            ensure(len(above)==1 and node not in inserted and len(group)==r["units"],"duplicate or crossing clade")
            parent=above.pop()
            ensure(bool(parent)==(r["decision"]!="root"),"extension root missing")
            inserted.add(node)
            yield dict(id=node,parent=parent,sample="",units=len(group),occurrences=r["occurrences"],
                       anchor=r["anchor"],endpoint=r["endpoint"])
            for u in group:
                parents[u]=node
        for k in sorted(self.units):
            ensure(parents[k],"unit without parent")
            yield dict(id=k,parent=parents[k],sample=k,units=1,occurrences=len(self.sources[k]),anchor="",endpoint="")
