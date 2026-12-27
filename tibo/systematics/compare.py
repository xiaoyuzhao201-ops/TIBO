"""Compare rooted topologies on explicitly matched units. Never vote over studies."""
from collections import defaultdict,Counter
from hashlib import sha256
from . import ensure, rows, GEN, DATA
from .tree import Index, load_nuclear
from .names import is_binomial


def study(name):
    if name=="nuclear":
        return load_nuclear()
    folder=DATA/"kew4" if name=="kew4" else GEN
    tree=Index(rows(folder/f"{name}.tsv.gz"))
    records=list(rows(folder/f"{name}_samples.tsv.gz"))
    metadata={r["sample"]:r for r in records}
    ensure(len(records)==len(metadata) and metadata.keys()==tree.leaf.keys(), f"{name} sample alignment")
    return tree,metadata


def matched(records, mode):
    """Exclude duplicates *within* each study. This function does not read any topology."""
    buckets=defaultdict(list)
    ensure(mode in ("printed","strict","synonyms"),"unknown sample linkage policy")
    for sid,r in records.items():
        if r.get("possible_issues") or r.get("review_flag"):
            continue
        if mode=="printed":
            if not is_binomial(r["scientific_name"]):
                continue
            code=r["scientific_name"]
        else:
            if r["match"]!="accepted" and not (mode=="synonyms" and r["match"]=="synonym"):
                continue
            code=r["accepted_id"]
        ensure(code,"blank matching key")
        buckets[code].append(sid)
    return {v[0]:k for k,v in buckets.items() if len(v)==1}


def overlap(left,right,mode):
    a,b=matched(left,mode),matched(right,mode)
    shared=set(a.values()) & set(b.values())
    return [{k:v for k,v in m.items() if v in shared} for m in (a,b)]


def compare(left,right,a,b):
    """Strict consensus on shared sampled names, preserving evidence chains projected to each edge."""
    ensure(len(a)==len(b)==len(set(a.values())) and set(a.values())==set(b.values()),"unequal universes")
    ensure(len(a)>=3,"fewer than three shared taxa")
    ls,rs=left.projected_splits(a),right.projected_splits(b)
    common=ls.keys()&rs.keys()
    # Paths collapsing to one cluster are not independent corroborations or equivalent supports.
    summary=dict(shared_tips=len(a),left_clusters=len(ls),right_clusters=len(rs),common=len(common),
                 left_only=len(ls)-len(common),right_only=len(rs)-len(common),
                 symmetric_difference=len(ls)+len(rs)-2*len(common),
                 left_chains=sum(len(v)>1 for v in ls.values()),right_chains=sum(len(v)>1 for v in rs.values()))
    return summary,ls,rs


def witness(query, other_splits):
    """An incompatible rooted cluster supplies a concrete three-name witness."""
    for alt, chain in other_splits.items():
        if query & alt and query-alt and alt-query:
            return dict(also=min(query&alt),inside=min(query-alt),outside=min(alt-query),other=chain)
    return None


def opposing(query, other_splits):
    """Enumerate *all* crossings, not just the first illustrative witness."""
    for alt, chain in other_splits.items():
        if not query.isdisjoint(alt) and not query<=alt and not alt<=query:
            yield chain


class Crossings:
    """Inverted index. An overlapping split contains at least one of the query tips."""
    def __init__(self,splits):
        self.splits=splits
        self.pairs=list(splits.items())
        self.members=defaultdict(list)
        for i,(group,_) in enumerate(self.pairs):
            for name in group:
                self.members[name].append(i)

    def matches(self,query):
        if query in self.splits:
            return
        seen=set()
        for s in query:
            for i in self.members[s]:
                if i not in seen:
                    seen.add(i)
                    alt,path=self.pairs[i]
                    if not alt<=query and not query<=alt:
                        yield i

    def conflicts(self,query):
        return {self.pairs[i][0]:self.pairs[i][1] for i in sorted(self.matches(query))}


def signature(taxa):
    return sha256("\0".join(sorted(taxa)).encode()).hexdigest()[:20]


def consensus(left_splits, right_splits, tips, labels):
    """Construct the common laminar family. No unsupported resolution or borrowed branch lengths."""
    shared=frozenset(tips)
    ensure(len(shared)>=3 and shared<=labels.keys(),"missing shared names")
    common=left_splits.keys() & right_splits.keys()
    clusters=[shared]+sorted(common,key=lambda g:(-len(g),sorted(g)))
    parent_for={v:None for v in shared}
    seen=set()
    for group in clusters:
        cid="joint-"+signature(group)
        ensure(cid not in seen,"cluster ID collision")
        seen.add(cid)
        p={parent_for[k] for k in group}
        ensure(len(p)==1,"consensus must be laminar")
        for k in group:
            parent_for[k]=cid
        yield dict(id=cid,parent=p.pop() or "",sample="",n=len(group),
                   left=",".join(left_splits.get(group,[])),right=",".join(right_splits.get(group,[])))
    for s in sorted(shared):
        yield dict(id="joint-tip-"+signature([s]),parent=parent_for[s],sample=s,n=1,left="",right="")


def group_audit(tree, samples, ref, field):
    """Test each published label on the complete tree, never on the family-collapsed source."""
    groups=defaultdict(set)
    unknown=set()
    for key,r in samples.items():
        if field=="ref_clade":
            fam=r["ref_family"]
            if not fam:
                unknown.add(key)
            for c in ref.clade_path.get(r["ref_order"] or fam,("Angiosperms",)):
                groups[c].add(key)
        elif r.get(field):
            groups[r[field]].add(key)
        else:
            unknown.add(key)
    for label in ({"ref_order":ref.orders,"ref_family":ref.families,"ref_clade":ref.clades}.get(field,())):
        groups.setdefault(label,set())
    for label in sorted(groups):
        group=groups[label]
        row=tree.test_group(group)
        node=row["mrca"]
        # A conflict needs a crossing cluster. A compatible polytomy is not negative evidence.
        crossing=[]
        definite=[]
        unclear=unknown-group
        unknown_extra=0
        if row["extra"]:
            unknown_extra=sum(s in unclear for s in tree.descendants(node))
            for child in tree.children[node]:
                local=tree.descendants(child)
                if any(s in group for s in local) and any(s not in group for s in local):
                    crossing.append(child)
                    if any(s not in group and s not in unclear for s in local):
                        definite.append(child)
            if not definite:
                row["status"]="incomplete" if unknown_extra else "unresolved"
        yield dict(field=field,label=label,**row,unknown_extra=unknown_extra,crossing=",".join(crossing),
                   definite_crossing=",".join(definite),
                   flagged=sum(bool(samples[s].get("possible_issues") or samples[s].get("review_flag"))
                               for s in group))


def alismatales(tree, samples, restrict=None):
    """Evaluate all three backbone resolutions on the same family partition if represented."""
    assign = {s:("T" if r["ref_family"]=="Tofieldiaceae" else
                 "A" if r["ref_family"]=="Araceae" else "C") for s,r in samples.items()
              if r["ref_order"]=="Alismatales" and (restrict is None or s in restrict)}
    if set(assign.values())!=set("ATC"):
        return dict(resolution="insufficient",n=len(assign),counts=dict(Counter(assign.values())))
    allowed=set(restrict) if restrict is not None else tree.leaf.keys()
    found=[]
    summary={}
    for tri in ("ATC","A","T","C","AC","AT","TC"):
        subset={k for k,v in assign.items() if v in tri}
        node=tree.mrca(subset)
        outside=(set(tree.descendants(node)) & allowed) - subset
        exact=not outside
        # Mixing inside a daughter clade implies a crossing. Pure daughters side by
        # side in a polytomy merely permit alternative resolutions. An unplaced
        # name outside the order is not a definite contradiction.
        definite={s for s in outside if s in assign or samples[s].get("ref_order")}
        crossing=any(not subset.isdisjoint(tips) and not definite.isdisjoint(tips)
                     for tips in map(tree.descendants,tree.children[node])) if definite else False
        # No transfer of full-tree support to an induced split.
        summary[tri]=dict(n=len(subset),mrca=node,exact=exact,
                          crossing=crossing,unknown_extra=len(outside-definite),
                          source_support=tree.confidence(node) if exact and restrict is None else {})
        if exact and len(tri)==2:
            found.append({"AC":"H0","AT":"H1","TC":"H2"}[tri])
    resolution=found[0] if len(found)==1 else "unresolved"
    if any(summary[k]["crossing"] for k in ("ATC","A","T","C")):
        resolution="partition_conflict"
    elif not all(summary[k]["exact"] for k in ("ATC","A","T","C")):
        resolution="unresolved"
    return dict(resolution=resolution,n=len(assign),groups=summary)
