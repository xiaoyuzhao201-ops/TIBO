"""Audit the same original terminal memberships under two registration policies.

No union of projected names, no weighting, no assumption of independent
observations. Keep an anchor-only genetic test separate from full membership.
"""
from collections import defaultdict
from . import DATA, rows, ensure
from .compare import signature
from .corroboration import FOLDER
from .integrated import BUNDLES, VIEWS, view_path
from .registrations import DIR
from .tree import Index

BASE=DIR/"expanded"
REGISTERS=("previous","expanded")
MODELS=("extent",*VIEWS,"joint")
SELECTION={"stable":"两套登记、各八个全材料结果中的共同分支",
           "tested":"跨版共同分支中，锚点部分也通过两项复核的分支"}


def path_for(policy,model):
    if policy=="previous":
        base=DATA/"extent" if model=="extent" else view_path("g10","jointfit" if model=="joint" else model)
    elif policy=="expanded":
        base=BASE/VIEWS.get(model,model)/BUNDLES.get(model,"")
    else:
        raise ValueError(policy)
    return base/"hierarchy.tsv.gz"


def members(policy):
    lookup={}
    anchors=set()
    assigned=set()
    for r in rows(path_for(policy,"extent").with_name("roster.tsv.gz")):
        record=r["record"]
        ensure(record not in assigned,"record repeated")
        assigned.add(record)
        lookup.setdefault(r["unit"],[]).append(record)
        if r["genealogy"]=="gen.kew4":
            anchors.add(record)
    ensure(all("tbu"+signature(records)==key for key,records in lookup.items()),"unstable unit ID")
    return lookup,assigned,anchors


def compare():
    """Use full sorted tuples to check equality across views, not just the short IDs."""
    seen=defaultdict(set)
    content={}
    all_records=None
    views=[]
    for policy in REGISTERS:
        lookup,assigned,anchors=members(policy)
        if all_records is None:
            all_records=assigned,anchors
        ensure((assigned,anchors)==all_records,"incompatible source records")
        for model in MODELS:
            view=policy+"_"+model
            views.append(view)
            tree=Index(rows(path_for(policy,model)))
            ensure(lookup.keys()==tree.leaf.keys(),"view has another record partition")
            for k in tree.pre:
                if not tree.children[k]:
                    continue
                actual=tuple(sorted(r for u in tree.descendants(k) for r in lookup[u]))
                if k not in content:
                    ensure("tbg"+signature(actual)==k,"group ID disagrees with original records")
                    content[k]=actual
                ensure(content[k]==actual,"membership changed at a reused ID")
                if k!=tree.root:
                    seen[k].add(view)
    supported=Index(rows(FOLDER/"results/both.tsv.gz"))
    ensure(supported.leaf.keys()==anchors,"incompatible anchor register")
    evidence={tuple(sorted(supported.descendants(k))):k for k in supported.pre
              if k!=supported.root and supported.children[k]}
    for k in sorted(seen):
        retained=seen[k]
        selected=tuple(r for r in content[k] if r in anchors)
        match=evidence.get(selected,"")
        stable=len(retained)==len(views)
        yield dict(id=k,occurrences=len(content[k]),anchors=len(selected),
                   **{v:int(v in retained) for v in views},views=len(retained),
                   stable=int(stable),matched_anchor=match,tested=int(stable and bool(match)))


def choose(data,model):
    ensure(model in SELECTION,"unknown intersection")
    selected={r["id"] for r in data if int(r[model])}
    source=Index(rows(path_for("expanded","joint")))
    return Index(source.contraction(selected|{source.root}|set(source.leaf.values())))
def inspect_group(t,parts,chosen):
    """Find a strict split-unit obstruction before making any tree comparison."""
    touched={u for u,records in parts.items() if chosen.intersection(records)}
    split=sorted(u for u in touched if not chosen.issuperset(parts[u]))
    if split:
        u=split[0]
        return dict(status="split_unit",count=len(split),unit=u,
                    inside=sorted(chosen.intersection(parts[u])),outside=sorted(set(parts[u])-chosen))
    ancestor=t.mrca(touched)
    result=dict(mrca=ancestor,tips=len(touched),extra=t.n(ancestor)-len(touched))
    if len(touched)==1:
        return dict(status="merged_unit",**result)
    if result["extra"]==0:
        return dict(status="exact",**result)
    for v in t.children[ancestor]:
        tips=set(t.descendants(v))
        if tips-touched and tips&touched:
            return dict(status="crossing",**result,branch=v,inside=min(tips&touched),
                        other=min(tips-touched),remaining=min(touched-tips))
    return dict(status="unresolved",**result)


def history(identifier):
    """Locate the record set even in an older partition that is no longer representable."""
    import re
    ensure(re.fullmatch("tbg[0-9a-f]{20}",identifier),"请输入全材料分支号 tbg…")
    selected=None
    for mode in REGISTERS:
        lookup,universe,anchors=members(mode)
        for model in MODELS:
            t=Index(rows(path_for(mode,model)))
            if identifier in t.records:
                selected={r for u in t.descendants(identifier) for r in lookup[u]}
                ensure("tbg"+signature(selected)==identifier,"wrong clade content")
                break
        if selected:
            break
    ensure(selected,"该分支未出现在核对的十六份全材料分类中")
    report=dict(id=identifier,records=len(selected),anchor_records=len(anchors&selected))
    found=0
    for mode in REGISTERS:
        lookup,records,aa=members(mode)
        ensure(records==universe and aa==anchors,"incompatible record populations")
        result={}
        for model in MODELS:
            t=Index(rows(path_for(mode,model)))
            answer=inspect_group(t,lookup,selected)
            ensure((answer["status"]=="exact")== (identifier in t.records),"unexpected identifier in tree")
            found+=int(answer["status"]=="exact")
            result[model]=answer
        report[mode]=result
    report.update(exact_views=found,stable=found==len(REGISTERS)*len(MODELS))
    subset=selected&anchors
    if len(subset)>1:
        t=Index(rows(FOLDER/"results/both.tsv.gz"))
        report["anchor_only"]=inspect_group(t,{r:[r] for r in anchors},subset)
    return report
