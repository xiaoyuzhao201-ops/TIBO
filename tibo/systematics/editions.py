"""Publication products separating original observations, name-blind splits and audits."""
from collections import defaultdict,Counter
from . import COMBINED,DATA,rows,tsv,dump,ensure
from .guides import tree_guide,concordance


def review(c,study="genetic"):
    """Witnesses for every internal clade present in G3 and held out from G2."""
    g=getattr(c,study)
    if study=="inferred":
        yield from g.name_audit(c)
        return
    delta=g.keep-set(c.tibo.pre)
    ensure(study=="locus" or set(c.tibo.pre)<=g.keep,"joint contraction expanded the run-only tree")
    seen=set()
    classified={r["node"]:r for r in g.decisions}
    for r in c.conflicts:
        if r["side"]!="kew4" or r["pair"].endswith("-runs"):
            continue
        for k in r["nodes"].split(","):
            if k not in delta:
                continue
            seen.add(k)
            yield dict(node=k,id=g.identifiers[k],source_tips=g.tree.n(k),
                source_q1=g.tree.records[k]["q1"],identifier_status=classified[k]["decision"],peer=r["pair"][5:],
                opposing=r["other"],shared=r["both"],kew_only=r["this_only"],peer_only=r["other_only"])
    ensure((delta & c.ena.keep if study=="locus" else delta)<=seen,"missing conflict witness")


def dates(c,times,study="genetic"):
    """Report a source age alongside a Kew grouping without assigning it to that grouping."""
    g=getattr(c,study)
    dated={r["source_node"]:r for r in rows(DATA/"dates"/"tree.tsv.gz") if r["source_node"]}
    fossils=defaultdict(list)
    for r in rows(DATA/"fossils"/"calibrations.tsv"):
        fossils[r["anchor"]].append("age."+r["id"])
    for k in g.tree.pre:
        if not g.tree.children[k]:
            continue
        src=g.exact["nuclear"].get(k)
        if study=="inferred":
            d=dated.get(src) if g.dated_pairs.get(k)==src else None
        else:
            d=dated.get(src) if study not in ("ena","locus") or c.core.exact["nuclear"].get(k)==src else None
        if d:
            ensure(times[src]["status"]=="exact" and all(float(d[a])==float(times[src][a])
                for a in ("age154","age247")),"inconsistent time-tree linkage")
        yield dict(node=k,id=g.identifiers[k],tips=g.tree.n(k),
            nuclear_scope=g.status["nuclear"][k],nuclear_peer=src or "",
            chen_scope=g.status["chen"][k],chen_peer=g.exact["chen"].get(k,""),
            onekp_scope=g.status.get("onekp",{}).get(k,""),onekp_peer=g.exact.get("onekp",{}).get(k,""),
            time_peer=d["id"] if d else "",published154=d["age154"] if d else "",
            published247=d["age247"] if d else "",temporal=",".join(fossils[d["id"]]) if d else "")


def publish(c,times,study="genetic"):
    g=getattr(c,study)
    records,tree=c.edition(study)
    annotated={r["sample"]:r["lookup"]+" | "+r["sample"] for r in records if r["sample"]}
    yield "tibo.nwk",tree.newick()
    yield "tibo-names.nwk",tree.newick(tip_labels=annotated)
    yield "tibo.tsv",tsv(records)
    yield "branches.tsv",tsv(g.decisions)
    check=(study,"kew4","candidate") if study=="inferred" else (study,"kew4")
    yield "groups.tsv",tsv(x for x in c.audit if x["study"] in check)
    yield "reference/对照表.md",concordance(c,study).replace("(apgv.tsv)","(../../reference/apgv.tsv)").replace(
        "(zh.tsv)","(../../reference/zh.tsv)").replace("(coverage.tsv)","(../../reference/coverage.tsv)")
    general,focus=tree_guide(c,study)
    yield "分支目录.md",general
    yield "泽泻目.md",focus
    if study in COMBINED:
        yield from g.files.items()
        yield "reference/changes.tsv",tsv(label_changes(c,study))
        return
    disputed=list(review(c,study))
    peers=list(dates(c,times,study))
    yield "branch-review.tsv",tsv(disputed)
    yield "sample-scope.tsv",tsv(peers)
    summary=dict(release=g.release,**g.summary,review_nodes=len({r["node"] for r in disputed}),
            review_witnesses=len(disputed),review_by_study=dict(Counter(r["peer"] for r in disputed)),
            review_by_resolution=dict(Counter({r["node"]:r["identifier_status"] for r in disputed}.values())),
            related_dates=sum(bool(r["time_peer"]) for r in peers),
            dated_with_records=sum(bool(r["temporal"]) for r in peers))
    if study in ("core","ena"):
        from .robustness import products
        yield from products(c,study)
        from .placement import products as placements
        yield from placements(c,study)
        yield "material-links.tsv",tsv(g.pairs)
        yield "reused-material.tsv",tsv(g.reused)
        yield "projections.tsv",tsv(g.projections)
        yield "crossings.tsv",tsv(g.crossings)
        yield "extra-crossings.tsv",tsv(r for r in g.crossings if r["node"] in c.genetic.keep)
        summary.update(added_vs_runs=sorted(g.keep-c.genetic.keep),held_vs_runs=sorted(c.genetic.keep-g.keep))
    if study=="inferred":
        from .inferred import products as inferred_products
        yield from inferred_products(c)
    if study=="locus":
        from .locus_backbone import products as locus_products
        yield from locus_products(c)
    if study=="ena":
        from .registry import products as registry
        yield from registry(c)
    yield "summary.json",dump(summary)
def label_changes(c,study="synthesis"):
    """No label participates in screening, including the post hoc derived comparison."""
    parent={(r["field"],r["label"]):r for r in c.audit if r["study"]=="ena"}
    for r in c.audit:
        if r["study"]!=study:
            continue
        base=parent[r["field"],r["label"]]
        if r["mrca"]!=base["mrca"] or r["status"]!=base["status"] or r["blocks"]!=base["blocks"]:
            yield dict(field=r["field"],label=r["label"],n=r["n"],
                before=base["status"],after=r["status"],ancestor_g5=base["mrca"],ancestor_derived=r["mrca"],
                blocks_g5=base["blocks"],blocks_derived=r["blocks"])
