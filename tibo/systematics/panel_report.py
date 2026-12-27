"""Preserve reference-specific direction, denominators, threshold and source versions."""
from collections import Counter
from ..panel_science import FOCUS,archived
from . import GEN,rows,tsv,ensure,dump
from .tree import Index
from .loci import sides
from .panels import PANELS,PAIR,CODES,path
from .placement import Cells,Placement,screened


def records(panel):
    _,ref,n,other,count=PANELS[panel]
    t=Index(rows(GEN/(ref+".tsv.gz")))
    authors=Index(archived()) if ref=="chen" else t
    field={"chen":"LPP","onekp":"lpp_percent","nuclear":"pp1"}[ref]
    limit=95 if ref=="onekp" else .95
    edges=[k for k in t.pre if k!=t.root and t.children[k]]
    ensure(len(edges)==n-2,"wrong reference tree size")
    for k,r in zip(edges,rows(path(panel)/"evidence.tsv.gz"),strict=True):
        ensure(k==r["node"] and int(r["genes"])==count,"unmatched panel edge")
        a,b,c,p=sides(t,k)
        before=t.records[k][field]
        after=authors.records[k][field]
        yield dict(panel=panel,reference=ref,node=k,a=a,b=b,c=c,outside=p,
            total_a=t.n(a),total_b=t.n(b),total_c=t.n(c),total_d=n+other-t.n(p),
            support_type=field,prior=before,archive=after,source_changed=int(before!=after),
            prior_gate=int(bool(before) and float(before)>=limit),
            archive_gate=int(bool(after) and float(after)>=limit),
            **{key:x for key,x in r.items() if key not in ("node","states")})


def paired(a,b):
    for x,y in zip(a,b,strict=True):
        ensure(all(x[k]==y[k] for k in ("reference","node","a","b","c","outside","genes","decisive")),
               "unaligned panel rows")
        yield dict(reference=x["reference"],node=x["node"],decisive=x["decisive"],full=x["panel"],
            reduced=y["panel"],raw_ab=x["q_ab"],reduced_ab=y["q_ab"],reduced_u=y["q_u"],
            reduced_ceiling=y["upper_ab"],any_resolved=y["any_resolved"],
            conditional_ab=y["conditional_ab"],gcf_before=x["gcf"],gcf_after=y["gcf"],
            printed_gate=x["archive_gate"],majority_before=x["strict_mean"],majority_after=y["strict_mean"],
            stable_before=x["strict_after_any_one"],stable_after=y["strict_after_any_one"],
            ceiling_majority=y["possible_mean_bound"],lost=int(y["quartets_u"])-int(x["quartets_u"]))


def statistics(data):
    def total(field):
        return sum(int(r[field]) for r in data if r[field]!="")
    def states(field):
        return dict(Counter(r[field] or "unknown" for r in data))
    return dict(edges=len(data),cells=total("genes"),minimum_decisive=min(int(r["decisive"]) for r in data),
        covered=total("decisive"),wholly_unresolved=total("only_unresolved"),partly_unresolved=total("partly_unresolved"),
        quartets={k:total("quartets_"+k) for k in CODES},
        no_complete_ab=sum(r["ab"]=="0" for r in data),
        strict_mean=states("strict_mean"),strict_after_any_one=states("strict_after_any_one"),
        upper_bound_majority=states("possible_mean_bound"),
        archive_pass=sum(r["archive_gate"] for r in data),
        conditional_only=sum(r["strict_mean"]=="0" and float(r["conditional_ab"] or 0)>.5 for r in data),
        printed_pass_without_majority=sum(r["archive_gate"] and r["strict_mean"]!="1" for r in data))


def revisit(backbone):
    """Compare marginal placements, keeping today's target backbone fixed."""
    cells=Cells(backbone.tree)
    for ref in ("chen","onekp"):
        source=Index(rows(GEN/(ref+".tsv.gz")))
        actual=Index(archived()) if ref=="chen" else source
        unpaired=sorted(source.leaf.keys()-set(backbone.links[ref].values()))
        def tree(panel):
            keep={r["node"] for r in rows(path(panel)/"evidence.tsv.gz") if r["strict_after_any_one"]=="1"}
            keep.update([source.root,*source.leaf.values()])
            return Index(source.contraction(keep))
        choices={"published":source,"prior":screened(ref,source),"archived":screened(ref,actual),
                 "full_loci":tree("chen" if ref=="chen" else "onekpraw"),
                 "contracted_loci":tree("chen50" if ref=="chen" else "onekp")}
        masks={k:{} for k in choices}
        for k,topology in choices.items():
            solver=Placement(cells,topology,backbone.links[ref])
            for sample in unpaired:
                _,masks[k][sample]=solver.locate(sample)
        for sample in unpaired:
            all_cells={k:m[sample] for k,m in masks.items()}
            base=all_cells["published"]
            ensure(all(x&base==base for x in all_cells.values()),"an edge contraction narrowed placements")
            ensure(all_cells["contracted_loci"]&all_cells["full_loci"]==all_cells["full_loci"],
                   "loss of quartet resolution narrowed placements")
            yield dict(study=ref,sample=sample,**{k:v.bit_count() for k,v in all_cells.items()},
                archive_changed=int(all_cells["prior"]!=all_cells["archived"]),
                locus_changed=int(all_cells["archived"]!=all_cells["full_loci"]),
                threshold_changed=int(all_cells["full_loci"]!=all_cells["contracted_loci"]))


def publication(c):
    summary={}
    tables={}
    for panel in PANELS:
        table=tables[panel]=list(records(panel))
        summary[panel]=statistics(table)
        yield f"panels/{panel}.tsv",tsv(table)
    comparison=[item for reduced,raw in PAIR.items() for item in paired(tables[raw],tables[reduced])]
    positions=list(revisit(c.locus))
    for ref in ("chen","onekp"):
        data=[r for r in positions if r["study"]==ref]
        summary[ref]["g9_marginal"]=dict(unpaired=len(data),
            **{k:sum(r[k] for r in data) for k in ("archive_changed","locus_changed","threshold_changed")})
    yield "panels/focus.tsv",tsv(r for data in tables.values() for r in data if r["node"] in FOCUS[r["reference"]])
    yield "panels/pairs.tsv",tsv(comparison)
    yield "panels/positions.tsv",tsv(positions)
    yield "panels/summary.json",dump(summary)
    from .treatments import contrasts,report,audit_summary
    sections=list(contrasts(tables))
    yield "panels/treatments.tsv",tsv(sections)
    yield "panels/treatments.json",dump(dict(astral=audit_summary(),contrasts=report(sections)))
