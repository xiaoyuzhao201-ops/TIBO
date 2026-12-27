"""Query a complete or contracted panel. Every side is defined on its own reference."""
from ..locus_science import content
from ..panel_science import NOTES
from ..validate import read
from . import check_file,ensure,rows
from .panels import PANELS,PAIR,INDUCED,STATE_NAMES,CODES,DETAIL,path,mark

SOURCE={"nuclear":"https://doi.org/10.5281/zenodo.10778207",
        "chen":"https://doi.org/10.6084/m9.figshare.16967767.v9",
        "onekp":"https://doi.org/10.25739/8m7t-4e85"}


def detail(q,root,term,panel,gene=None,grouped=False,all_genes=False):
    ensure(panel in PANELS,"unknown panel")
    folder,ref,_,ext,_=PANELS[panel]
    node=q.resolve(term,ref)
    manifest=read(root/"manifest.json")
    def checked(file,report=False):
        rel=f"panels/{file}" if report else f"data/{folder}/{file}"
        p=root/rel if report else path(panel)/file
        key="outputs" if report else "inputs"
        ensure(rel in manifest[key] and check_file(p)==manifest[key][rel],"missing or modified panel file "+rel)
        return p
    r=next((r for r in rows(checked(panel+".tsv",True)) if r["node"]==node),None)
    ensure(r,"expected a non-root internal branch of "+ref)
    def val(k):
        return float(r[k]) if r[k] else None
    def flag(k):
        return bool(int(r[k])) if r[k] else None
    def integer(k):
        return int(r[k])
    n=integer("decisive")
    answer=dict(reference="gen."+ref,node=node,ensemble="loci."+panel,source=SOURCE[ref],
        contraction_of="loci."+PAIR[panel] if panel in PAIR else None,
        induced_from="loci."+INDUCED[panel] if panel in INDUCED else None,
        groups={x.upper():dict(node=r[x],tips=integer("total_"+x)) for x in ("a","b","c")}|
               {"D":dict(outside=r["outside"],tips=integer("total_d"),includes_external=ext)},
        split=dict(ab="AB|CD",ac="AC|BD",bc="BC|AD",u="unresolved"),genes=integer("genes"),
        decisive=n,missing=integer("genes")-n,wholly_unresolved=integer("only_unresolved"),
        partly_unresolved=integer("partly_unresolved"),any_resolved=integer("any_resolved"),
        complete_splits={k:integer(k) for k in ("ab","ac","bc","other")},
        gcf_percent=100*integer("ab")/n if n else None,
        mean_by_gene={k:val("q_"+k) for k in CODES},quartets={k:integer("quartets_"+k) for k in CODES},
        conditional_on_resolution={k:val("conditional_"+k) for k in CODES[:3]},
        pooled_ab=val("pooled_q_ab"),ab_outer_bounds=[val("q_ab"),val("upper_ab")],
        range_omitting_one_ab=[val("min_without_one"),val("max_without_one")],
        majority=flag("strict_mean"),majority_after_any_one=flag("strict_after_any_one"),
        support=dict(measure=r["support_type"],previous=val("prior"),archived=val("archive")),
        interpretation=NOTES[panel][0]+"四侧齐全才进入分母。全未解属 other。上界可能无法同时实现。"
                       "条件比例先剔除未解实例和全未解树。两种取法共用原始观测。")
    if ref=="nuclear":
        effective=sum(val("f_"+k) or 0 for k in CODES[:3])
        answer["effective_resolved"]=effective
        answer["resolved_mass_ratios"]={k:val("f_"+k)/effective if effective else None for k in CODES[:3]}
        answer["interpretation"]+=" 已解质量比用三项 f 之和作分母。仅 z24 是论文处理后的复算输入。"
        if panel=="z24":
            where="data/z24-audit/audit.tsv"
            p=path(panel).parent/"z24-audit/audit.tsv"
            ensure(manifest["inputs"].get(where)==check_file(p),"unverified ASTRAL audit")
            answer["treatment_comparison"]=next(x for x in rows(checked("treatments.tsv",True)) if x["node"]==node)
            answer["published_edge_check"]=next(x for x in rows(p) if x["node"]==node)
    if not (gene or grouped or all_genes):
        return answer
    genes=list(rows(checked("manifest.tsv")))
    report=next(r for r in rows(checked("evidence.tsv.gz")) if r["node"]==node)
    pairs=list(zip(genes,report["states"],strict=True))
    if grouped:
        answer["states"]={x:[g["locus"] for g,state in pairs if state==k] for k,x in STATE_NAMES.items()}
    if gene or all_genes:
        ensure(all_genes or any(g["locus"]==gene for g in genes),"unknown gene key in this panel")
        packed=content(checked("quartets.tsv.gz"),"node\tordered_counts")
        cells=next(line for k,line in packed if k==node).split(";")
        result=[]
        for (g,state),cell in zip(pairs,cells,strict=True):
            if not all_genes and gene!=g["locus"]:
                continue
            values=tuple(map(int,cell.split(",")))
            ensure(mark(values)==state,"corrupt local counts")
            size=sum(values[4:])
            result.append(dict(locus=g["locus"],file=g["file"],sha256=g["sha256"],
                tips=int(g["tips"]),state=STATE_NAMES[state],counts=dict(zip(DETAIL,values,strict=True)),
                fractions={k:v/size for k,v in zip(CODES,values[4:],strict=True)} if size else None))
        answer["records"]=result
    return answer
def context(q,root,source,node):
    """Keep distinct treatments together without duplicating the primary result."""
    primary={"nuclear":"z24","chen":"chen","onekp":"onekp"}[source]
    available=read(root/"manifest.json")["outputs"]
    names=[k for k,(_,name,*_) in PANELS.items() if source==name and f"panels/{k}.tsv" in available]
    if primary not in names:
        return None
    return dict(primary=primary,treatments={k:detail(q,root,node,k) for k in names},
        dependency="每套处理沿用同一批位点，禁止累加成独立票。")
