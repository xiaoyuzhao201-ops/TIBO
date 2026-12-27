"""Separate a changing set of callable genes from changes within each gene."""
from math import fsum,prod
from . import DATA,rows,ensure,check_file
from .panels import path,majority
from ..locus_science import content
from ..validate import read

STAGES=("z24raw","z24cut","z24retained","z24")
PROTOCOL=("raw","cut","retained","final")


def reduce_to(cells,coverage):
    """Compare AB shares at exactly those loci still informative after pruning."""
    group=[tuple(map(int,x.split(","))) for x,y in zip(cells.split(";"),coverage,strict=True) if y!="."]
    if not group:
        return ("","","")
    ensure(all(min(r[:4])>0 for r in group),"loss of coverage reversed")
    mean=fsum(r[4]/prod(r[:4]) for r in group)/len(group)
    return format(mean,".15g"),str(majority(group)),str(majority(group,omit=True))


def comparison(four,counts,coverage):
    a,b,c,d=four
    n,m=int(a["decisive"]),int(d["decisive"])
    ensure(n==int(b["decisive"])>=int(c["decisive"])==m==len(coverage)-coverage.count(".") and
           len({r["node"] for r in four})==1,"unexpected treatment coverage")
    def result(r):
        return tuple(r[k] for k in ("q_ab","strict_mean","strict_after_any_one"))
    base=[result(r) for r in four]
    fixed=[reduce_to(cells,coverage) for cells in counts] + base[2:] if m!=n else base
    out=dict(node=a["node"],covered=n,joint=m,missing_after_pruning=n-m)
    for tag,r in zip(PROTOCOL,base,strict=True):
        for k,v in zip(("ab","majority","robust"),r,strict=True):
            out[k+"_"+tag]=v
    for tag,r in zip(PROTOCOL,fixed,strict=True):
        for k,v in zip(("ab","majority","robust"),r,strict=True):
            out["joint_"+k+"_"+tag]=v
    if m:
        u,v,w,x=(float(f[0]) for f in fixed)
        ensure(u>=v-1e-13 and w>=x-1e-13,"loss of resolution gained AB")
        for before,after in ((0,1),(2,3)):
            ensure(all(fixed[before][k]>=fixed[after][k] for k in (1,2)),"contraction gained majority")
        delta=dict(coverage_raw=u-float(base[0][0]),coverage_cut=v-float(base[1][0]),
                   collapse_all=v-u,collapse_kept=x-w,prune_raw=w-u,prune_cut=x-v,
                   interaction=(x-w)-(v-u))
        out.update({key:format(value,".15g") for key,value in delta.items()})
    else:
        out.update(dict.fromkeys(("coverage_raw","coverage_cut","collapse_all","collapse_kept",
                                  "prune_raw","prune_cut","interaction"),""))
    return out


def contrasts(tables):
    coverage=(r["states"] for r in rows(path("z24")/"evidence.tsv.gz"))
    sources=[content(path(k)/"quartets.tsv.gz","node\tordered_counts") for k in STAGES[:2]]
    items=zip(*(tables[k] for k in STAGES),strict=True)
    for group,states,raw,cut in zip(items,coverage,*sources,strict=True):
        ensure(raw[0]==cut[0]==group[0]["node"],"unmatched observations")
        yield comparison(group,(raw[1],cut[1]),states)


def report(data):
    def count(field,which):
        vals=[r[field+"_"+which] for r in data]
        return dict(yes=vals.count("1"),no=vals.count("0"),unmeasured=vals.count(""))
    def shift(first,last,name):
        pairs=[(r[name+"_"+first],r[name+"_"+last]) for r in data]
        return dict(gained=pairs.count(("0","1")),lost=pairs.count(("1","0")),
                    unknown=sum("" in p for p in pairs))
    return dict(edges=len(data),fewer_callable=sum(r["covered"]!=r["joint"] for r in data),
        total_dropped=sum(r["missing_after_pruning"] for r in data),
        minimum_joint=min(r["joint"] for r in data),
        stages={k:{field:count(field,k) for field in ("majority","robust","joint_majority","joint_robust")}
                for k in PROTOCOL},
        transitions={a+"_"+b:{f:shift(a,b,f) for f in ("majority","robust","joint_majority","joint_robust")}
                     for a,b in (("raw","cut"),("raw","retained"),("retained","final"),
                                 ("cut","final"),("raw","final"))},
        always_majority=sum(all(r["joint_majority_"+k]=="1" for k in PROTOCOL) for r in data),
        always_robust=sum(all(r["joint_robust_"+k]=="1" for k in PROTOCOL) for r in data))


def audit_summary():
    """Bind the archived ASTRAL check to the two exact source products used here."""
    folder=DATA/"z24-audit"
    summary=read(folder/"summary.json")
    ensure(summary["gene_trees"]==check_file(path("z24")/"topologies.tsv.gz") and
           summary["matrix"]==check_file(path("z24")/"evidence.tsv.gz"),"source annotation drift")
    records=list(rows(folder/"audit.tsv"))
    ensure(len(records)==summary["edges"]==9511 and records[0]["scope"]=="stem" and
           all(a["node"]==b["node"] and a["covered"]==b["decisive"]
               for a,b in zip(records[1:],rows(path("z24")/"evidence.tsv.gz"),strict=True)),
           "ASTRAL verification roster")
    for k,v in summary["maximum"].items():
        vals=[float(r[k]) for r in records]
        ensure(max(vals)==v and sum(z>1e-9 for z in vals)==summary["above_1e_9"][k],"wrong author error")
    return summary
