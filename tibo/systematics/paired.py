"""Cross-release counts. No majority rule or inference of specimen identity here."""
from fractions import Fraction
from math import comb,fsum
from ..validate import read
from ..locus_science import content,parse_tree
from . import DATA,rows,dump,tsv,ensure,check_file
from .panels import path

DIR=DATA/"paired-loci"
PRIMARY=DATA/"loci"
PANELS={"z24raw":"raw","z24cut":"cut","z24retained":"retained","z24":""}
GROUPS=("both","kew_only","z_only","neither")
SAMPLE_TEXT=("kew","nuclear","identifiers")
GENE_TEXT=("locus","k_sha256","z_sha256")
CONTRACTIONS=(("z24raw","z24cut"),("z24retained","z24"))
PRUNINGS=(("z24raw","z24retained"),("z24cut","z24"))
TREATMENTS={
    "z24raw":"原始无根树",
    "z24cut":"原始样本，收缩弱枝",
    "z24retained":"原始无根树限制到末期样本",
    "z24":"作者末期无根树",
}


def summaries(out,roster):
    fields=("tips","same","conflict","unresolved","quartets","common","k_splits","z_splits")
    counts={k:sum(x[k] for x in out) for k in fields}
    n=len(out)
    bounds={k:[min(x[k] for x in out),max(x[k] for x in out)] for k in fields}
    avg={k:fsum(x[k]/x["quartets"] for x in out)/n for k in ("same","conflict","unresolved")}
    per_sample={k:sum(x[k] for x in roster) for k in GROUPS}
    ensure(per_sample["both"]==counts["tips"] and sum(per_sample.values())==n*len(roster),
           "unequal locus and sample totals")
    return dict(pairs=len(roster),literal=sum(x["same_literal"] for x in roster),loci=n,
                observations=per_sample,totals=counts,bounds=bounds,mean_locus=avg,
                mean_among_resolved=fsum(x["same"]/(x["same"]+x["conflict"]) for x in out)/n,
                identical_splits=sum(x["common"]==x["k_splits"]==x["z_splits"] for x in out),
                no_conflicts=sum(x["conflict"]==0 for x in out),
                same_presence=sum(x["kew_only"]==x["z_only"]==0 for x in roster),
                no_joint_locus=sum(x["both"]==0 for x in roster))


def coerce(row,text):
    return {k:v if k in text else float(v) if k=="conditional_same" and v else
            None if k=="conditional_same" else int(v) for k,v in row.items()}


def check_locus(r):
    n=r["tips"]
    ensure(4<=n<=min(r["kew_paired"],r["nuclear_paired"])<=max(r["kew_paired"],r["nuclear_paired"])<=7401,
           "unmatched locus coverage")
    ensure(0<=r["common"]<=r["z_splits"]<=r["k_splits"]==n-3 and
           all(r[k+"_splits"]==r["common"]+r[k+"_unique"] for k in ("k","z")),
           "incoherent split counts")
    same,no,star=r["same"],r["conflict"],r["unresolved"]
    ensure(min(same,no,star)>=0 and same+no>0 and same+no+star==comb(n,4)==r["quartets"]
           and (star==0)==(r["z_splits"]==n-3) and (no==0)==(r["z_unique"]==0)
           and float(format(same/(same+no),".15g"))==r["conditional_same"],"incoherent quartet counts")


def square(locus):
    ensure(len({r["locus"] for r in locus.values()})==1,"misaligned paired-locus keys")
    for x,y in CONTRACTIONS:
        a,b=locus[x],locus[y]
        ensure(all(a[k]==b[k] for k in ("tips","kew_paired","nuclear_paired","quartets","k_sha256")) and
               all(a[k]>=b[k] for k in ("same","conflict","z_splits","common","z_unique")),
               "contraction changed coverage or added a resolved result")
    for x,y in PRUNINGS:
        a,b=locus[x],locus[y]
        ensure(a["kew_paired"]==b["kew_paired"] and
               all(a[k]>=b[k] for k in ("tips","nuclear_paired","same","conflict","unresolved","z_splits")),
               "pruned comparison gained evidence")


def compare(a,b):
    def ratio(r,k):
        return Fraction(r[k],r["quartets"])
    left=a["same"]+a["conflict"]
    right=b["same"]+b["conflict"]
    delta=Fraction(b["same"],right)-Fraction(a["same"],left)
    return dict(locus=a["locus"],tips_lost=a["tips"]-b["tips"],quartets_lost=a["quartets"]-b["quartets"],
        same_lost=a["same"]-b["same"],conflict_lost=a["conflict"]-b["conflict"],
        unresolved_gain=b["unresolved"]-a["unresolved"],change_same=float(ratio(b,"same")-ratio(a,"same")),
        change_conditional=float(delta),conditional_direction=(delta>0)-(delta<0))


def audit():
    """Check both paths around the four-stage design and bind the report to both inputs."""
    all_loci={}
    all_samples={}
    summary={}
    order=[r["locus"] for r in rows(PRIMARY/"manifest.tsv")]
    for panel,sub in PANELS.items():
        dest=DIR/sub
        loci=all_loci[panel]=[coerce(r,GENE_TEXT) for r in rows(dest/"loci.tsv")]
        samples=all_samples[panel]=[coerce(r,SAMPLE_TEXT) for r in rows(dest/"materials.tsv")]
        ensure(len(loci)==353 and [r["locus"] for r in loci]==order,"paired study mismatch")
        ensure(len(samples)==7401 and all(r["pair"]==j and min(r[k] for k in GROUPS)>=0 and
               sum(r[k] for k in GROUPS)==353 for j,r in enumerate(samples,1)) and
               all(len({r[k] for r in samples})==7401 for k in ("kew","nuclear","k","z")),
               "paired roster mismatch")
        for r in loci:
            check_locus(r)
        calc=summaries(loci,samples)
        calc["inputs"]={k:check_file(p/"topologies.tsv.gz") for k,p in (("kew",PRIMARY),("z24",path(panel)))}
        ensure(calc==read(dest/"summary.json"),"inconsistent paired-locus source or totals")
        summary[panel]=calc
    for sample in zip(*all_samples.values(),strict=True):
        a,b,c,d=sample
        ensure(a==b and c==d and all(a[k]==c[k] for k in a if k not in GROUPS) and
               a["both"]>=c["both"] and a["z_only"]>=c["z_only"] and
               a["both"]+a["kew_only"]==c["both"]+c["kew_only"],"paired coverage mismatch")
    for locus in zip(*all_loci.values(),strict=True):
        square(dict(zip(PANELS,locus,strict=True)))
    return all_loci,summary


def publication():
    values,summary=audit()
    changes=[]
    contrasts=[]
    for x,y in (*CONTRACTIONS,*PRUNINGS):
        report=[compare(a,b) for a,b in zip(values[x],values[y],strict=True)]
        counts={k:sum(r["conditional_direction"]==i for r in report)
                for i,k in enumerate(("down","unchanged","up"),-1)}
        means={k:fsum(r[k] for r in report)/len(report) for k in ("change_same","change_conditional")}
        totals={k:sum(r[k] for r in report) for k in ("tips_lost","quartets_lost","same_lost",
                                                   "conflict_lost","unresolved_gain")}
        contrasts.append(dict(before=x,after=y,**counts,**means,**totals))
        changes.extend(dict(before=x,after=y,**r) for r in report)
    yield "paired/changes.tsv",tsv(changes)
    yield "paired/summary.json",dump(dict(stages=summary,contrasts=contrasts))


def query(root,gene=None,sample=None):
    manifest=read(root/"manifest.json")
    def checked(folder,file):
        src=folder/file
        rel=src.relative_to(DATA.parent).as_posix()
        ensure(manifest["inputs"].get(rel)==check_file(src),"unverified paired evidence "+rel)
        return src
    rpath="paired/summary.json"
    ensure(manifest["outputs"].get(rpath)==check_file(root/rpath),"unverified paired report")
    report=read(root/rpath)
    result=dict(kew="https://sftp.kew.org/pub/paftol/releases/4.0/",
        z24="https://doi.org/10.5281/zenodo.10778207",evidence="ev.z24.paired",treatments=TREATMENTS,
        interpretation="按完整登记标识配对。同一位点只比双方同时出现的材料。平均值逐位点等权。"
        "同号只作跨版本连接，同一材料会重复出现。未解四元组保留。条件一致率仅用双方都已解的部分。"
        "分值针对全体共有材料，不能据此给单个样品或分类枝打分。")
    if sample is None and gene is None:
        return {**result,**report}
    if sample is not None:
        records=list(rows(checked(DATA/"extent","roster.tsv.gz")))
        hits={r["unit"] for r in records if sample in (r["record"],r["sample"],r["unit"])}
        ensure(len(hits)==1,"unknown or ambiguous registered terminal")
        result["unit"]=next(iter(hits))
        names={r["sample"] for r in records if r["unit"] in hits}
    answer=result["stages"]={}
    def present(folder,number,bound):
        it=content(checked(folder,"topologies.tsv.gz"),"locus\ttree")
        tree=next(line for k,line in it if k==gene)
        return number in parse_tree(tree,bound,set())
    for panel,sub in PANELS.items():
        dest=DIR/sub
        info=answer[panel]={}
        if gene is not None:
            row=next((r for r in rows(checked(dest,"loci.tsv")) if r["locus"]==gene),None)
            ensure(row,"unknown locus")
            info["all_shared_tips"]=coerce(row,GENE_TEXT)
            info["sources"]={key:next(r for r in rows(checked(p,"manifest.tsv")) if r["locus"]==gene)
                             for key,p in (("kew4",PRIMARY),("nuclear",path(panel)))}
        if sample is not None:
            row=next((r for r in rows(checked(dest,"materials.tsv")) if r["kew"] in names and r["nuclear"] in names),None)
            ensure(row,"no complete Kew and Z24 pair for this unit")
            stats=info["material"]=coerce(row,SAMPLE_TEXT)
            if gene is not None:
                info["presence"]=dict(kew4=present(PRIMARY,stats["k"],20485),
                                       nuclear=present(path(panel),stats["z"],9524))
    return result
