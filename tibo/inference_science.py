"""A versioned link between a gene-tree ensemble, an optimized candidate and a screened hierarchy."""
from pathlib import PurePosixPath
from . import ROOT
from .catalog import pair
from .locus_science import metric_value
from .systematics import check_file,rows
from .systematics.inferred import DIR,SCORES,VERSION
from .validate import require,read

FIT_FILES=dict(weights="joint8/values.tsv.gz",fitted="fitted.tsv",deletions="omissions/searches.tsv",
               branches="omissions/branches.tsv.gz",deviations="omissions/deviations.tsv.gz")


def check_fits(doc,idx):
    used=set()
    for r in doc["inferences"]:
        panel=idx[r["ensemble"]]
        fitted=idx[panel["reference"]]
        screened=idx[r["screened"]]
        n=fitted["sampleCount"]
        size=n+panel["externalCount"]
        require(panel["format"]=="local-quartets-1" and n<r["pivot"]<=size and
                fitted["scope"]==screened["scope"]=="derived" and fitted["id"]!=screened["id"] and
                screened["sampleCount"]==n and screened["nodeCount"]<=fitted["nodeCount"] and
                {fitted["id"],*r["comparisons"]}<=set(screened.get("uses",())) and
                not set(r["comparisons"])&{fitted["id"],screened["id"]},
                "fit requires a binary panel, an external pivot and a derived subset referencing all comparisons")
        require(r["clusters"]>=2*size-3 and r["partitions"]>=r["clusters"]-size+1 and
                r["score"]<=r["total"] and (r["solutions"]==1 or r["format"]=="quartet-search-2"),
                "invalid dimensions or score, or nonunique full optimum under quartet-search-1")
        paths=set()
        for entry in r["files"].values():
            path=entry["file"]
            p=PurePosixPath(path)
            require(path not in paths and not p.is_absolute() and p.as_posix()==path and
                    ".." not in p.parts and ":" not in path and "\\" not in path,"unsafe or repeated proof file")
            paths.add(path)
        require(r["screened"] not in used,"two fits claim the same screened genealogy")
        used.add(r["screened"])


def resource(file):
    return dict(file=file.relative_to(ROOT).as_posix(),digest=check_file(file))


def add_inference(doc,citation,evidence):
    from .registered_science import linked_hierarchy
    citation(doc,"mirarab14","ASTRAL: genome-scale coalescent-based species tree estimation",
        "S. Mirarab, R. Reaz, Md. S. Bayzid, T. Zimmermann, M. S. Swenson and T. Warnow",2014,
        "10.1093/bioinformatics/btu462","Bioinformatics 30, i541–i548",
        "Method citation only. No software or data redistributed.",
        ("在限定分割集上以三分割得分作动态规划。","Tripartition scoring under allowed bipartitions."),
        ("方法来源。","Method reference."))
    citation(doc,"aster25","ASTER: A Package for Large-scale Phylogenomic Reconstructions",
        "Chao Zhang et al.",2025,"10.1093/molbev/msaf172",
        "ASTER v1.23 · ASTRAL-IV v1.23.4.6 · https://github.com/chaoszhang/ASTER/tree/v1.23",
        "CC BY 4.0 paper. AGPL-3.0 software used locally and not bundled.",
        ("只对三个起点中的一个以自算 NJ 树引导。","One of three starts guided by our own NJ estimate."),
        ("算法与引导程序。","Algorithm and guide program."))
    citation(doc,"tibo.search","Quartet inference over a union of searched splits",
        "TIBO project, computational analysis",2026,"urn:tibo:quartet-search-1","quartet-search-1",
        "Derived from Kew Tree of Life Explorer 4.0 gene topologies, CC BY 4.0.",
        ("三条起始路线、正增益 NNI、限定候选集合上的精确优化及删基因再估计。",
         "Three starts, strictly improving NNI, exact restricted optimization and locus-deletion re-estimation."),
        ("20,485 个编号末端中比较 353 棵核基因树。","353 gene trees over 20,485 coded terminals."),
        "tibo",("kew4.gene","aster25","mirarab14"))
    citation(doc,"tibo.inferred","TIBO unranked, re-estimated nuclear hierarchy",
        "TIBO project, computational analysis",2026,"urn:tibo:"+VERSION,VERSION,
        "Source terms retained. Local research analysis.",
        ("重估分组经起点、局部和全局单基因删除及登记材料交叉核查。",
         "Re-estimated groups screened by starts, local and global single deletions and material crossings."),
        ("20,475 份被子植物取样记录。","20,475 sampled angiosperm occurrences."),"tibo",
        ("tibo.search","tibo.ena","zenodo","chen","kp19"))
    evidence(doc,"ev.search","tibo.search","data/inference · search-* · joint1–8 · tools/replay_inference.py",
        ("不以发表物种树作起点。三条路线均用同一批树。编号取自原取样表。",
         "No published species tree as a start. All searches reuse the same trees and original sample keys."),
        extraction="programmatic")
    evidence(doc,"ev.omit","tibo.search","data/inference/omissions · tools/omit_inference.py",
        ("在原候选集合内逐次移去每个基因，保留所有并列最优解。没有重选候选集合。",
         "Every locus omitted once in the fixed search space. All ties retained. The split set is not reselected."),
        extraction="programmatic")
    evidence(doc,"ev.fitted","tibo.search","data/inference/scores · tools/score_inferred.py",
        ("按每棵候选树自己的邻接逐枝重算。与发表树配对只比较后代集合。",
         "Recompute scores on each candidate neighbourhood. Compare descendant sets to the published tree."),
        extraction="programmatic")
    evidence(doc,"ev.g10","tibo.inferred","data/inference/hierarchy.tsv.gz · tibo/systematics/inferred.py",
        ("保留 11,715 个非根内部分组。更换依据或加入材料均可能改变结果。",
         "11,715 non-root internal groups retained. Conditional on evidence and sampling."),extraction="programmatic")
    original=next(g for g in doc["genealogies"] if g["id"]=="gen.kew4")
    raw="gen.candidate"
    doc["genealogies"].append({**original,"id":raw,"scope":"derived","uses":["gen.kew4"],
        "title":pair("G10 未收缩候选树","G10 fitted candidate before screening"),
        "evidence":["ev.search","ev.genetrees","ev.fitted"],
        "treeFile":(SCORES/"candidate.tsv.gz").relative_to(ROOT).as_posix(),
        "treeDigest":check_file(SCORES/"candidate.tsv.gz"),
        "interpretation":pair("Kew 物种树只提供编号对应。拓扑由基因树估计，二分决策含脆弱分组。",
                         "Published tree used for identifiers only. Resolved topology estimated from gene trees includes unstable groups.")})
    peers=["gen.nuclear","gen.chen","gen.onekp"]
    h=linked_hierarchy(doc,"inferred",("G10 重估核树","G10 screened nuclear estimate"),"inference",
          ("保留局部和整树敏感性检查后仍成立的分组。","Clades retained after local and whole-tree sensitivity checks."),
          "ev.g10",[raw,*peers])
    require(len(h.pre)==32191,"unexpected G10 screening")
    source=next(a for a in doc["ensembles"] if a["id"]=="loci.kew4")
    files={**source["files"],**{x:resource(SCORES/(x+".tsv.gz")) for x in ("quartets","evidence")}}
    panel="loci.candidate"
    ev=["ev.fitted","ev.gcf","ev.genetrees"]
    doc["ensembles"].append({**source,"id":panel,"reference":raw,"recountOf":source["id"],"files":files,
        "evidence":ev,"assumptions":pair("复用同一基因树及编号，按新邻接重新计算。不能算作另一份观测。",
                                     "Reuse numeric labels and trees. Recount for new incident sides, without independent replication.")})
    fit=read(DIR/"joint8/summary.json")
    doc["inferences"].append(dict(id="fit.g10",format="quartet-search-1",ensemble=panel,screened="gen.inferred",
        comparisons=peers,pivot=fit["pivot"],clusters=fit["clusters"],partitions=fit["tripartitions"],
        objective="shared_unrooted_quartets",score=fit["score"],total=fit["total"],solutions=int(fit["ties"]),
        files={k:resource(DIR/x) for k,x in FIT_FILES.items()},evidence=["ev.g10","ev.search","ev.omit","ev.fitted"],
        assumptions=pair("候选内最优。全部实例等权的搜索和逐基因均值过半的局部核查分开。外侧编号只定遍历方向。",
                         "Optimal in the specified set. Pooled search and local equal-gene screening differ. Pivot for traversal only.")))
    focus={"i10-n00065","i10-n00066","i10-n00092","i10-n02385","i10-n38528","i10-n01872"}
    for row in rows(SCORES/"evidence.tsv.gz"):
        k=row["node"]
        if k not in focus:
            continue
        focus.remove(k)
        target="lin."+k
        doc["lineages"].append(dict(id=target,genealogy=raw,anchor=k,evidence=ev,
            label=pair("重估树候选 "+k,"Fitted candidate "+k),
            scope=pair("限未收缩树的原分支与所列材料。","Unscreened fitted edge and its sampled material only.")))
        for code,term in (("gCF","AB|CD"),("q1","AB|CD"),("q2","AC|BD"),("q3","BC|AD")):
            note=pair("可判基因树中完全显示 AB|CD 的百分比。","Percent of decisive trees displaying AB|CD.") if code=="gCF" else pair(
                f"按候选邻接的 {term} 逐基因四元组均值。",f"Mean of per-locus fractions for {term} on the fitted edge.")
            doc["metrics"].append(dict(id=panel+"."+k+"."+code.lower(),axis="concordance",target=target,
                measure=code,ensemble=panel,value=metric_value(row,code),method="local-quartets-1",definition=note,evidence=ev))
    require(not focus,"missing fitted metric")
