"""Document the evidence layers and the models applied to external sampled trees."""
from . import ROOT
from .catalog import pair
from .fieldwork import SOURCES
from .systematics import DATA, rows, check_file
from .validate import read


def add_science(doc,citation,evidence):
    d=read(DATA/"kew4"/"manifest.json")
    citation(doc,"kew4","Kew Tree of Life Explorer, release 4.0",d["credit"],2026,d["notes"],
        d["release_month"]+" · "+d["citation"],"CC BY 4.0",
        ("核基因加权 ASTRAL 树，另由 ASTRAL-IV 在同拓扑计算支持。",
         "Nuclear weighted ASTRAL topology with additional ASTRAL-IV annotations."),
        ("保留全部被子样本，移除外群。","All angiosperm samples, outgroup removed."),"paftol")
    citation(doc,"tibo4","TIBO sampled clades on Kew 4.0","TIBO project",2026,
        "urn:tibo:g20261226.2","g20261226.2","Retain the source terms. Local research release.",
        ("四元组筛选、严格同名和共有运行号下的分支冲突审查。",
         "Quartet screening, then crossing tests using name and shared-run projections."),
        ("五棵发表树。","Five source trees."),"tibo",("kew4","tibo26"))
    citation(doc,"tibo.runs","TIBO sampled clades from nuclear topologies and shared runs",
        "TIBO project",2026,"urn:tibo:g20261226.3","g20261226.3",
        "Retain the source terms. Local research release.",
        ("去除所有名称及分类字段后，按四元组多数和双向唯一运行号交集的冲突收缩。",
         "Quartet majority and absence of crossings on injectively matched runs, without taxonomic labels."),
        ("三棵核树，Kew 4.0 为承载树。","Three nuclear trees. Kew 4.0 supplies the sampled hierarchy."),
        "tibo",("kew4","zenodo","chen"))
    citation(doc,"tibo.core","TIBO sampled nuclear clades with direct material comparisons",
        "TIBO project",2026,"urn:tibo:g20261226.4","g20261226.4",
        "Retain the source terms. Local research release.",
        ("在 Kew 原树上检查四元组多数及按运行号、同版组装、OneKP 原码匹配的三组投影。",
         "Quartet majority on Kew, checked against three projections on runs, assembly versions and OneKP codes."),
        ("四棵核树，分类名称在计算后加入。","Four nuclear trees. Classification names added afterwards."),
        "tibo",("kew4","zenodo","chen","kp19"))
    citation(doc,"matrix26","Alismatales lifestyle records and alternative operational definitions",
        "TIBO project",2026,"urn:tibo:habitat.1","1 · source and locator per TSV row, docs/research/23-habitat.md",
        "Factual records only. Terms vary by source.",
        ("原文生活型、共享运行号、同名或种级资料，分列来源。","Published labels and effective linkage method per row."),
        ("三棵发表树的泽泻目样本。","Sampled Alismatales on three published trees."),
        "tibo",("chen","ma","zenodo","kew4","tio"))
    evidence(doc,"ev.k4","kew4","tree/species, all three annotations and specimen_manifest.txt",
        ("被子样本树，保留缺值和各出版版本。","Angiosperm tree retaining missingness and separate support annotations."),
        extraction="programmatic")
    evidence(doc,"ev.k4.at","kew4","k4-n00233 · 216 samples · treeoflife.wastral.4.0.tree",
        ("两科在此拓扑成支，加权 ASTRAL 报 0.98。","The two families form a sampled clade. Weighted ASTRAL 0.98."),
        extraction="programmatic")
    evidence(doc,"ev.k4.alt","kew4","k4-n00233 · treeoflife.all_support_values.4.0.tree",
        ("同一边 pp1 约 0.000012，q1 约 0.354，小于 q2。","Same edge pp1 about 0.000012, q1 about 0.354, below q2."),
        stance="challenge",extraction="programmatic")
    evidence(doc,"ev.g2","tibo4","tibo/systematics/classify.py · g20261226.2",
        ("核树的收缩，未添加分类骨架。","A contraction of the nuclear tree. No grafted groupings."),extraction="programmatic")
    evidence(doc,"ev.g3","tibo.runs","tibo/systematics/genetic.py · g20261226.3",
        ("保留 12,057 个非根内部分支，所有名称都在拓扑形成后加入。",
         "12,057 non-root internal branches. Names applied only after construction."),extraction="programmatic")
    evidence(doc,"ev.g4","tibo.core","tibo/systematics/materials.py · g20261226.4",
        ("保留 12,051 个非根内部分支。共同编号反映数据重用，不能独立计票。",
         "12,051 retained non-root internal branches. Reused data do not constitute independent votes."),
        extraction="programmatic")
    evidence(doc,"ev.hab","chen","Table S1 C and Fig. 2, 91 ingroup labels",
        ("四类生活型逐样本核对。","Four lifestyle classes checked per sampled tip."),"observation",extraction="programmatic")
    evidence(doc,"ev.matrix","matrix26","data/habitat/*.tsv · source, locator, match and possible_issues",
        ("二元编码及缺失机制随表保存。","Binary recodings with row-specific sources and caveats."),"synthesis")
    for key,title,scope,stem,tag,ev,uses,description in [
        ("kew4",("Kew 4.0 核树","Kew 4.0 nuclear tree"),"nuclear","kew4/kew4","kew4/kew4_samples",["ev.k4"],[],
         ("保留两种支持计算。","Two distinct sets of support annotations.")),
        ("expanded",("TIBO 名称及运行号联合核对树","TIBO joint audit hierarchy"),"derived",
         "reference/expanded","reference/expanded_material",["ev.g2"],["gen.kew4","gen.nuclear","gen.plastid","gen.chen","gen.onekp"],
         ("作者原树的保守分辨率版本。","Conservative resolution of the published tree.")),
        ("genetic",("TIBO 运行号树","TIBO shared-run hierarchy"),"derived",
         "genetic/run_hierarchy","reference/expanded_material",["ev.g3"],["gen.kew4","gen.nuclear","gen.chen"],
         ("只用报道的核树、四元组和运行号确定分组。异名和传统等级留待事后比较。",
          "Membership determined by published nuclear topology, quartets and run IDs. Names and ranks are overlays.")),
        ("core",("TIBO 被子植物遗传分类树","TIBO genetic hierarchy of flowering plants"),"derived",
         "genetic/material_hierarchy","reference/expanded_material",["ev.g4"],
         ["gen.kew4","gen.nuclear","gen.chen","gen.onekp"],
         ("只比较发表的核树和直接共用标识。保留未决的多分支。",
          "Only published nuclear trees with directly shared identifiers. Unresolved splits remain open.")),
        ("dates",("两种定年情景","Alternative calibrated ages"),"nuclear",
         "dates/tree","dates/material",["pa.time"],["gen.nuclear"],
         ("时间树实际有 9,511 个样本。只在分割完整相同时映回原树。",
          "9,511 actual tips on the chronograms. Only exact sampled sets map back."))]:
        tree=DATA/(stem+".tsv.gz")
        material=DATA/(tag+".tsv.gz")
        obj=dict(id="gen."+key,title=pair(*title),scope=scope,evidence=ev,
                 treeFile=tree.relative_to(ROOT).as_posix(),sampleFile=material.relative_to(ROOT).as_posix(),
                 treeDigest=check_file(tree),sampleDigest=check_file(material),
                 sampleCount=sum(1 for _ in rows(material)),nodeCount=sum(1 for _ in rows(tree)),
                 interpretation=pair(*description))
        if uses:
            obj["uses"]=uses
        doc["genealogies"].append(obj)
    doc["lineages"].append(dict(id="lin.at",genealogy="gen.kew4",anchor="k4-n00233",
        label=pair("天南星科与岩菖蒲科","Araceae and Tofieldiaceae"),evidence=["ev.k4.at","ev.k4.alt"],
        scope=pair("Kew 4.0 的 216 个实际后代样本。","216 sampled descendants in release 4.0.")))
    doc["hypotheses"].append(dict(id="hyp.at",title=pair("Kew 4.0 的 AT 分支","AT clade in Kew 4.0"),
        claim=pair("天南星科与岩菖蒲科成支。与网络 H1 共享局部分叉，机制未定。",
                   "The two families form a clade. A local split is shared with H1, without diagnosing a mechanism."),
        prediction=pair("共同材料上保留 AT。","An AT split on the matched subset."),
        test=pair("限制为同一批运行号，各支持字段分别核对。","Restrict to shared run IDs and compare annotations separately."),
        targets=["lin.at","gen.kew4"],evidence=["ev.k4.at"],contrary=["ev.k4.alt"],basis="synthesis",
        alternatives=["hyp.h0","hyp.h2"]))
    node=next(r for r in rows(DATA/"kew4"/"kew4.tsv.gz") if r["id"]=="k4-n00233")
    for key,measure,axis,method,description in [
        ("q1","q1","concordance","all_support_values","归一化主四元组支持"),
        ("q2","q2","concordance","all_support_values","第二种解析的归一化四元组支持"),
        ("q3","q3","concordance","all_support_values","第三种解析的归一化四元组支持"),
        ("wastral","LPP","topology","weighted ASTRAL","加权树的显示值"),
        ("pp1","pp1","topology","all_support_values","主解析的局部后验")]:
        doc["metrics"].append(dict(id="k4.at."+key,target="lin.at",measure=measure,axis=axis,
            value=float(node[key]),method=method,definition=pair(description,method+" "+key),
            evidence=["ev.k4.at" if key=="wastral" else "ev.k4.alt"]))
    for trait,domain,labels in [
        ("marine.binary",["other","marine"],("海草标签","Seagrass category")),
        ("immersed.binary",["other","immersed"],("主要沉水生活型","Predominantly submerged"))]:
        doc["traits"].append(dict(id=trait,domain=domain,label=pair(*labels),evidence=["ev.hab","ev.matrix"],
            definition=pair("按表内判据和口径分类，空值表示未核。","See matrix conventions. Blank means unverified.")))
    anchors={"chen":"c22-node-01-91","nuclear":"z24-6c53cecea0213cdd","kew4":"k4-n00063"}
    for key,name in SOURCES.items():
        path=DATA/"habitat"/(name+".tsv")
        mat="matrix."+key
        doc["matrices"].append(dict(id=mat,genealogy="gen."+key,anchor=anchors[key],file=path.relative_to(ROOT).as_posix(),
            digest=check_file(path),sampleCount=sum(1 for _ in rows(path)),format="habitat-tsv-1",
            evidence=["ev.hab","ev.matrix"],
            assumptions=pair("生活型非采集地盐度，分开处理材料与名称。","Life form, not collection salinity. Linkages retained.")))
        for field,scope,tag in [("marine","all","main"),("marine","direct","direct"),
                                ("marine","screened","screened"),("marine_broad","all","broad"),("submerged","all","immersed")]:
            submerged=field=="submerged"
            doc["reconstructions"].append(dict(id=f"model.{key}.{tag}",matrix=mat,method="sankoff",field=field,scope=scope,
                trait="immersed.binary" if submerged else "marine.binary",states=["other","immersed" if submerged else "marine"],
                root=["other"],costs=[[0,1],[1,0]],evidence=["ev.matrix","ev.hab"],
                assumptions=pair("根取负类，转换等代价，缺测不约束。","Negative root, equal costs. Missing tips unconstrained.")))


def add_calibrations(doc,evidence):
    """The reported assignment and the constraints explicit in the archived config are distinct."""
    anchors={}
    for f in rows(DATA/"fossils"/"calibrations.tsv"):
        id=f["id"]
        anchor=f["anchor"]
        ev="ev."+id
        evidence(doc,ev,"zenodo",f["locator"],(
            f'{f["fossil"]}，报告下限 {f["minimum"]} Ma。配置状态 {f["status"]}。',
            f'{f["fossil"]}, reported minimum {f["minimum"]} Ma. Configuration status {f["status"]}.'),
            "metadata","support" if f["status"]=="treepl_explicit" else "context","programmatic")
        line="dated."+anchor
        if anchor not in anchors:
            entry=dict(id=line,genealogy="gen.dates",anchor=anchor,
                label=pair("定年树节点 "+anchor,"Time-tree node "+anchor),
                scope=pair("两份原始标本标签的最近共同祖先。","MRCA of the two named terminals on the chronogram."),
                evidence=["pa.time"])
            anchors[anchor]=entry
            doc["lineages"].append(entry)
        anchors[anchor]["evidence"].append(ev)
        cal=dict(fossil=f["fossil"],placement=f["assignment"],alternative=f["angio_assignment"],
                 status=f["status"],samples=[f["sample_a"],f["sample_b"]],sourceRecord=id)
        if f["flags"]:
            cal["flags"]=f["flags"]
        doc["temporal"].append(dict(id="age."+id,subject=line,method="AngioCal v1.1 / Zuntini 2024",
                  unit="Ma",kind="fossil",younger=float(f["minimum"]),calibration=cal,evidence=[ev]))


def add_clocks(doc,evidence):
    evidence(doc,"ev.clock","matrix26","tibo/clock_model.py · one fitted rate · 2024 nuclear chronograms",
        ("在精确匹配时间树的泽泻目上拟合对称二态过程。未核分支与有观测路径分别统计。",
         "Symmetric binary model fitted on dated Alismatales. Count covered paths separately."),extraction="programmatic")
    for cap in ("154","247"):
        for scope in ("all","direct"):
            for root,prior in (("fixed",[1,0]),("free",[0.5,0.5])):
                doc["reconstructions"].append(dict(id=f"clock.{cap}.{scope}.{root}",method="symmetric_ctmc",
                    matrix="matrix.nuclear",trait="marine.binary",states=["other","marine"],clock="age"+cap,
                    field="marine",scope=scope,prior=prior,evidence=["ev.clock","ev.matrix","pa.time"],
                    assumptions=pair("单一固定树，转移率对称且恒定，由边际似然拟合。仅为模型条件结果。",
                          "Fixed tree and homogeneous symmetric rates. Conditional on the fitted rate.")))
