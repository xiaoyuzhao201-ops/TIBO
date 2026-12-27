"""Revision five. Falsifiable claims tied to named peer-tree witnesses, with no taxon grafts."""
from .catalog import pair
from .systematics import DATA,GEN,rows
from .systematics.tree import Index
from .systematics.materials import identities
from .validate import require

TRIPLET = ("SRR18139181","SRR18139180","SRR18139176")
LEFT = ("s30939","s30941","s30943")
RIGHT = ("c22-helanthium","c22-hydrcly19019","c22-limn2cly19018")
Z_FORK = "z24-2719f2d22ec6633a"
C_FORK = "c22-node-12-13"


def certificate(study, labels, pair_index, node):
    tree=Index(rows(GEN/f"{study}.tsv.gz"))
    metadata={r["sample"]:r for r in rows(GEN/f"{study}_samples.tsv.gz")}
    for x,uid in zip(labels,TRIPLET):
        require(identities(study,metadata[x])=={"run:"+uid},"triple identity drift")
    require(tree.mrca([labels[pair_index],labels[2]])==node and
            labels[1-pair_index] not in tree.descendants(node),"published triple drift")
    return tree.records[node]


def add_diagnostics(doc, citation, evidence):
    z=certificate("nuclear",LEFT,0,Z_FORK)
    c=certificate("chen",RIGHT,1,C_FORK)
    core,=[r for r in rows(GEN/"material_hierarchy.tsv.gz") if r["source"]=="k4-n00139"]
    citation(doc,"placement26","TIBO cross-study placement and rooted-triple audit","TIBO project",2026,
        "urn:tibo:placements.1","1 · docs/research/40-placement.md","Local analysis, upstream terms apply.",
        ("逐条测试插入位置，独立比对核树三元关系。","Per-tip placement sets and direct comparison of rooted triples."),
        ("三棵对照核树的未配对记录及其交集。","Unpaired occurrences in three nuclear peers and overlaps."),
        "tibo",("tibo.core","zenodo","chen","kp19"))
    for k,source,locator,text in (
        ("ev.lim.z","zenodo",Z_FORK+" · "+", ".join(LEFT),
         ("Zuntini 核树在这三份材料上将第一和第三份归在一起。","The first and third form a pair on restriction.")),
        ("ev.lim.c","chen","Fig. 2 · "+C_FORK+" · "+", ".join(RIGHT),
         ("Chen 核树在同三个运行号上将第二和第三份归在一起。","The second and third form a pair for the same run IDs.")),
        ("ev.lim.overlap","placement26","placement-pairs.tsv · s30943 · c22-limn2cly19018 · full",
         ("三处与五处候选只在一个多分叉重叠。","The three and five candidate positions share only one fork."))):
        evidence(doc,k,source,locator,text,extraction="programmatic")
    evidence(doc,"ev.lim.conflict","placement26","peer-triples.tsv · "+",".join(LEFT)+" · full and screened",
        ("两棵树给出相反三元关系。重叠位置不足以选择一种细分。",
         "The incompatible triples prevent treating the shared fork as a unique resolved history."),
        stance="challenge",extraction="programmatic")
    for k,source,node,ev,description in (
        ("lin.lim.z","gen.nuclear",Z_FORK,"ev.lim.z",("Zuntini 比较枝","Zuntini source edge")),
        ("lin.lim.c","gen.chen",C_FORK,"ev.lim.c",("Chen 比较枝","Chen source edge")),
        ("lin.lim.core","gen.core",core["id"],"ev.lim.overlap",("G4 候选多分叉","G4 candidate fork"))):
        doc["lineages"].append(dict(id=k,genealogy=source,anchor=node,evidence=[ev],label=pair(*description),
            scope=pair("该来源的后代集合。三元比较另限共同运行号。",
                       "Descendants in the source. Triple comparison restricted to three matching run IDs.")))
    for key,target,measure,value,ev,method,axis in (
        ("lim.z.q1","lin.lim.z","q1",z["q1"],"ev.lim.z","ASTRAL","concordance"),
        ("lim.z.pp1","lin.lim.z","pp1",z["pp1"],"ev.lim.z","ASTRAL","topology"),
        ("lim.c.lpp","lin.lim.c","LPP",c["LPP"],"ev.lim.c","ASTRAL · Fig. 1 annotation","topology")):
        doc["metrics"].append(dict(id=key,target=target,measure=measure,value=float(value),method=method,axis=axis,
            definition=pair("原树入边的报告值。三元比较没有另行估计支持。",
                            "Original edge value. No support re-estimation for the restricted triple."),evidence=[ev]))
    for suffix,other,partner,ev in (("z","c","Helanthium bolivianum","ev.lim.z"),
                                     ("c","z","Hydrocleys nymphoides","ev.lim.c")):
        doc["hypotheses"].append(dict(id="hyp.lim."+suffix,basis="synthesis",
            title=pair("三元关系中的配对 · "+partner,"Restricted pairing with "+partner),
            targets=["lin.lim."+suffix,"lin.lim.core"],alternatives=["hyp.lim."+other],
            claim=pair("仅在三个材料中，Limnocharis flava 与 "+partner+" 更近。",
                       "On the three runs, Limnocharis flava pairs with "+partner+"."),
            prediction=pair("这一配对可在共用材料的其他核树上重现。",
                            "The pairing recurs on another nuclear tree with the same material."),
            test=pair("固定 "+", ".join(TRIPLET)+" 比对。对照树已经给出反例。",
                      "Compare "+", ".join(TRIPLET)+". The other tree gives a counterexample."),
            evidence=[ev,"ev.lim.overlap"],contrary=["ev.lim.conflict"]))
    rates={(r["clock"],r["scope"]):float(r["loss_over_gain"])
           for r in rows(DATA/"ecology-extra/rates.tsv") if r["kind"]=="best"}
    for clock in ("age154","age247"):
        require(rates[clock,"all"]>4 and rates[clock,"mask_s31885"]==rates[clock,"direct"]==0,"rate result drift")
    citation(doc,"rates26","TIBO asymmetric seagrass-rate profiles","TIBO project",2026,
        "urn:tibo:rates.1","1 · docs/research/42-rate-profile.md","Local analysis, upstream terms apply.",
        ("固定非海草根的二状态模型，比较两种定年与逐条遮蔽。","Two-state model, non-seagrass root, two time scales and omissions."),
        ("Zuntini 泽泻目样本及其现有标签。","Sampled Zuntini Alismatales with existing labels."),
        "tibo",("zenodo","matrix26"))
    evidence(doc,"ev.rates.all","rates26","data/ecology-extra/rates.tsv · all / best",
        ("全部标签下两次最优退出与转入比均大于 4。","Both fitted loss-to-gain ratios exceed four using all labels."),
        extraction="programmatic")
    evidence(doc,"ev.rates.mask","rates26","data/ecology-extra/rates.tsv · mask_s31885 and direct / best",
        ("采用直接记录或只遮去 s31885 后，退出率均落在零边界。不能稳健判断速率方向。",
         "Direct records or masking s31885 put the exit rate on the zero boundary. Direction is unstable."),
        stance="challenge",extraction="programmatic")
    doc["hypotheses"].append(dict(id="hyp.rates",basis="model",
        title=pair("海草状态的转出速率是否较高","Is exit from the seagrass state faster?"),
        claim=pair("在当前二态模型中尝试将转出和转入作为不同速率。方向未获稳健支持。",
                   "A two-rate model is considered. A faster exit rate lacks robust support."),
        targets=[f"clock.{year}.{scope}.fixed" for year in (154,247) for scope in ("all","direct")],
        evidence=["ev.rates.all"],contrary=["ev.rates.mask"],
        prediction=pair("若方向稳健，逐一去掉间接记录后方向应保留。",
                        "A robust direction would persist under single omissions of indirect records."),
        test=pair("两种年龄下分别遮去 13 条间接记录中的一条，比较似然剖面。检验未通过。",
                  "Omit each of 13 indirect records in turn at both scales. The prediction fails.")))


def verify_diagnostics(root):
    """Also check the published placement files, which are generated separately from TEL."""
    entry,=[r for r in rows(root/"placement-pairs.tsv") if r["sample"]==LEFT[2] and r["scheme"]=="full"]
    require((entry["left_cells"],entry["right_cells"],entry["overlap"],entry["witness"])==
            ("3","5","1","fork:k4-n00139"),"shared placement drift")
    conflicts=[r for r in rows(root/"peer-triples.tsv") if r["abc"]==",".join(LEFT)]
    require({r["scheme"] for r in conflicts}=={"full","screened"} and
            all(r["peer_abc"]==",".join(RIGHT) and r["left_pair"]=="ac|b" and r["right_pair"]=="bc|a"
                for r in conflicts),"peer conflict drift")
