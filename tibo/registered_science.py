"""Revision 6. Identifiers support comparisons, profiles support conditional groupings."""
from . import ROOT
from .catalog import pair
from .systematics import DATA,GEN,check_file,rows
from .systematics.tree import Index
from .systematics.registry import catalog,VERSION as G5
from .systematics.synthesis import VERSION as G6
from .validate import require


def linked_hierarchy(doc,code,title,folder,description,ev,uses):
    path=DATA/folder/"hierarchy.tsv.gz"
    samples=DATA/"reference/expanded_material.tsv.gz"
    hierarchy=Index(rows(path))
    doc["genealogies"].append(dict(id="gen."+code,title=pair(*title),scope="derived",evidence=[ev],
        treeFile=path.relative_to(ROOT).as_posix(),sampleFile=samples.relative_to(ROOT).as_posix(),
        treeDigest=check_file(path),sampleDigest=check_file(samples),sampleCount=len(hierarchy.tips),
        nodeCount=len(hierarchy.pre),uses=uses,interpretation=pair(*description)))
    return hierarchy


def add_registered(doc,citation,evidence):
    citation(doc,"ena26","European Nucleotide Archive · four project metadata reports","EMBL-EBI",2026,
        "https://www.ebi.ac.uk/ena/browser/view/PRJEB21674","2026-12-26 · data/registry/source.json",
        "EMBL-EBI terms of use. Factual metadata only.",
        ("按运行、样本与 BioSample 编号联查四个项目。","Linking run and sample identifiers in four file reports."),
        ("PRJEB21674、PRJEB4921、PRJEB49212、PRJEB8056 的 2,836 行。",
         "2,836 entries in PRJEB21674, PRJEB4921, PRJEB49212 and PRJEB8056."),"ena")
    citation(doc,"tibo.ena","TIBO nuclear classification with public archive aliases","TIBO project",2026,
        "urn:tibo:"+G5,G5,"Local analysis, source terms apply.",
        ("仅引入快照内唯一的档案对应。先排除非一对一关系，再检查投影交叉。",
         "Snapshot-specific aliases, injective comparisons and projected crossing checks."),
        ("四棵核树，保留 Kew 取样范围。","Four nuclear trees on Kew's terminal set."),
        "tibo",("tibo.core","ena26","kp19"))
    citation(doc,"aho81","Inferring a Tree from Lowest Common Ancestors with an Application to the Optimization of Relational Expressions",
        "Alfred V. Aho, Yehoshua Sagiv, Thomas G. Szymanski, Jeffrey D. Ullman",1981,"10.1137/0210030",
        "SIAM Journal on Computing 10, 405–421","Method citation. No text or software redistributed.",
        ("从共同祖先约束构造树。","Construction of trees from constraints on common ancestors."),
        ("算法出处。","Algorithm reference."))
    citation(doc,"tibo.synthesis","Conditional nuclear supertree projections","TIBO project",2026,
        "urn:tibo:"+G6,G6,"Local analysis, source terms apply.",
        ("互相收起交叉枝，检验联合相容，求限制到 Kew 后的必需分组。四方案取交。",
         "Simultaneous holds, joint compatibility, then the intersection of entailed Kew groups across four profiles."),
        ("20,475 个 Kew 末端。按条件成立的备选关系。","20,475 Kew tips. Conditional alternative."),
        "tibo",("tibo.ena","aho81","zenodo","chen","kp19"))
    evidence(doc,"ev.g5","tibo.ena","data/registry/hierarchy.tsv.gz · docs/research/44-registered-audit.md",
        ("保留 12,050 个非根内枝。归并后的共用标识不构成独立取样。",
         "12,050 retained non-root internal branches. Shared identifiers do not create independent samples."),
        extraction="programmatic")
    evidence(doc,"ev.g6","tibo.synthesis","data/synthesis/summary.json · tools/rebuild_synthesis.py",
        ("四组条件均保留 96 个额外分组，其中 37 个未见于 Kew 原树。",
         "96 extra groups survive all four conditions. 37 are absent from the original Kew topology."),
        extraction="programmatic")
    g5=linked_hierarchy(doc,"ena",("G5 档案编号核树","G5 registered nuclear backbone"),"registry",
        ("保守主树。分类名称不参与筛选。","Conservative working tree, inferred without taxonomic names."),
        "ev.g5",["gen.kew4","gen.nuclear","gen.chen","gen.onekp"])
    g6=linked_hierarchy(doc,"synthesis",("G6 条件综合树","G6 conditional synthesis"),"synthesis",
        ("多来源整合假说。按给定约束必需不等同于历史确定。",
         "Conditional requirements of multiple source profiles, subject to model and sampling choices."),
        "ev.g6",["gen.ena","gen.nuclear","gen.chen","gen.onekp"])
    require(len(g5.tips)==len(g6.tips)==20475 and len(g5.pre)==32526 and len(g6.pre)==32622,
            "changed classification counts")
    lauraceae(doc,evidence,g5)
    hypotheses(doc,evidence,g5,g6)


def lauraceae(doc,evidence,g5):
    sample=catalog().alias
    require(sample["onekp:KAYP"]==sample["run:ERR2040131"]==sample["biosample:SAMEA104170175"]=="sample:ERS1829193",
            "KAYP alias changed")
    k=Index(rows(DATA/"kew4/kew4.tsv.gz"))
    z=Index(rows(GEN/"nuclear.tsv.gz"))
    anchor="k4-n08958"
    ident="tbc5de2cfc6a5ff96b8cb24"
    require(ident not in g5.records and k.n(anchor)==24 and
            set(("k4-s04481","k4-s04484"))<=set(k.descendants(anchor)) and "k4-s04518" not in k.descendants(anchor)
            and "s17607" not in z.descendants(z.mrca(["s20561","s11537"])),"Lauraceae triple drift")
    evidence(doc,"ev.kayp","ena26","data/registry/ena.tsv · ERS1829193, SAMEA104170175, ERR2040131",
        ("运行与样本在档案中对应。","The run and both sample identifiers occur in the same record."),
        "metadata",extraction="programmatic")
    evidence(doc,"ev.kayp.code","kp19","Supplementary Table 1 · KAYP, ERS1829193",
        ("四字码只对应一条且未被其他四字码共用的样本记录。","This code has a single, unshared sample record."),
        "metadata",extraction="programmatic")
    evidence(doc,"ev.laur.k4","kew4",anchor+" · k4-s04481, k4-s04484 | k4-s04518",
        ("24 端原枝包含前两端，不含第三端。","The original 24-tip group contains the first two, excluding the third."),
        extraction="programmatic")
    evidence(doc,"ev.laur.z","zenodo","s17607 | s20561, s11537 · z24-33f8f6c0053fa644",
        ("同一组三个材料按登记对应后，后两端成对。三条嵌套反例的 q1 均不超过一半。",
         "The last two form a pair under the registry links. None of three opposing nested edges has majority q1."),
        stance="challenge",extraction="programmatic")
    doc["lineages"].append(dict(id="lin.laur",genealogy="gen.kew4",anchor=anchor,
        label=pair("樟科内原 24 端分组","Original 24-tip group in Lauraceae"),evidence=["ev.laur.k4"],
        scope=pair("Kew 原树，G4 保留，G5 收起。","Kew tree, retained in G4 and contracted in G5.")))
    doc["hypotheses"].append(dict(id="hyp.laur",basis="synthesis",
        title=pair("樟科内 24 端分组","A 24-tip grouping in Lauraceae"),
        claim=pair("原分组在加入 KAYP 的可比范围后仍成立。共同三端检验出现反例。",
                   "The group would persist after adding KAYP. A shared triplet contradicts that prediction."),
        prediction=pair("KAYP 与 s20561 的对应端应先成对。","KAYP should pair with the counterpart of s20561."),
        test=pair("在两棵树上裁到三个编号对应端，另行检查反例枝支持。",
                  "Restrict both trees to the three matched terminals and inspect opposing support separately."),
        targets=["lin.laur","gen.ena"],evidence=["ev.laur.k4","ev.kayp","ev.kayp.code"],contrary=["ev.laur.z"]))
    for measure in ("q1","pp1","wastral"):
        doc["metrics"].append(dict(id="laur."+measure,target="lin.laur",axis="concordance" if measure=="q1" else "topology",
            method="Kew 4.0 "+measure,measure=measure if measure!="wastral" else "LPP",value=float(k.records[anchor][measure]),
            definition=pair("原枝字段。未将数值传给三元组。","Original full branch, not re-estimated on the triplet."),
            evidence=["ev.laur.k4"]))


def hypotheses(doc,evidence,g5,g6):
    proposals=list(rows(DATA/"synthesis/additions.tsv"))
    register={r["sample"]:r["id"] for r in rows(DATA/"reference/registry4.tsv.gz")}
    require(len(proposals)==96 and set(g6.records)-set(g5.records)=={r["id"] for r in proposals},
            "changed synthesis set")
    for r in proposals:
        k=r["id"]
        require(set(g6.descendants(k))=={register[x] for x in r["members"].split(",")} and
                g6.n(k)==int(r["tips"]),"changed projected members")
        is_ac=k=="tbc4540f3f241106a58f123"
        label=("泽泻目 A+C 分组","Alismatales A+C") if is_ac else (
            "候选分支 "+r["node"],"Proposed clade "+r["node"])
        eid="ev.joint."+k
        limited="ev.limit."+k
        members=r["tips"]
        origins=r["minimum_sources"]
        evidence(doc,eid,"tibo.synthesis","data/synthesis/additions.tsv · "+k,
            ("四方案均要求该分组。筛枝后整组编号相同的方案中，固定撤枝，最少追加来源为 "+origins+"。",
             "Required in four profiles. Minimal additional trees with exact identifiers and screened holds fixed: "+origins+"."),
            extraction="programmatic")
        if r["opposing"]:
            detail=("存在交叉原枝，最高 q1 为 "+r["highest_opposing_q1"]+"。",
                    "Crossing Kew edges have maximum q1 of "+r["highest_opposing_q1"]+".")
            stance="challenge"
        else:
            detail=("原枝 q1 为 "+r["source_q1"]+"，未达主树门槛。",
                    "The source q1 of "+r["source_q1"]+" falls below the G5 criterion.")
            stance="inconclusive"
        evidence(doc,limited,"kew4",r["opposing"] or r["source_node"],detail,stance=stance,extraction="programmatic")
        doc["lineages"].append(dict(id="lin.joint."+k,genealogy="gen.synthesis",anchor=k,label=pair(*label),
            evidence=[eid,limited],scope=pair("只指这 "+members+" 个取样末端。","Only the indicated "+members+" Kew tips.")))
        h=dict(id="hyp.joint."+k,basis="synthesis",title=pair(*label),
            claim=pair("在目前保留的四套来源约束内，该组是投到 Kew 范围后的必需簇。生物学解释有待检验。",
                       "Required on the Kew projection under four current constraint profiles. Biological validity remains open."),
            prediction=pair("在同一范围内的独立核树应保持这组后代。","An independent nuclear tree on this sample should preserve this group."),
            test=pair("核对样本身份并检索交叉枝，重新取样和模型的结果分开记录。",
                      "Verify sample identity and test for crossings. Keep new sampling and model results separate."),
            targets=["lin.joint."+k],evidence=[eid,"ev.g6"],contrary=[limited])
        if is_ac:
            h["evidence"].extend(["chen.h0","ev.nuclear"])
            h["alternatives"]=["hyp.at","hyp.h2"]
            h["contrary"].append("chen.au")
        doc["hypotheses"].append(h)
