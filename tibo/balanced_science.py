"""Retain support, opposition and dependence on the order in which conflicts were held."""
from .catalog import pair
from .systematics import DATA,GEN,rows
from .systematics.balanced import VERSION
from .systematics.interrogate import observation
from .systematics.tree import Index
from .registered_science import linked_hierarchy
from .validate import require


def add_balanced(doc,citation,evidence):
    citation(doc,"tibo.balanced","TIBO joint projections with simultaneous two-sided holds","TIBO project",2026,
        "urn:tibo:"+VERSION,VERSION,"Local analysis. Retain all source terms.",
        ("将 Kew 先收起冲突的结果与四棵树同时撤去相交原枝的结果对照。取八方案的交集。",
         "Compare prior Kew contraction and four-way simultaneous holds. Intersect eight projected consensuses."),
        ("保留所有 Kew 被子植物取样末端。","All angiosperm occurrences in Kew 4.0."),
        "tibo",("tibo.synthesis","tibo.ena","kew4"))
    evidence(doc,"ev.g7","tibo.balanced","data/balanced/summary.json · docs/research/54-balanced-audit.md",
        ("G5 之外的 78 个分组在八种处理下均为必需。它们没有与 Kew 中 q1 过半的原枝交叉。",
         "78 additional groups are required under all eight treatments. None crosses a Kew majority branch."),
        extraction="programmatic")
    evidence(doc,"ev.g7.order","tibo.balanced","data/balanced/review.tsv · retained=0",
        ("G6 另有 18 个分组依赖撤枝的顺序。两侧同时收起后，不能再从保留的约束推出这些分组。",
         "18 G6 groups are order-sensitive. After simultaneous holds they are no longer entailed."),
        stance="inconclusive",extraction="programmatic")
    balanced=linked_hierarchy(doc,"balanced",("G7 八方案综合树","G7 eight-profile projection"),"balanced",
        ("在多个条件下共通的推论，未测序的种不按名称补入。",
         "Implications shared by multiple assumptions. No species added by spelling."),
        "ev.g7",["gen.synthesis","gen.ena","gen.kew4","gen.nuclear","gen.chen","gen.onekp"])
    held=list(rows(DATA/"balanced/review.tsv"))
    joint={r["anchor"]:r for r in doc["lineages"] if r.get("genealogy")=="gen.synthesis"}
    hyp={r["id"]:r for r in doc["hypotheses"]}
    require(len(held)==96 and len(balanced.pre)==32604 and len(set(joint)&set(balanced.pre))==78,
            "unexpected eight-profile group count")
    for r in held:
        k=r["id"]
        claim=hyp["hyp.joint."+k]
        if r["retained"]=="1":
            require(k in balanced.records and float(r["max_opposing_q1"] or 0)<=0.5,"opposing majority")
            item=dict(joint[k],id="lin.bal."+k,genealogy="gen.balanced",evidence=[*joint[k]["evidence"],"ev.g7"])
            doc["lineages"].append(item)
            claim["targets"].append(item["id"])
            claim["evidence"].append("ev.g7")
        else:
            require(k not in balanced.records and float(r["max_opposing_q1"])>0.5,"absent order reversal")
            claim["contrary"].append("ev.g7.order")
    restio(doc,citation,evidence,balanced)


def restio(doc,citation,evidence,balanced):
    citation(doc,"sokoloff15","Morphological diversity and evolution of Centrolepidaceae (Poales), a species-poor clade with diverse body plans and developmental patterns",
        "Dmitry D. Sokoloff et al.",2015,"10.3732/ajb.1400434","Am J Bot 102, 1219–1249, PMC7159468",
        "Facts and citations only. No images or character matrix reproduced.",
        ("形态性状的最大简约分析。","Maximum parsimony on morphological characters."),
        ("原研究三个属，取其中三个同名对象定性对照。","Three genera in the paper. Three names used for comparison."))
    citation(doc,"ena.restio","European Nucleotide Archive · five focal file reports","EMBL-EBI",2026,
        "https://www.ebi.ac.uk/ena/browser/view/ERR7599692","2026-12-26 · data/registry/restio.tsv",
        "EMBL-EBI terms of use. Factual metadata.",
        ("登记号逐个核验。","One metadata report per accession."),
        ("帚灯草科五个公开登记。","Five public registrations in Restionaceae."),"ena")
    left=("k4-s03019","k4-s03034","k4-s03036")
    right=("s26449","s07045","s28199")
    k=Index(rows(DATA/"kew4/kew4.tsv.gz"))
    z=Index(rows(GEN/"nuclear.tsv.gz"))
    register={r["sample"]:r["id"] for r in rows(DATA/"reference/registry4.tsv.gz")}
    target=[register[x] for x in left]
    a,b=observation(k,left),observation(z,right)
    require((a["state"],b["state"],observation(balanced,target)["state"])==("bc|a","ac|b","fan"),
            "Restionaceae comparison drift")
    evidence(doc,"ev.restio.ids","ena.restio","ERR7599692, ERR4179999, ERR7599604 · data/registry/restio.tsv",
        ("两个核树研究各端都能用同一组运行号对应。",
         "The same three registered run identifiers occur in the two nuclear studies."),
        "metadata",extraction="programmatic")
    for key,sid,tree,obj,where,state in (
        ("k","kew4","kew4",a,", ".join(left),"AG|F"),
        ("z","zenodo","nuclear",b,", ".join(right),"FG|A")):
        code="ev.restio."+key
        anchor="lin.restio."+key
        node=obj["pair_ancestor"]
        evidence(doc,code,sid,node+" · "+where,
            ("仅保留三个编号时为 "+state+"。","Restriction to the matching triple gives "+state+"."),
            extraction="programmatic")
        doc["lineages"].append(dict(id=anchor,genealogy="gen."+tree,anchor=node,
            label=pair("帚灯草科对照原枝 "+node,"Source branch "+node),
            scope=pair("原枝全部后代。","All original descendants."),evidence=[code]))
        for field in ("q1","pp1"):
            doc["metrics"].append(dict(id="restio."+key+"."+field,target=anchor,measure=field,
                axis="concordance" if field=="q1" else "topology",method=tree+" · ASTRAL · "+field,
                value=obj["original_support"][field],definition=pair("只对整条原枝有效。",
                "Applies to the original full branch."),evidence=[code]))
    evidence(doc,"ev.restio.m","sokoloff15","Morphological phylogenetic analysis and character matrix · PMC7159468",
        ("形态分析中 Aphelia 与 Centrolepis 成支，BS 86%。三种同名对象的投影为 FA|G。",
         "The morphology analysis groups Aphelia and Centrolepis with 86% bootstrap. Name-restricted pairing FA|G."),
        "interpretation")
    line="lin.restio.bal"
    doc["lineages"].append(dict(id=line,genealogy="gen.balanced",anchor=balanced.mrca(target),
        scope=pair("三端在 G7 上的共同祖先范围。","G7 MRCA of the three selected tips."),
        label=pair("帚灯草科未决位置","Unresolved positions within Restionaceae"),evidence=["ev.g7.order","ev.g7"]))
    data={"k":("AG|F","Kew"),"z":("FG|A","Zuntini"),"m":("FA|G","Sokoloff")}
    for key,(state,name) in data.items():
        h=dict(id="hyp.restio."+key,basis="synthesis",
            title=pair("帚灯草科 "+state+" · "+name,"Restionaceae "+state+" · "+name),
            claim=pair("F 为 Centrolepis fascicularis，A 为 Aphelia brizula，G 为 Gaimardia fitzgeraldii。"
                       "该来源对应 "+state+"。形态资料限名称层。",
                       "F = Centrolepis fascicularis, A = Aphelia brizula, G = Gaimardia fitzgeraldii. "
                       "This comparison gives "+state+". Morphology linked by names only."),
            prediction=pair("复查范围内预期保持这一配对。","The restricted pairing should persist in independent comparisons."),
            test=pair("核对同一材料上的核树，形态仅作背景。三种配对均未在全部来源复现。",
                      "Check shared nuclear materials and keep the morphology comparison separate. No unanimous pairing."),
            targets=[line]+(["lin.restio."+key] if key!="m" else []),
            alternatives=["hyp.restio."+x for x in data if x!=key],
            evidence=["ev.restio."+key]+(["ev.restio.ids"] if key!="m" else []))
        doc["hypotheses"].append(h)
