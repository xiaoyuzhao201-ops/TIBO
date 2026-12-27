"""Conditional, registered reconstructions on the two new classification hypotheses."""
from itertools import product
from fractions import Fraction
from .catalog import pair
from .validate import require
from .systematics import DATA,rows
from .fieldwork import COLUMNS,SCOPES
from .refinement import infer


def add_resolutions(doc,citation,evidence):
    citation(doc,"resolutions26","Seagrass parsimony on binary refinements of the sampled nuclear trees",
        "TIBO project",2026,"urn:tibo:refinements.4","4 · docs/research/51-refinements.md + G9/G10",
        "Local research analysis. Upstream terms apply.",
        ("对每种二分细化分别求最简解。相同子问题按带标号的组合数合并。",
         "Parsimony per rooted binary refinement, aggregating equal subproblems with labelled multiplicities."),
        ("G5、G6、G7、G9、G10 上同一批 301 个泽泻目末端。","The same 301 Alismatales occurrences in G5, G6, G7, G9 and G10."),
        "tibo",("matrix26","tibo.ena","tibo.synthesis","tibo.balanced","tibo.locus","tibo.inferred"))
    evidence(doc,"ev.soft","resolutions26","tibo/refinement.py · binary_refinements",
        ("保留原分叉，允许未解子支内部的一切二分方式，每一种分别求最优。",
         "Keep original clusters and consider each binary refinement separately."),
        extraction="programmatic")
    evidence(doc,"ev.soft.three","resolutions26","soft.ena.direct, soft.synthesis.direct, soft.balanced.direct · classes",
        ("在三棵树的每个细化上，同材料标签均允许三次进入的最简解。",
         "Every refinement in each edition admits a three-gain optimum with direct labels."),
        extraction="programmatic")
    evidence(doc,"ev.soft.two","resolutions26","soft.ena.direct · k4-n00089 and G6 k4-n00091",
        ("G5 中三分之一的二分树形和 G6、G7 中的全部二分树形也有两次进入、一次退出的并列解。",
         "One third of G5 refinements and all G6 and G7 refinements also admit two gains with one loss."),
        stance="challenge",extraction="programmatic")
    index={r["id"]:r for r in doc["genealogies"]}
    for study,folder in (("ena","registry"),("synthesis","synthesis"),("balanced","balanced"),("locus","loci"),("inferred","inference")):
        g=index["gen."+study]
        branch={r["source"]:r["id"] for r in rows(DATA/folder/"hierarchy.tsv.gz")}
        mat="matrix."+study
        doc["matrices"].append(dict(id=mat,format="same-material-1",genealogy=g["id"],sourceMatrix="matrix.kew4",
            anchor=branch["i10-n00065" if study=="inferred" else "k4-n00063"],file=g["sampleFile"],digest=g["sampleDigest"],sampleCount=301,
            evidence=["ev.matrix",*g["evidence"]],assumptions=pair(
                "按登记表逐一重标同一批原始末端，没有新增性状观测。",
                "Bijective relabeling of the same occurrence set. No additional observations.")))
        for method,short in (("sankoff","fixed"),("binary_refinements","soft")):
            for field,scope,name in (("marine","all","main"),("marine","direct","direct"),
                    ("marine_broad","all","broad"),("marine_broad","direct","broad.direct"),
                    ("submerged","all","immersed"),("submerged","direct","immersed.direct")):
                immersed=field=="submerged"
                note=(("每个原有子支直接连到父节点。等代价，固定根为其他。",
                       "Direct child edges at all forks. Equal costs and root fixed to other.") if short=="fixed" else
                      ("逐棵二分细化，等代价，固定根为其他。树形数不提供历史概率。",
                       "All binary resolutions, equal costs and root fixed to other. No probability model for trees."))
                doc["reconstructions"].append(dict(id=".".join((short,study,name)),matrix=mat,
                    method=method,field=field,scope=scope,costs=[[0,1],[1,0]],root=["other"],
                    trait="immersed.binary" if immersed else "marine.binary",
                    states=["other","immersed" if immersed else "marine"],
                    evidence=["ev.soft","ev.matrix",*g["evidence"]],assumptions=pair(*note)))
        doc["lineages"].append(dict(id="lin.soft."+study,genealogy=g["id"],anchor=branch["i10-n00092" if study=="inferred" else "k4-n00089"],
            evidence=["ev.soft"],label=pair("影响进入次数的 25 端取样支","25-tip group affecting gain counts"),
            scope=pair("限定到同一批 25 份 Kew 材料。","Restricted to the same 25 Kew tips.")))
    doc["hypotheses"].append(dict(id="hyp.soft",basis="model",
        title=pair("三次进入是否为唯一最优解释","Are three entries uniquely optimal?"),
        claim=pair("三次进入始终可行。唯一性在容许的多种树形下不成立。",
                   "Three gains always remain possible. Uniqueness fails across admissible topologies."),
        targets=["lin.soft.ena","lin.soft.synthesis","lin.soft.balanced","soft.ena.direct","soft.synthesis.direct","soft.balanced.direct"],
        evidence=["ev.soft.three"],contrary=["ev.soft.two"],
        prediction=pair("若唯一性成立，每种树形的全部同代价方案都应只有三次进入。",
                        "Uniqueness requires exactly three gains in every optimum of every tree."),
        test=pair("根设非海草，仅用同材料记录，穷尽有标号、无左右次序的二分细化。",
                  "Use a non-seagrass root and direct labels. Examine every unordered labelled binary refinement.")))


def grid(matrices):
    """All registered source scopes. Report exact multiplicities, not normalized weights."""
    for key,matrix in matrices.items():
        for field,scope,start,(gain,loss) in product(COLUMNS,SCOPES,(0,None,1),((1,1),(2,1),(1,2))):
            cost=((0,gain),(loss,0))
            root="free" if start is None else start
            data=matrix.coding(field,scope,(0,1))
            ans=infer(matrix.children,matrix.root,data,cost,(0,1) if start is None else (start,))
            fixed=matrix.infer(field,scope,(0,1),cost,root=start)
            for case in ans["classes"]:
                yield dict(matrix=key,field=field,scope=scope,root=root,gain=gain,loss=loss,coded=len(data),
                    positive=ans["positive"],unknown=ans["unknown"],unresolved=ans["forks"],
                    total_trees=ans["topologies"],trees=case["topologies"],
                    fraction=str(Fraction(int(case["topologies"]),int(ans["topologies"]))),
                    root_states=",".join(map(str,case["root_states"])),minimum=case["cost"],
                    pairs=" ".join(f"{x}/{y}" for x,y in case["gains_losses"]),
                    fixed_minimum=fixed["cost"],fixed_pairs=" ".join(f"{r['gains']}/{r['losses']}" for r in fixed["spectrum"]))


def verify_classes(models):
    from fractions import Fraction
    for study in ("ena","synthesis","balanced","locus","inferred"):
        for tag in ("direct","main"):
            r=models[f"soft.{study}.{tag}"]
            classes=r["classes"]
            total=int(r["topologies"])
            pairs={(2,1),(3,0)} if tag=="direct" else {(2,2),(3,1),(4,0)}
            expanded=0
            require(sum(int(row["topologies"]) for row in classes)==total,"unexpected topology total")
            for row in classes:
                value={tuple(x) for x in row["gains_losses"]}
                require(value in (pairs,{xy for xy in pairs if xy[0]>2}),"changed marine spectrum")
                if value==pairs:
                    expanded+=int(row["topologies"])
            require(Fraction(expanded,total)==(Fraction(1,3) if study in ("ena","locus","inferred") else 1),"changed soft-tree result")
