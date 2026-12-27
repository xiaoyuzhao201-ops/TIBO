"""Registered ecological questions on the constraints behind G8, with counterexamples."""
from itertools import product
from . import ROOT
from .catalog import pair
from .joint import frontiers, classes
from .systematics import check_file, tsv
from .systematics.common import Profile
from .systematics.focus_profile import FILE, FOCUS
from .systematics.tree import Index
from .validate import canonical, require

RUPPIA = "tbm014958"
LEFT = ("tbm014956","tbm014957")
RIGHT = ("tbm005315","tbm014187")


def add_joint(doc, citation, evidence):
    citation(doc,"joint26","Marine and submerged transitions on compatible nuclear supertrees","TIBO project",2026,
        "urn:tibo:marine.joint.1","1 · docs/research/58-joint.md","Local computations. Original data terms apply.",
        ("对每棵可行二叉树分别最优化转入和转出，保留所有并列解的计数组合。",
         "Parsimony spectra per admissible rooted binary tree, including ties."),
        ("泽泻目 576 条发表记录，按条件归并为 364 或 388 个单位。",
         "576 published Alismatales occurrences, 364 or 388 units depending on the crosswalk."),
        "tibo",("tibo.extent","matrix26","resolutions26"))
    evidence(doc,"ev.joint","joint26","data/ecology-joint/constraints.tsv.gz · joint-classes.tsv",
        ("受四棵核树约束。未编码的单位仍参与拓扑检验。每种条件单独求解，不赋树形概率。",
         "Four nuclear constraints including uncoded units. Separate solutions, no topology weighting."),
         extraction="programmatic")
    evidence(doc,"ev.joint.three","joint26","joint.direct · joint.main · joint.broad",
        ("根为非海草且等代价时，同材料、狭义全表和广义全表在所有解树上都允许三次转入。",
         "With a nonmarine root and equal costs, three gains are possible on every tree for direct, narrow and broad coding."),
        extraction="programmatic")
    evidence(doc,"ev.joint.four","joint26","joint-omissions.tsv · joint-triplets.tsv",
        ("狭义全表的四入解依赖川蔓藻编码和两批 Posidonia 相对川蔓藻的分组。",
         "A four-gain optimum depends on the Ruppia coding and the relative grouping of two Posidonia sets."),
        stance="challenge",extraction="programmatic")
    doc["lineages"].append(dict(id="lin.joint",genealogy="gen.extent",anchor=FOCUS,
        label=pair("泽泻目联合取样","Alismatales nuclear occurrence group"),evidence=["ev.g8","ev.joint"],
        scope=pair("301 条 Kew 记录及 275 条外部记录，未按学名合并。",
                   "301 Kew and 275 peer records. No merging by names.")))
    for name,field,scope in (("main","marine","all"),("direct","marine","direct"),
                             ("broad","marine_broad","all"),("screened","marine","screened"),
                             ("immersed","submerged","all"),("immersed.direct","submerged","direct")):
        immersed=field=="submerged"
        doc["reconstructions"].append(dict(id="joint."+name,method="joint_binary",extent="bounds.g7",anchor=FOCUS,
            matrices=["matrix.chen","matrix.nuclear","matrix.kew4"],field=field,scope=scope,
            file=FILE.relative_to(ROOT).as_posix(),digest=check_file(FILE),format="positive-restrictions-1",
            root=["other"],costs=[[0,1],[1,0]],trait="immersed.binary" if immersed else "marine.binary",
            states=["other","immersed" if immersed else "marine"],evidence=["ev.g8","ev.joint","ev.matrix"],
            assumptions=pair("保留四来源未撤去的正约束。仅分析二叉树。按单位合并一致状态，根固定为其他，等代价。",
                "Binary trees displaying retained nuclear constraints. Pool consistent codes per unit. Other root, equal costs.")))
    doc["hypotheses"].append(dict(id="hyp.joint.four",basis="model",
        title=pair("第四次转入能否跨编码和树形复现","Does a fourth gain persist across codings and trees?"),
        claim=pair("四次转入仅在部分条件下并列最优。","Four gains tie for optimality under only a subset of conditions."),
        targets=["lin.joint","joint.main","joint.direct","joint.broad"],
        evidence=["ev.joint","ev.joint.three"],contrary=["ev.joint.four"],
        prediction=pair("若第四次转入稳健，换用广义口径或改变未定分叉仍应保留四入最优解。",
                        "Robustness would require a four-gain optimum across the broader definition and alternative splits."),
        test=pair("逐一遮去 138 个单位的编码，另比较三种有根关系。该预测未通过。",
                  "Mask each of the 138 coded units and test three rooted resolutions. Prediction not met.")))


def check_result(result):
    expected = {"joint.main":{(2,2),(3,1),(4,0)}, "joint.direct":{(2,1),(3,0)},
                "joint.screened":{(2,1),(3,0)}, "joint.broad":{(2,1),(3,0)},
                "joint.immersed":{(3,1)}, "joint.immersed.direct":{(3,1)}}
    if result["model"] not in expected:
        return
    domain = expected[result["model"]]
    for key, r in result["settings"].items():
        options = [set(map(tuple,c["gains_losses"])) for c in r["classes"]]
        require(r["units"]==(388 if key.endswith("_exact") else 364) and set.union(*options)==domain and
                set.intersection(*options)==domain-{(4,0)}, "unexpected joint spectral class")


def _impose(profile, abc):
    x,y,z = abc
    require(len(set(abc))==3 and set(abc)<=profile.leaves, "triplet must identify three distinct units")
    test = Index(dict(id=k,parent=p,sample=s) for k,p,s in [
        ("root","",""),("pair","root",""),("left","pair",x),("right","pair",y),("third","root",z)])
    return Profile({**profile.trees, "additional":test})


def _spectrum(options):
    return " | ".join(f"{v}="+" ".join(f"{a}/{b}" for a,b in pairs) for v,_,pairs in options)


def diagnostics(cohort):
    # Baseline is the narrow all-record coding, root 0, equal transitions.
    omitted, probes, coded = [], [], []
    for mode,p in cohort.profiles.items():
        by = cohort.labels(mode,"marine","all")
        obs = {u:next(iter(v.values())) for u,v in by.items()}
        number = cohort.by_mode[mode]
        labels = {u:[] for u in p.leaves}
        for m,u in number.items():
            labels[u].append(m)
        for u in sorted(labels):
            coded.append(dict(mode=mode,unit=u,records=",".join(sorted(labels[u])),
                         coded_by=",".join(sorted(by.get(u,()))),state=obs.get(u,"")))
        baseline = classes(cohort.signatures(mode,"marine","all")[2])
        for u in sorted(obs):
            reset = classes(frontiers(p,{k:v for k,v in obs.items() if k!=u}))
            changed = reset!=baseline
            require(changed==(u==number[RUPPIA]), "unexpected sensitivity to one omitted unit")
            omitted.append(dict(mode=mode,unit=u,masked=",".join(sorted(by[u])),state=obs[u],
                           changed=int(changed),optimal=_spectrum(reset)))
        for a,b in product(LEFT,RIGHT):
            for x,y,z in ((a,b,RUPPIA),(a,RUPPIA,b),(b,RUPPIA,a)):
                contrast = _impose(p,[number[x],number[y],number[z]])
                kinds = classes(frontiers(contrast,obs))
                allowed = {(2,2),(3,1)} | ({(4,0)} if z==RUPPIA else set())
                require(len(kinds)==1 and kinds[0][0]==4 and set(kinds[0][2])==allowed,
                        "unexpected Posidonia contrast")
                probes.append(dict(mode=mode,left=x,right=y,outside=z,
                                   first=number[x],second=number[y],third=number[z],optimal=_spectrum(kinds)))
    require(len(omitted)==1104 and len(probes)==96, "incomplete joint checks")
    yield "joint-coding.tsv",tsv(coded)
    yield "joint-omissions.tsv",tsv(omitted)
    yield "joint-triplets.tsv",tsv(probes)
