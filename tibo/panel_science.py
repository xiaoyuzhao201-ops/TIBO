"""TEL bindings for quartet evidence with explicit unresolved topologies."""
from . import ROOT
from .catalog import pair
from .locus_science import PATHS,metric_value
from .systematics import DATA,GEN,rows,check_file,ensure
from .systematics.panels import PANELS,PAIR,INDUCED,path

FOCUS={
    "nuclear":("z24-6c53cecea0213cdd","z24-e7afdae883163d43","z24-357e7fc6f7e07fda",
               "z24-e833955b10b93f29","z24-b73b448249d9b170","z24-2719f2d22ec6633a",
               "z24-8153b365ae4e192e","z24-8dd6b9f3223d97f7","z24-f6a054f39277e515"),
    "chen":("c22-node-01-88","c22-node-01-63","c22-node-12-13",
            "c22-node-36-43","c22-node-39-41","c22-node-64-88","c22-node-89-91"),
    "onekp":("1kp-node-b802ce3fbe5a312d","1kp-node-99eb9fa417092187","1kp-node-a5cebd381b6e8591",
             "1kp-node-88f8d70ac52cbde4","1kp-node-9bdf4f9cdb322a67","1kp-node-13412fc04fa36bdb"),
}
NOTES={
    "z24raw":("353 棵全球初始核树，保存归档原有的多分叉。",
              "353 initial global trees, retaining the original polytomies."),
    "z24cut":("TreeShrink 输入树，原样保留已收缩分叉。同批位点的处理对照。",
              "Contracted TreeShrink inputs. A paired treatment at the same loci."),
    "z24retained":("初始树限制到作者最终保留的末端。对照计算，并非作者另做的估计。",
                  "Control derived by restricting the initial trees to the final sampled tips at each locus."),
    "z24":("作者输出的 353 棵核树。仅这套处理用于对照已发表的 ASTRAL 注记。",
           "353 archived outputs. Only this stage is compared with the published ASTRAL annotations as its input."),
    "chen":("未折叠的 1,005 棵核基因树，保留四个外侧样本。",
            "1,005 uncontracted nuclear gene trees with four external labels retained."),
    "chen50":("同一批树去掉 BS 不高于 50 的内枝，不为多分叉补边。仅检验阈值敏感性。",
              "Same trees after removing splits at BS ≤ 50. No imposed resolutions. Sensitivity analysis only."),
    "onekp":("作者 Best.33.FAA.tre，按原文件保留多分叉。核查发现标记 33 的枝保留。",
             "Author file Best.33.FAA.tre with polytomies and edges marked 33 retained as archived."),
    "onekpraw":("同一批 Best.FAA.tre 中未折叠的树。与发表分析的折叠输入比较。",
                "Matched uncontracted Best.FAA.tre as a sensitivity comparison with the published input."),
}
DEFINITIONS={
    "gCF":("四侧齐全的树中完整显示 AB|CD 的百分数。全未解仍在分母中。",
           "Percent of four-side-covered trees displaying AB|CD completely. Stars remain in the denominator."),
    "qU":("逐基因平均的未解四元组比例。缺任意一侧的树不入分母。",
          "Equal-gene mean unresolved fraction among trees with all four sides."),
}
for i,term in enumerate(("AB|CD","AC|BD","BC|AD"),1):
    DEFINITIONS["q"+str(i)]=(f"四侧齐全时逐基因平均的 {term} 比例，保留未解。",
                            f"Equal-gene mean fraction for {term}, retaining unresolved quartets.")


def archived():
    labels={r["id"]:r["LPP"] for r in rows(path("chen")/"astral.tsv")}
    original=list(rows(GEN/"chen.tsv.gz"))
    ensure(len(original)==len(labels)==181 and all(r["id"] in labels for r in original),
           "unmatched Chen ASTRAL branches")
    for row in original:
        yield {**row,"LPP":labels[row["id"]],"support_basis":"archive" if labels[row["id"]] else ""}


def add_panels(doc,citation,evidence):
    citation(doc,"kp19.trees","OneKP capstone gene trees, amino-acid analyses",
        "One Thousand Plant Transcriptomes Initiative",2019,"10.25739/8m7t-4e85",
        "CyVerse · Best.33.FAA.tre and Best.FAA.tre · 2019 release",
        "ODC PDDL, CyVerse DataCite record. Numeric topology extraction.",
        ("按原行号及样本全码取未折叠与折叠后的无根树。","Paired unrooted trees identified by line and full tip codes."),
        ("410 对树，1,178 个标签。","410 pairs of trees, 1,178 labels."),"onekp",("kp19",))
    citation(doc,"tibo.poly","TIBO four-way local quartet census","TIBO project, computational analysis",
        2026,"urn:tibo:local-quartets-2","local-quartets-2 · 2026-12-26",
        "Source terms retained. Chen et al. CC BY 4.0 and OneKP CyVerse PDDL.",
        ("无根三叶中点计算三种分法和未解，对折叠前后逐格检查。",
         "Unrooted triple medians, three resolutions and unresolved, checked before and after contraction."),
        ("Chen 的 89 条内枝与 OneKP 的 690 条内枝。","89 Chen edges and 690 OneKP edges."),
        "tibo",("figshare","kp19.trees","minh20"))
    evidence(doc,"ev.chen.files","figshare","31388767 · MO_1005genes_trees · data/chen-loci/manifest.tsv",
        ("1,005 个文件逐一对应，四个外侧样本的出现频率不同。",
         "1,005 archives matched by file. Coverage differs across the four external samples."),
        basis="metadata",stance="context",extraction="programmatic")
    evidence(doc,"ev.chen.lpp","figshare","31388767 · MO_1005genes_astral_speciestree · data/chen-loci/astral.tsv",
        ("内群后代集合一致。36–43 和 39–41 两枝的归档值与早期读图不同。",
         "Identical ingroup clades. Archived LPP differs from earlier figure readings at 36–43 and 39–41."),
        basis="observation",extraction="programmatic")
    evidence(doc,"ev.chen.cut","chen","Methods, PhyParts · BS ≤ 50%",
        ("本地对照采用文献阈值。无根计数不等于原研究的定根冲突统计。",
         "Published threshold used as a control. Our unrooted counts differ in definition from rooted conflict analyses."),
        basis="interpretation",stance="context")
    evidence(doc,"ev.onekp.files","kp19.trees","alignments_and_trees/genetrees · Best.33.FAA.tre / Best.FAA.tre",
        ("编号使用原始行序。两套树为相同的 410 个家族，不重复计票。",
         "Original line indices. Both files represent the same 410 families and do not replicate each other."),
        basis="metadata",stance="context",extraction="programmatic")
    evidence(doc,"ev.poly","tibo.poly","tools/polytomy.cpp · tools/score_panels.py · tools/check_polytomy.py",
        ("未解留在分母，缺任一侧单列。按完全分割、各基因内比例和实例总数分别统计。",
         "Unresolved retained and missing sides separate. Full splits, within-gene fractions and pooled instances distinguished."),
        extraction="programmatic")
    citation(doc,"zenodo.analyses","Phylogenomics and the rise of the angiosperms · Analyses.zip",
        "Alexandre Rizzo Zuntini & Tom Carruthers",2024,"10.5281/zenodo.10778207",
        "Zenodo 10778207 v1 · Analyses.zip · global_analysis.tar.gz",
        "CC BY 4.0 · https://creativecommons.org/licenses/by/4.0/",
        ("按归档路径抽取无根树与处理记录，只保留数字拓扑。",
         "Unrooted gene tree records by archive path. Extracted numeric topologies."),
        ("353 个核位点的三套原始文件。","Three stages of source files for 353 nuclear loci."),
        "paftol",("zuntini",))
    citation(doc,"sayyari16","Fast Coalescent-Based Computation of Local Branch Support from Quartet Frequencies",
        "Erfan Sayyari & Siavash Mirarab",2016,"10.1093/molbev/msw079",
        "Molecular Biology and Evolution · 2016","Methods reference only.",
        ("依据四元组频率推导局部后验支持。","Local posterior support from quartet frequencies."),
        ("复算作者注记所用的模型。","Model for verification of the source annotations."),"astral")
    citation(doc,"tibo.z24","Within-locus topology treatments and cross-study specimen comparisons",
        "TIBO project, computational analysis",2026,"urn:tibo:z24-panels.1",
        "Numeric reanalysis of archived unrooted trees · 2026-12-26",
        "Author data CC BY 4.0. Derived topology counts. Source terms retained.",
        ("按原位点逐对检查收缩、删叶和计数，区分有观测未解与缺样。",
         "Paired per-locus checks of contraction, pruning and quartet counts, retaining unresolved observations."),
        ("9,512 个被子植物末端和 12 个外群记录。","9,512 ingroup samples and 12 external records."),
        "tibo",("zenodo","zenodo.analyses","kew4.gene","tibo.poly","mirarab14","sayyari16"))
    evidence(doc,"ev.nuclear.files","zenodo.analyses",
        "Analyses.zip · 3_global_analysis/global_analysis.tar.gz · 06_gene_trees and 07_treeshrink/genes",
        ("按 g 编号连接 353 组作者无根树，保留外侧 12 份材料。",
         "353 paired series by original g identifiers with 12 external records."),
        basis="metadata",extraction="programmatic")
    evidence(doc,"ev.z24.counts","tibo.z24",
        "tools/score_panels.py · tools/restrict_loci.py · tools/recheck_z24.py",
        ("每个基因分别核对叶集、收缩、诱导关系及整数四元组分母。",
         "Leaf sets, contractions, induced splits and integer quartet denominators checked per gene."),
        extraction="programmatic")
    evidence(doc,"ev.z24.recheck","tibo.z24","data/z24-audit/audit.tsv · tools/recheck_z24.py",
        ("9,511 项的四元组总量与原树一致，频率、有效基因数、局部后验和枝长最大绝对误差均小于 2×10⁻¹²。",
         "9,511 matching combinatorial sizes. Frequencies, effective counts, local posterior and length within 2e-12."),
        extraction="programmatic")
    evidence(doc,"ev.tip.versions","tibo.z24","data/transfer/ · tools/transfer_tips.py · docs/research/117–119",
        ("逐目标对读两个版本的同号位点。全登记、排除重叠的控制及同接受名三种比较仅作敏感性诊断，不参与分组。",
         "Matched-locus contrasts per target on linked, disjoint control and name-only rosters. "
         "Sensitivity diagnostics only. Excluded from inference."),
        basis="computation",stance="context",extraction="programmatic")
    evidence(doc,"ev.tip.substitutions","tibo.z24","data/transfer/substitutions · tools/study_links.py · docs/research/122",
        ("逐位点固定一端和共同参照，对照登记连接与接受名替换。十个对照涉及九对登记，不用于合并单位或更改树。",
         "Ten paired contrasts on nine links, using one fixed terminal and identical reference sets at each locus. "
         "Excluded from classification and identity decisions."),basis="computation",stance="context",extraction="programmatic")
    from .inference_science import resource
    linked=DATA/"transfer/substitutions"
    doc["evidence"][-1]["records"]=[dict(**resource(linked/(panel+".tsv")),column="status",equals="observed",
             rows=sum(r["status"]=="observed" for r in rows(linked/(panel+".tsv"))))
             for panel in ("z24","z24raw","z24cut","z24retained")]
    evidence(doc,"ev.z24.paired","tibo.z24","tools/paired_loci.py · data/paired-loci · tools/poly_agreement.cpp",
        ("按完整材料标识和位点编号核对 Kew 与 Z24 共有叶上的无根四元组。共享输入仅计作版本对照。",
         "Shared specimen keys and numbered loci, comparing induced unrooted quartets. Dependent releases."),
        basis="computation",stance="context",extraction="programmatic")
    anchors={(r["genealogy"],r["anchor"]):r["id"] for r in doc["lineages"] if "anchor" in r}
    for panel in ("chen","chen50","onekpraw","onekp","z24raw","z24cut","z24retained","z24"):
        _,name,_,external,n=PANELS[panel]
        ref="gen."+name
        eid="loci."+panel
        ev=["ev."+name,"ev."+name+".files","ev.gcf","ev.poly"]
        if name=="nuclear":
            ev.append("ev.z24.counts")
        if panel=="z24":
            ev.append("ev.z24.recheck")
        if panel=="chen50":
            ev.append("ev.chen.cut")
        files={k:dict(file=(path(panel)/v).relative_to(ROOT).as_posix(),digest=check_file(path(panel)/v))
               for k,v in PATHS.items()}
        e=dict(id=eid,reference=ref,format="local-quartets-2",externalCount=external,locusCount=n,
               files=files,evidence=ev,assumptions=pair(*NOTES[panel]))
        if panel in PAIR:
            e["contractionOf"]="loci."+PAIR[panel]
        if panel in INDUCED:
            e["inducedFrom"]="loci."+INDUCED[panel]
        doc["ensembles"].append(e)
        focus=set(FOCUS[name])
        for r in rows(path(panel)/PATHS["evidence"]):
            node=r["node"]
            if node not in focus:
                continue
            focus.remove(node)
            if (ref,node) not in anchors:
                key=anchors[ref,node]="lin."+node
                doc["lineages"].append(dict(id=key,genealogy=ref,anchor=node,
                    label=pair("核树原枝 "+node,"Nuclear tree edge "+node),
                    scope=pair("仅限所列参考树上的材料。","Samples on this reference only."),
                    evidence=["ev."+name]))
            for code,definition in DEFINITIONS.items():
                doc["metrics"].append(dict(id=eid+"."+node+"."+code.lower(),target=anchors[ref,node],
                    axis="concordance",measure=code,ensemble=eid,value=metric_value(r,code),
                    method="local-quartets-2",definition=pair(*definition),evidence=ev))
        ensure(not focus,"missing focus node")
    for original,archive in zip(rows(GEN/"chen.tsv.gz"),archived(),strict=True):
        if original["LPP"]==archive["LPP"]:
            continue
        k=archive["id"]
        for tag,r,source,title in (("figure",original,"ev.chen",("图中初次识读","First figure reading")),
                                    ("archive",archive,"ev.chen.lpp",("归档 ASTRAL 树","Archived ASTRAL tree"))):
            doc["metrics"].append(dict(id="lpp."+tag+"."+k,target=anchors["gen.chen",k],
                axis="topology",measure="LPP",value=float(r["LPP"]) if r["LPP"] else None,
                method=tag,definition=pair(*title),evidence=[source]))
