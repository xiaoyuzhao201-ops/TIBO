"""Assemble the current science release. The historical atlas remains independently readable."""
from pathlib import Path
from collections import defaultdict
from . import ROOT, VERSION, MODERN
from .catalog import assemble as historical, pair
from .schema import EXTENDED, collections_for
from .systematics import DATA, GEN, rows, check_file
from .systematics.tree import Index
from .extended import run_model
from .validate import read, validate, require
from .graph import Tree

RELEASE="r20261227.21"


def upgrade(doc,release):
    """Add structure without silently inventing domain semantics or coordinates."""
    from copy import deepcopy
    out=deepcopy(validate(doc))
    require(doc["tel"]!=VERSION and doc["release"]!=release,"upgrade requires a legacy document and new release ID")
    out.update(tel=VERSION,release=release)
    for k in collections_for(VERSION):
        out.setdefault(k,[])
    if doc["tel"] in MODERN:
        return validate(out)
    by=defaultdict(list)
    for obs in out["observations"]:
        by[obs["trait"]].append(obs)
    for k,records in by.items():
        out["traits"].append(dict(id=k,label=pair(k,k),domain=sorted({x["value"] for x in records}),
            definition=pair("旧版代码的已用值，测量语义待复核。","Legacy codes in use. Measurement semantics need review."),
            evidence=sorted({ev for x in records for ev in x["evidence"]})))
    return out


def citation(doc,id,title,authors,year,doi,version,license,method,scope,group=None,depends=()):
    obj=dict(id=id,title=title,authors=authors,year=year,locator=doi,
             url=doi if doi.startswith(("https://","urn:tibo:")) else "https://doi.org/"+doi,
             version=version,license=license,method=pair(*method),scope=pair(*scope),group=group or id)
    if depends:
        obj["dependsOn"]=list(depends)
    doc["sources"].append(obj)


def evidence(doc,id,sid,where,note,basis="computation",stance="support",extraction="manual"):
    doc["evidence"].append(dict(id=id,source=sid,where=where,note=pair(*note),basis=basis,
                               stance=stance,extraction=extraction,review="ai-checked"))


def genealogies(doc):
    citation(doc,"li21","Plastid phylogenomic insights into relationships of all flowering plant families",
             "Hong-Tao Li et al.",2021,"10.1186/s12915-021-01166-2","BMC Biology 19, 232, PMC8555322.1",
             "CC BY 4.0, data subject to stated CC0 terms",
             ("质体系统树，补图 S4 线条及支持值与表 S1 逐项联接。","Published plastome tree. Figure S4 linked to Table S1."),
             ("4,782 份种子植物材料中的 4,617 份被子植物材料。","4,617 angiosperms from 4,782 seed-plant samples."))
    citation(doc,"kp19","One thousand plant transcriptomes and the phylogenomics of green plants",
             "One Thousand Plant Transcriptomes Initiative",2019,"10.1038/s41586-019-1693-2",
             "Nature 574, 679–685, CyVerse 10.25739/8m7t-4e85","ODC PDDL (CyVerse), CC BY 4.0 (paper)",
             ("410 个核基因家族的 ASTRAL 主树。","ASTRAL main tree from 410 nuclear gene families."),
             ("1,178 末端中取 692 份被子植物，存在样本复用。","692 angiosperms of 1,178 total tips. Reuse possible."),"onekp")
    citation(doc,"tibo26","TIBO sampled clades and conditional projections","TIBO project, computational analysis",2026,
             "urn:tibo:g20261226.1","g20261226.1, local derivative, methods in docs/taxonomy",
             "Source terms retained. Local non-commercial research only pending review.",
             ("原始核树上按 q1 和共同取样的拓扑相容性收缩。","Collapse nuclear edges using q1 and topology on shared tips."),
             ("四项已发表研究。仅统计取样后代集合。","Sampled descendants in four published studies."),
             "tibo",("zenodo","li21","kp19","chen"))
    for p in doc["sources"]:
        if p["id"]=="zuntini":
            p["dependsOn"]=["kp19"]
        if p["id"]=="zenodo":
            p["scope"]=pair("全局核树被子植物样本及衍生切片。","Global nuclear angiosperm tree and subsets.")
    evidence(doc,"ev.nuclear","zenodo","Trees/2_global_tree_original_label.tre, Suppl. Tab. 1",
             ("按分割重定根，保留原始四元组与分支参数。","Rerooted by split, retaining original quartet annotations."),
             extraction="programmatic")
    evidence(doc,"ev.plastid","li21","Additional files 1 and 5, Table S1 and Fig. S4",
             ("质体样本树，含长枝敏感性筛选。","Plastid tree with problematic lineages excluded."),
             extraction="programmatic")
    evidence(doc,"ev.tc","li21","Fig. S4, p. 3, p21-00389",
             ("岩菖蒲科与核心泽泻类群成支，31 份样本，BP 60%。","Tofieldiaceae plus core alismatids, 31 tips, BP 60%."))
    evidence(doc,"ev.chen","chen","Fig. 2 ASTRAL topology, Fig. 1 support, Table S1",
             ("保留 91 个泽泻目末端，包括重复物种。","91 Alismatales tips, including repeated species."),extraction="programmatic")
    evidence(doc,"ev.onekp","kp19","Fig. 2, Suppl. Fig. 1, CyVerse ASTRAL-33%-FAA",
             ("主核树。70 个直接复用的样本码不独立计票。","Main nuclear tree. 70 reused codes are not independent votes."),
             extraction="programmatic")
    evidence(doc,"ev.working","tibo26","tibo/systematics/classify.py, g20261226.1",
             ("按预设条件计算工作分类。","Working classification conditional on the declared rules."),extraction="programmatic")
    sources=[
        ("nuclear","nuclear","全球核基因树","Nuclear sample tree","nuclear_samples"),
        ("plastid","plastid","全球质体树","Plastid sample tree","plastid_samples"),
        ("chen","nuclear","泽泻目核基因树","Alismatales ASTRAL tree","chen_samples"),
        ("onekp","nuclear","OneKP 核基因树","OneKP nuclear tree","onekp_samples"),
        ("primary","derived","TIBO 工作分类","TIBO working classification","primary_material")]
    for k,scope,zh,en,meta in sources:
        tree=GEN/(k+".tsv.gz")
        sample=GEN/(meta+".tsv.gz")
        derived=k=="primary"
        row=dict(id="gen."+k,evidence=["ev.working" if derived else "ev."+k],
            title=pair(zh,en),scope=scope,treeFile=tree.relative_to(ROOT).as_posix(),
            sampleFile=sample.relative_to(ROOT).as_posix(),treeDigest=check_file(tree),sampleDigest=check_file(sample),
            sampleCount=sum(1 for _ in rows(sample)),nodeCount=sum(1 for _ in rows(tree)),
            interpretation=pair("原始取样级拓扑，仅保留被子植物。" if not derived else "多分叉保留未定关系。",
                                "Published topology pruned to angiosperms." if not derived else "Polytomies retain uncertainty."))
        if derived:
            row["uses"]=["gen."+p[0] for p in sources[:-1]]
        if k=="nuclear":
            row.update(timeFile="data/genetic/nuclear_ages.tsv.gz",timeDigest=check_file(GEN/"nuclear_ages.tsv.gz"))
            row["evidence"].append("pa.time")
        doc["genealogies"].append(row)
    for key,genealogy,anchor,ev,title in [
        ("lin.ac","nuclear","z24-e7afdae883163d43","ev.nuclear",("天南星科与核心类群","Araceae and core alismatids")),
        ("lin.tc","plastid","p21-00389","ev.tc",("岩菖蒲科与核心类群","Tofieldiaceae and core alismatids")),
        ("lin.ast","nuclear","z24-e088645957383172","ev.nuclear",("菊科非早分支的取样子树","Sampled non-barnadesioid Asteraceae"))]:
        doc["lineages"].append(dict(id=key,label=pair(*title),evidence=[ev],genealogy="gen."+genealogy,anchor=anchor,
              scope=pair("只指此研究实际取样的后代。","Scoped to sampled descendants in this study.")))
    for h,key,targets,ev,claim,contrary in [
        ("h0","AC",["h0","lin.ac","gen.chen"],["ev.nuclear","chen.h0"],
         ("天南星科与核心类群成支。","Araceae sister to the core."),["chen.au"]),
        ("h1","AT",["h1"],["chen.h1","chen.network"],
         ("网络的主要继承路径显示天南星科与岩菖蒲科成支。","The dominant network path pairs Araceae and Tofieldiaceae."),["chen.au"]),
        ("h2","TC",["h2","lin.tc"],["ev.tc","chen.h2"],
         ("质体树中岩菖蒲科与核心类群成支。","The plastid tree pairs Tofieldiaceae and the core."),["chen.au"])]:
        doc["hypotheses"].append(dict(id="hyp."+h,title=pair("泽泻目 "+h.upper(),"Alismatales "+h.upper()),
                targets=targets,evidence=ev,contrary=contrary,basis="synthesis",claim=pair(*claim),
                prediction=pair("同一取样范围应出现 "+key+" 这条分支。","The "+key+" clade is expected on matched tips."),
                test=pair("限制到共有物种后复查，网络与主继承路径分开。","Compare restricted tips and retain the full network separately."),
                alternatives=["hyp."+a for a in ("h0","h1","h2") if a!=h]))


def trait_states(doc):
    by={r["id"]:r for r in doc["traits"]}
    for k,t in by.items():
        t["label"]=pair({"habitat":"生活环境","ethylene":"乙烯相关系统"}.get(k,k.upper()),k.upper())
        if k=="habitat":
            t["definition"]=pair("论文样本的生活环境，other 仅作非海洋二元重编码。",
                                  "Habitat label. Other is an analysis-only non-marine state.")
            t["domain"].append("other")
        else:
            t["definition"]=pair("论文报告的检出或缺失状态，不能外推为首次丢失事件。",
                                  "Published detection or absence call, without ancestral polarization.")
            if "unavailable" in t["domain"]:
                t["missing"]=["unavailable"]
    for o in doc["observations"]:
        if o["trait"] not in by:
            continue
        missing=o["value"] in by[o["trait"]].get("missing",())
        doc["states"].append(dict(id="state."+o["id"],subject=o["taxon"],trait=o["trait"],
          value={"type":"unknown"} if missing else {"type":"literal","value":o["value"]},
          status="unknown" if missing else "observed",observations=[o["id"]],evidence=o["evidence"],
          note=pair("保留论文原始判定层级。","Published call only. No historical loss inferred.")))
    for t in ("ma07","ma10"):
        tips=set(Tree(doc,t).tips)
        obs=[o["id"] for o in doc["observations"] if o["trait"]=="habitat" and o["taxon"] in tips]
        key="model."+t
        ev=["ma.habitat","ma.fig2"]
        doc["reconstructions"].append(dict(id=key,tree=t,trait="habitat",states=["other","marine"],
            method="sankoff",root=["other"],costs=[[0,1],[1,0]],observations=obs,
            code={s:["marine" if s=="marine" else "other"] for s in ("fresh","floating","marine","submerged")},
            assumptions=pair("固定非海洋根、等代价、二元标签。条件最简解，不是后验。",
                             "Non-marine root, equal costs, binary coding. Conditional optima."),evidence=ev))
        res=run_model(doc,key)
        for n in doc["nodes"]:
            if n["tree"]==t and "taxon" not in n:
                doc["states"].append(dict(id="inferred."+n["id"],subject=n["id"],trait="habitat",
                    value={"type":"candidates","values":res["nodes"][n["id"]]},status="reconstructed",
                    reconstruction=key,evidence=ev,note=pair("全部全局最优解中的边缘候选，不能任意组合。",
                                                            "Marginal set over global optima. Choices are coupled.")))


def markers(doc):
    rice=read(DATA/"marker.json")
    inv=read(DATA/"inversion.json")
    publications={x["id"]:x for x in inv["sources"]}
    for x,uses,scope in [
        (rice["sources"][0],("发表的水稻质体比较。","Published rice plastome comparison."),
         ("三份材料的大宗质体型。","Major plastome states of three materials.")),
        (publications["kim2005"],("比较质体排列及原文的历史解释。","Published plastid arrangements and interpretation."),
         ("原表 56 行，不含萼角花科。","56 original rows, excluding Calyceraceae.")),
        (publications["pascual2021"],("质体排列比较。","Plastome structure comparison."),
         ("本项目只引用原文的一种外群。","One outgroup from the original paper used here."))]:
        citation(doc,x["id"],x["title"],", ".join(x["authors"]),x["year"],x["doi"],x["version"],x["license"],uses,scope)
    citation(doc,"gbinfo","GenBank nucleotide record summaries","NCBI",2016,
            "https://www.ncbi.nlm.nih.gov/nuccore/AY865171.1","ESummary 2016-07-26, accession versions per reference",
            "Metadata only, individual record terms unconfirmed",
            ("只核记录编号、版本和长度元数据。","Identifiers, versions and lengths only."),
            ("AY522329.1–AY522331.1 和 AY865171.1。","AY522329.1–AY522331.1 and AY865171.1."),
            "ncbi",("kim2005","tang2004"))
    evidence(doc,"tang.gap","tang2004",rice["observation"]["locator"],
             ("93-11 在局部比对中相对两份长型材料短 69 bp。","93-11 is shorter by 69 bp in the local alignment."),"observation")
    evidence(doc,"tang.link","tang2004",rice["interpretation"]["locator"],
             ("原文将两个位点作一个连锁质体单倍型讨论。","The authors discuss linked plastid markers together."),"interpretation")
    evidence(doc,"gb.rice","gbinfo",rice["sources"][1]["url"],
             ("三份质体记录的长度及版本。","Length and version metadata of the three records."),"metadata")
    evidence(doc,"gb.lettuce","gbinfo","AY865171.1 NCBI ESummary UID 61992015",
             ("记录摘要长 28,722 bp，论文为 28,702 bp。","28,722 bp in the record, 28,702 bp in the paper."),"metadata")
    evidence(doc,"kim.pair","kim2005",inv["observation"]["locator"],
             ("菊科其中 44 行具有双倒位，另 5 行及 7 行外群均未见。","Both inversions in 44 rows, absent in five early-diverging and seven outgroup rows."),"observation")
    evidence(doc,"kim.map","kim2005",inv["architecture"]["locator"],
             ("两个嵌套倒位，图注与正文对锚点的叙述有差异。","Two nested inversions. Anchor descriptions differ."),"interpretation")
    evidence(doc,"kim.origin","kim2005",inv["interpretation"]["locator"],
             ("作者假说为同一支系起源，先后关系未确定。","The proposed origin is on one lineage. Order remains open."),"interpretation")
    evidence(doc,"kim.out","pascual2021",inv["later_comparison"]["locator"],
             ("Nastanthus patagonicus 未见双倒位，核树无同名样本。","No double inversion in Nastanthus patagonicus. No same-name nuclear tip."),"observation")
    evidence(doc,"kim.compare","tibo26","data/inversion.json comparison and Suppl. Tab. 1",
             ("13 个同名关联，标本同一性未证实。","13 same-name matches. Voucher identity untested."),extraction="programmatic")
    doc["taxa"].extend([
        dict(id="rice",rank="species",latin="Oryza sativa",label=pair("水稻","Rice"),aliases=[],evidence=["tang.gap"]),
        dict(id="ast.sample",rank="clade",latin="Sampled non-barnadesioid Asteraceae",
             label=pair("菊科除 Barnadesioideae 的取样组","Sampled non-barnadesioid Asteraceae"),aliases=[],
             evidence=["kim.pair","kim.origin"])])
    doc["traits"].append(dict(id="rice.gap",label=pair("质体局部长短型","Local plastid state"),
        definition=pair("仅指 D-69，不能解释为全质体组长度差。","D-69 only, not the total plastome length difference."),
        domain=["short","long"],evidence=["tang.gap"]))
    refs,obs=[],[]
    for n,s in enumerate(rice["samples"],1):
        rid,unit,oid=f"rice.ref{n}",f"rice.unit{n}",f"rice.obs{n}"
        acc,version=s["accession_version"].split(".")
        refs.append(rid)
        obs.append(oid)
        doc["references"].append(dict(id=rid,alphabet="DNA",length=s["length_bp"],accession=acc,
            version=version,evidence=["gb.rice","tang.gap"]))
        doc["organisms"].append(dict(id=unit,taxon="rice",kind="sample",label=s["label"],
            references=[rid],evidence=["tang.gap","gb.rice"]))
        doc["observations"].append(dict(id=oid,material=unit,taxon="rice",trait="rice.gap",value=s["state"],
            evidence=["tang.gap"],note=pair("原文图 2a 第 "+str(n)+" 行。","Figure 2a, row "+str(n)+".")))
        doc["states"].append(dict(id=f"rice.state{n}",subject=unit,trait="rice.gap",status="observed",
            value=dict(type="literal",value=s["state"]),observations=[oid],evidence=["tang.gap"],
            note=pair("对应这一材料的局部观测。","Local observation for this material.")))
    doc["structures"].append(dict(id="d69",kind="indel",meaning="observed",direction="relative",references=refs,
        reportedPoint=dict(reference=refs[0],position=8554,origin="unknown",anchor="unknown"),
        size=dict(unit="bp",value=69,precision="reported"),stateBefore={"type":"unknown"},stateAfter={"type":"unknown"},
        observations=obs,evidence=["tang.gap","tang.link"],
        context=pair("93-11 为相对短型。",rice["observation"]["relative_state"]),
        uncertainty=pair("列出的是文献点位。起算及锚侧不明，未确定祖态。","Paper locus only. Coordinate convention and polarity unresolved.")))
    doc["references"].append(dict(id="ast.ref",alphabet="DNA",length=inv["scope"]["genbank_summary_length_bp"],
                                 accession="AY865171",version="1",evidence=["gb.lettuce"]))
    scope=["ast.sample"]
    gap=pair("保留相对位置、文献长度冲突与断点不确定性。没有已定绝对区间。",
             "Relative positions, length discrepancy and uncertain breakpoints. No resolved absolute interval.")
    for i,title,kind in [
        (0,("质体嵌套双倒位","Two nested plastid inversions"),"nested_inversions"),
        (1,("大倒位","Large inversion"),"inversion"),
        (2,("小倒位","Small inversion"),"inversion")]:
        doc["events"].append(dict(id=f"inv{i}",title=pair(*title),kind=kind,level=1,knowledge="B",taxa=scope,
            claim=pair("原作者把变化定位在取样的非 Barnadesioideae 菊科祖先支上。",
                       "Proposed on the stem of sampled Asteraceae outside Barnadesioideae."),
            evidence=["kim.pair","kim.origin","kim.map","kim.out"],gap=gap))
    arch=inv["architecture"]
    for i,descriptor in enumerate(("large","small"),1):
        row=dict(id=f"inv.map{i}",kind="inversion",meaning="inferred",direction="polarized",events=[f"inv{i}"],
                 references=["ast.ref"],stateBefore={"type":"unknown"},stateAfter={"type":"unknown"},
                 context=pair("质体大片段排列假说。","Proposed change in plastid arrangement."),uncertainty=gap,
                 size=dict(unit="bp" if i==1 else "kb",value=arch[descriptor].get("reported_length_bp",
                      arch[descriptor].get("approximate_length_kb")),precision="reported" if i==1 else "approximate"),
                 evidence=["kim.map","kim.origin","gb.lettuce"])
        if i==2:
            row["nestedIn"]="inv.map1"
        doc["structures"].append(row)
        doc["relations"].append(dict(id=f"inv.part{i}",**{"from":"inv0","to":f"inv{i}","predicate":"includes"},
            evidence=["kim.map"],note=pair("组成关系不指定发生先后。","Composition alone imposes no order.")))
    doc["relations"].append(dict(id="inv.order",**{"from":"inv1","to":"inv2","predicate":"unordered"},
         evidence=["kim.origin"],note=pair("不能区分近同时和先后发生。","Order and simultaneity remain unresolved.")))
    doc["projections"].append(dict(id="inv.place",event="inv0",lineage="lin.ast",status="candidate",
        evidence=["kim.compare","ev.nuclear","kim.origin"],
        matches=[dict(sample=m["nuclear_sample"],name=m["name"],identity="same_label")
                 for m in inv["comparison"]["matches"] if m["published_pair_state"]=="present"],
        note=pair("10 个阳性物种名重叠。不能将质体状态赋给 843 份核树材料。",
                  "Ten overlapping positive labels do not type the 843 nuclear samples.")))
    doc["hypotheses"].append(dict(id="hyp.inv",title=pair("嵌套倒位的单支起源","Single-lineage origin of nested inversions"),
        claim=pair("两项变化可能在该谱系早期先后或近同时发生。","Both changes may have arisen early in this lineage."),
        basis="author",targets=["inv0","inv.place"],evidence=["kim.origin","kim.pair","kim.out"],
        prediction=pair("可比的早分支外群应为祖先排列。","Comparable outgroups should retain the prior arrangement."),
        test=pair("按取样和同源证据分别检查，两个倒位不算独立重复。",
                  "Check sampled homologous arrangements. Nested changes are not independent replicates.")))


def assemble_current():
    from .markers import add_reports,pedigree
    from .linked_science import add_science,add_calibrations,add_clocks
    from .revisions import add_diagnostics
    doc=upgrade(historical(),RELEASE)
    genealogies(doc)
    trait_states(doc)
    markers(doc)
    add_reports(doc,citation,evidence)
    pedigree(doc,citation,evidence)
    add_science(doc,citation,evidence)
    add_calibrations(doc,evidence)
    add_clocks(doc,evidence)
    add_diagnostics(doc,citation,evidence)
    from .registered_science import add_registered
    add_registered(doc,citation,evidence)
    from .balanced_science import add_balanced
    add_balanced(doc,citation,evidence)
    from .locus_science import add_loci
    add_loci(doc,citation,evidence)
    from .panel_science import add_panels
    add_panels(doc,citation,evidence)
    from .inference_science import add_inference
    add_inference(doc,citation,evidence)
    from .soft_science import add_resolutions
    add_resolutions(doc,citation,evidence)
    from .extent_science import add_extent
    add_extent(doc,citation,evidence)
    from .domain_science import add_extension
    add_extension(doc,citation,evidence,10)
    from .observed_science import declare as observe
    observe(doc,citation,evidence)
    from .joint_science import add_joint
    add_joint(doc,citation,evidence)
    from .assembly_science import declare as declare_assembly
    declare_assembly(doc,citation,evidence)
    from .polyploidy import add as add_polyploidy
    add_polyploidy(doc,evidence)
    from .plastome import add as add_plastome
    add_plastome(doc,citation,evidence)
    from .janssens import add as add_forest
    add_forest(doc,citation,evidence)
    from .study_release import attach
    attach(doc)
    return validate(doc)


def idx_matrix(specs,spec):
    return next(m for m in specs if m["id"]==spec["sourceMatrix"])


def linked(doc, base=ROOT):
    """Validate the actual immutable evidence trees in a local bundle, never dereferencing URLs."""
    cache={}
    calendars={}
    base=Path(base).resolve()
    for g in doc.get("genealogies",[]):
        paths={}
        for key in ["tree","sample","time"]:
            if key+"File" not in g:
                continue
            p=(base/g[key+"File"]).resolve()
            require(p.is_relative_to(base) and p.is_file(),"missing linked table: "+g["id"])
            require(check_file(p)==g[key+"Digest"],"linked table digest mismatch: "+g["id"])
            paths[key]=p
        from .forest import Forest,FORMAT
        forest=g.get("format")==FORMAT
        t=(Forest if forest else Index)(rows(paths["tree"]))
        records=list(rows(paths["sample"]))
        by={r["sample"]:r for r in records}
        require(len(records)==g["sampleCount"]==len(by) and by.keys()==t.leaf.keys() and
                len(t.pre)==g["nodeCount"],"linked sample universe mismatch")
        if forest:
            t.validate_block_register(g,by)
        if "time" in paths:
            times=list(rows(paths["time"]))
            require(len(times)==len(t.pre) and {v["id"] for v in times}==t.records.keys(),"age anchor mismatch")
            calendars[g["id"]]={v["id"]:v for v in times}
        cache[g["id"]]=(t,by)
    from .forest import check_subsets
    check_subsets(doc,cache)
    from .extent_science import check_extent
    for claim in doc.get("extents",()):
        check_extent(claim, cache, base)
    if doc.get("extensions"):
        from .domain_science import check_extensions
        check_extensions(doc,cache,base)
    if doc.get("assemblies") or doc.get("spectra"):
        from .assembly_science import linked as verify_assemblies
        verify_assemblies(doc,cache,base)
    for l in doc.get("lineages",()):
        if "anchor" in l:
            require(l["anchor"] in cache[l["genealogy"]][0].records,"unknown lineage anchor")
    lines={l["id"]:l for l in doc.get("lineages",())}
    from .evidence_table import verify_tables
    verify_tables(doc,cache,lines,base)
    for age in doc.get("temporal",()):
        if cal:=age.get("calibration"):
            l=lines[age["subject"]]
            t=cache[l["genealogy"]][0]
            require(set(cal["samples"])<=t.leaf.keys() and t.mrca(cal["samples"])==l["anchor"],
                    "fossil MRCA mismatch")
            if cal["status"]=="treepl_explicit":
                record=t.records[l["anchor"]]
                for field in ("age154","age247"):
                    if field in record and "younger" in age:
                        require(float(record[field])+0.00001>=age["younger"],"age violates explicit fossil minimum")
    for proj in doc.get("projections",()):
        line=lines[proj["lineage"]]
        tree,meta=cache[line["genealogy"]]
        span=set(tree.descendants(line["anchor"]))
        for match in proj.get("matches",()):
            require(match["sample"] in span and meta[match["sample"]].get("scientific_name")==match["name"],
                    "sample absent from projected lineage or conflicting name")
    from .fieldwork import load_matrix
    specs=doc.get("matrices",())
    matrices={m["id"]:load_matrix(m,cache,base) for m in specs if m["format"]=="habitat-tsv-1"}
    from .fieldwork import align_matrix
    for spec in specs:
        if spec["format"]=="same-material-1":
            matrices[spec["id"]]=align_matrix(spec,matrices[spec["sourceMatrix"]],idx_matrix(specs,spec),cache,base)
    from .categorical import Categorical
    traits={x["id"]:x for x in doc.get("traits",[])}
    for spec in doc.get("matrices",()):
        if spec["format"]=="tip-states-1":
            matrices[spec["id"]]=Categorical(spec,cache,base,traits)
        matrices[spec["id"]].ages=calendars.get(spec["genealogy"],{})
    return cache,matrices


def verify_resources(doc, base=ROOT):
    from .study_release import LOCAL, FOLDERS, verify_resources as check_studies
    study_counts={}
    if doc["release"] in FOLDERS:
        return check_studies(doc,base)
    cache,matrices=linked(doc,base)
    if doc.get("researchBundles") or doc["release"]==LOCAL:
        study_counts=check_studies(doc,base)
    from .fieldwork import execute
    from .joint_resources import families
    from .joint_science import check_result
    cases=families(doc,cache,matrices,Path(base))
    for model in doc.get("reconstructions",()):
        if model["id"] in cases:
            result=cases[model["id"]].compute(model)
            if doc["release"] in (RELEASE,"r20261226.20") and doc["dataset"]=="literature":
                check_result(result)
        if "matrix" in model:
            execute(model,matrices[model["matrix"]])
    from .locus_science import check_ensembles
    ensemble_counts=check_ensembles(doc,cache,Path(base).resolve())
    from .fit_validation import verify_fits
    ensemble_counts.update(verify_fits(doc,cache,Path(base).resolve()))
    return {**study_counts,**ensemble_counts,**{k:len(t.tips) for k,(t,_) in cache.items()},**{k:len(m.records) for k,m in matrices.items()}}
