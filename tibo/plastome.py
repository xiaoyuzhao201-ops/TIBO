"""Li, Lehtonen & Chen 2023. Keep figure states separate from reported events."""
from collections import Counter,defaultdict
from . import ROOT
from .catalog import pair
from .systematics import check_file,rows,tsv,ensure,DATA,dump
from .systematics.tree import Index

HERE=DATA/"li23"
PMID="10.1186/s12870-023-04125-x"
SOURCE="li23"
TREE="gen.li23"
CROWN="li23-n01-38"
MATRIX="matrix.li23"
UNMARKED="not_flagged"
FLAG="loss_or_pseudogenization"
GENES=tuple("ndh"+c for c in "ABCDEFGHIJK")
STATES=[UNMARKED,FLAG]


def trait(gene):
    return "li23."+gene.lower()


def select(table,column,value,count=1):
    path=HERE/(table+".tsv")
    return dict(file=path.relative_to(ROOT).as_posix(),digest=check_file(path),
                column=column,equals=value,rows=count)


class Panel:
    def __init__(self,where=HERE):
        self.tree=t=Index(rows(where/"tree.tsv"))
        self.samples={r["sample"]:r for r in rows(where/"materials.tsv")}
        ensure(len(self.samples)==len(t.tips)==41 and set(self.samples)==set(t.tips) and len(t.pre)==81 and
               t.descendants(CROWN)==[k for k,v in self.samples.items() if v["outgroup"]=="0"],
               "wrong fig. 2 sample scope")
        self.flags={k:{} for k in t.descendants(CROWN)}
        raw=[]
        for r in rows(where/"ndh.tsv"):
            k,g,v=r["sample"],r["gene"],r["figure_state"]
            ensure(k in self.flags and g in GENES and g not in self.flags[k] and v in STATES and r["source"]==PMID,
                   "unexpected fig. 1 cell")
            self.flags[k][g]=v
            raw.append(dict(sample=k,trait=trait(g),value=v,locator=r["locator"]))
        ensure(len(raw)==418 and raw==list(rows(where/"cells.tsv")) and
               sum(r["value"]==FLAG for r in raw)==55,"incorrect matrix coding")
        self.symbols=list(rows(where/"events.tsv"))
        self.claims=list(rows(where/"claims.tsv"))
        ensure(Counter(r["status"] for r in self.symbols)=={"concordant":5,"type_conflict":3} and
               len(self.claims)==10,"incomplete reports")
        for r in self.symbols:
            k=r["child"]
            ensure(t.parent[k]==r["parent"] and t.descendants(k)==t.tips[int(r["start"])-1:int(r["end"])] and
                   (r["status"]=="concordant")==((r["legend_type"],r["legend_region"])==
                       (r["text_type"],r["text_region"])),"wrong symbol placement or type")
        ensure(all(set(r["relevant_samples"].split(","))<=self.flags.keys() for r in self.claims)
               and self.samples["li23-s30"]["accession"]=="NC_036014.1","wrong narrative reference")

    def states(self):
        for sid,r in self.samples.items():
            observed=self.flags.get(sid,{})
            yield dict(sample=sid,scientific_name=r["scientific_name"],accession=r["accession"],
                outgroup=r["outgroup"],assessed=len(observed),flagged=sum(v==FLAG for v in observed.values()),
                **{gene:observed.get(gene,"") for gene in GENES})

    def mapped(self):
        for r in self.symbols:
            group=self.tree.descendants(r["child"])
            yield dict(id=r["id"],child=r["child"],parent=r["parent"],
                       status=r["status"],text_type=r["text_type"],legend_type=r["legend_type"],
                       text_region=r["text_region"],legend_region=r["legend_region"],
                       assigned_event=r["id"] if r["status"]=="concordant" else "",
                       descendant_count=len(group),materials=",".join(group),
                       labels=" | ".join(self.samples[s]["scientific_name"] for s in group))

    def lookup(self,term):
        if not term:
            return dict(source=PMID,tree=TREE,scope=CROWN,tips=len(self.samples),assessed=len(self.flags),
                marked=55,measured=418,legend=dict(not_flagged="图中未作标记，功能未知",
                loss_or_pseudogenization="丢失或假基因化，不能分辨两者"),symbols=list(self.mapped()))
        matches=[s for s,r in self.samples.items() if term.casefold() in
                 (r["scientific_name"].casefold(),r["accession"].casefold())]
        matches.extend(r["child"] for r in self.symbols if term==r["id"])
        if term in self.tree.parent:
            matches.append(term)
        ensure(len(matches)==1,"use a unique plant label, accession, sample, node or inversion code")
        key=matches[0]
        path=self.tree.path(key)
        group=set(self.tree.descendants(key))
        return dict(source=PMID,tree=TREE,anchor=key,path=path,branch=self.tree.records[key],
            materials=[r for r in self.states() if r["sample"] in group],
            incoming=[r for r in self.mapped() if r["child"]==key],
            earlier_on_source_path=[r for r in self.mapped() if r["child"] in path[:-1]],
            reports=[{**r,"status":"annotation_conflict" if r["id"]=="li23-claim9" else "author_report"}
                      for r in self.claims if group.intersection(r["relevant_samples"].split(","))],
            conflicts=([dict(report="li23-claim9",source="https://www.ncbi.nlm.nih.gov/gene/34682777",
                note="同一登记号有 psbA 注释，未确认丢失。")] if "li23-s30" in group else []),
            note="只读作者图表。白格合并丢失和假基因化，未标记也不证明功能正常。未把质体树上的事件移到核树。")


def add(doc,citation,evidence):
    p=Panel()
    citation(doc,SOURCE,"The dynamic history of plastome structure across aquatic subclass Alismatidae",
        "Zhi-Zhong Li, Samuli Lehtonen & Jin-Ming Chen",2023,PMID,"BMC Plant Biology 23, 125, PMC9985265.1",
        "CC BY 4.0, subject to source exceptions. Tree redrawn as records and figure states recoded.",
        ("按图 2 定位倒位，图 1 逐格复核，表 S1 联接材料。","Map figure 2 inversions, read figure 1 cells and join table S1."),
        ("38 份内群和 3 份外群，限质体。","38 ingroup and three external accessions. Plastid only."))
    citation(doc,"gene34682777","psbA, Zostera marina, Gene ID 34682777","NCBI Gene",2026,
        "https://www.ncbi.nlm.nih.gov/gene/34682777","Gene 34682777, NC_036014.1, index consulted 2026-12-26",
        "NCBI public annotation metadata. Check source terms.",
        ("仅核对基因题录。","Check public annotation metadata only."),
        ("同一登记号。尚未查证功能。","Same accession, no verification of function."))
    evidence(doc,"ev.li23.tree",SOURCE,"Fig. 2 p. 4, Fig. 1 p. 3, Table S1",
        ("两图 37 个内群分叉吻合。未能唯一定位的支持值留空。","37 ingroup forks agree. Unlocated support is omitted."),
        "observation",extraction="programmatic")
    evidence(doc,"ev.li23.states",SOURCE,"Fig. 1 p. 3, matrix of ndhA through ndhK",
        ("55 格合并丢失和假基因化。其余格仅未标记。","55 cells pool loss with pseudogenization. Other cells are unmarked."),
        "observation",extraction="programmatic")
    doc["evidence"][-1]["records"]=[select("ndh","gene",k,38) for k in GENES]
    evidence(doc,"ev.li23.report",SOURCE,"Results pp. 2–3 and Discussion p. 5",
        ("按作者措辞保留叙述，未直接定位到祖先边。","Retain author reports without new branch assignments."),"interpretation")
    doc["evidence"][-1]["records"]=[select("claims","id",r["id"]) for r in p.claims]
    evidence(doc,"ev.li23.psba","gene34682777","NC_036014.1, psbA, annotation index",
        ("该登记号有 psbA 蛋白编码注释，与文中丢失描述不一致。",
         "The protein-coding annotation conflicts with the published loss statement."),"metadata","challenge")
    tree,register=HERE/"tree.tsv",HERE/"materials.tsv"
    doc["genealogies"].append(dict(id=TREE,scope="plastid",evidence=["ev.li23.tree"],
        title=pair("泽泻亚纲质体结构研究的图 2","Plastome variation in Alismatidae, figure 2"),
        treeFile=tree.relative_to(ROOT).as_posix(),treeDigest=check_file(tree),
        sampleFile=register.relative_to(ROOT).as_posix(),sampleDigest=check_file(register),
        nodeCount=len(p.tree.pre),sampleCount=len(p.tree.tips),
        interpretation=pair("图示质体拓扑，保留外群和位置不明的支持缺口。",
                           "Drawn plastid topology with three exteriors. Some support labels cannot be assigned.")))
    used=set()
    for r in p.symbols:
        code=r["id"]
        child=r["child"]
        line="lin."+child
        if child not in used:
            used.add(child)
            doc["lineages"].append(dict(id=line,genealogy=TREE,anchor=child,evidence=["ev.li23.tree"],
                label=pair("图 2 的 "+child,"Fig. 2 at "+child),
                scope=pair("限原研究列入此支的材料。","Restricted to the samples below this branch.")))
        agree=r["status"]=="concordant"
        a,b=r["text_type"],r["legend_type"]
        ev="ev."+code
        evidence(doc,ev,SOURCE,r["locator"]+", "+code,
            (f"图 2 入边 {child}。正文 {a}，图例 {b}。",f"Incoming edge of {child}. Text {a}, legend {b}."),
            "interpretation","support" if agree else "inconclusive","programmatic")
        doc["evidence"][-1]["records"]=[select("events","id",code)]
        if agree:
            doc["events"].append(dict(id=code,kind="inversion",level=1,knowledge="B",source=SOURCE,reportedAs=code,
                location="incoming",lineage=line,evidence=[ev,"ev.li23.tree"],taxa=[],
                title=pair(f"图 2 质体倒位候选 {a} 型 · {child}",f"Reported plastid inversion type {a} at {child}"),
                claim=pair(f"作者在 {child} 的入边标记了 {a} 型倒位，覆盖 {p.tree.n(child)} 份取样。",
                           f"Authors mark type {a} on the edge into {child}, subtending {p.tree.n(child)} samples."),
                gap=pair("按发表图定位，未核实断点、事件先后或生态效应。",
                         "Figure placement only. Breakpoints, temporal order and ecological effects unresolved.")))
        else:
            doc["hypotheses"].append(dict(id="hyp."+code,basis="open",targets=[line],evidence=[ev,"ev.li23.tree"],
                title=pair("倒位类别冲突 "+code,"Conflicting inversion labels "+code),
                claim=pair(f"正文为 {a}，该枝图例为 {b}，暂不指定类型。",f"Text {a}, figure {b}. Type withheld."),
                prediction=pair("若为标签互换，更正应能同时解释三处差异。","A label swap should explain all three discrepancies."),
                test=pair("核对原始图源和作者更正。","Check figure source and author corrections.")))
    doc["hypotheses"].append(dict(id="hyp.li23.psba",basis="author",targets=[TREE],
        title=pair("大叶藻 psbA 报告待核","Unresolved Zostera marina psbA report"),
        claim=pair("正文报告丢失。该材料的题录存在相反注释。",
                   "A loss reported in the paper conflicts with annotation of the listed accession."),
        prediction=pair("若登记和标注均指同一版本，两说需要解释。","The same record version would need reconciliation."),
        test=pair("复核作者勘误、样本号及注释变迁。","Check errata, identifiers and annotation history."),
        evidence=["ev.li23.report"],contrary=["ev.li23.psba"]))
    for g in GENES:
        doc["traits"].append(dict(id=trait(g),label=pair(g+" 图表标记",g+" figure flag"),
            domain=STATES,evidence=["ev.li23.states"],
            definition=pair("仅区分图中合并标记与未标记。","Combined loss or pseudogenization flag versus no flag.")))
    path=HERE/"cells.tsv"
    doc["matrices"].append(dict(id=MATRIX,genealogy=TREE,anchor=CROWN,traits=list(map(trait,GENES)),
        file=path.relative_to(ROOT).as_posix(),digest=check_file(path),sampleCount=38,format="tip-states-1",
        assumptions=pair("内群逐格读图，三个外群未编码。","All ingroup cells transcribed. The three exteriors were not coded."),
        evidence=["ev.li23.states","ev.li23.tree"]))
    for g in GENES:
        for tag,gain,loss,root in [("equal",1,1,None),("fixed",1,1,UNMARKED),("costly",2,1,UNMARKED),
                                   ("reverse",1,2,UNMARKED)]:
            doc["reconstructions"].append(dict(id="model."+trait(g)+"."+tag,method="categorical_sankoff",
                matrix=MATRIX,trait=trait(g),states=STATES,costs=[[0,gain],[loss,0]],
                assumptions=pair("固定发表图。只算到达图示组合状态的最简次数，不能换算为真实丢失次数。",
                                 "Fixed figure topology. Parsimonious entries into the reported state do not count actual losses."),
                evidence=["ev.li23.tree","ev.li23.states"],**({"root":[root]} if root else {})))
def publication(doc,c,matrices):
    """One table per evidence type. Identity and placement are never inferred from spelling."""
    from .casebridge import location
    from .systematics.compare import matched
    p=Panel()
    yield "plastids/li23-states.tsv",tsv(p.states())
    yield "plastids/li23-marks.tsv",tsv(p.mapped())
    yield "plastids/li23-statements.tsv",tsv(dict(**r,
        status="annotation_conflict" if r["id"]=="li23-claim9" else "author_report") for r in p.claims)
    def conditions():
        for m in doc["reconstructions"]:
            if m.get("matrix")!=MATRIX:
                continue
            ans=matrices[MATRIX].infer(m)
            state=ans["origins"][FLAG]
            edges=state["edges"]
            yield dict(model=m["id"],trait=m["trait"],observed=len(ans["observed_tips"]),
                       marked=sum(s==FLAG for s in matrices[MATRIX].observed[m["trait"]].values()),
                       root=",".join(ans["nodes"][CROWN]),minimum_cost=ans["cost"],
                       optimal_assignments=ans["count"],minimum_entries=state["minimum"],maximum_entries=state["maximum"],
                       required_edges=",".join(k for k,e in edges.items() if e["entry"]=="necessary"),
                       optional_edges=",".join(k for k,e in edges.items() if e["entry"]=="possible"))
    yield "plastids/li23-models.tsv",tsv(conditions())
    def positions():
        li=matched({k:p.samples[k] for k in p.flags},"printed")
        trees=dict(c.trees)
        trees["candidate"]=c.inferred.raw
        trees["inferred"]=c.inferred.tree
        if hasattr(c,"backbone"):
            trees["refit"]=c.backbone.raw
            trees["backbone"]=c.backbone.tree
        for study,tree in trees.items():
            other=matched(c.samples.get(study,c.samples["kew4"]),"printed")
            by={k:s for s,k in other.items()}
            links={s:by[k] for s,k in li.items() if k in by}
            for r in p.symbols:
                k=r["child"]
                leaves=p.tree.descendants(k)
                status,path=location(tree,links,leaves)
                yield dict(mark=r["id"],status=r["status"],view=study,shared_labels=len(links),
                           original=len(leaves),inside=sum(s in links for s in leaves),comparison=status,
                           positions=",".join(path),identity="same_printed_name_only",projected_event="none")
    yield "plastids/li23-name-comparisons.tsv",tsv(positions())
