"""Author-local event occurrences derived from a labelled WGD figure.

Keep figure location, study code, evidence indices and comparative projections
separate. No symbol is moved based on an accepted name or an index pointer.
"""
from collections import Counter,defaultdict
from . import ROOT
from .catalog import pair
from .systematics import DATA,rows,check_file,ensure
from .systematics.tree import Index
from .validate import read

DIRECTORY=DATA/"polyploidy"
FIG="gen.kp.figure"
SCOPE={"within":("被子取样支","sampled angiosperm branch"),
       "ancestral":("跨越被子冠群的上游支","deeper ancestral branch"),
       "external":("被子范围外的比较支","outgroup context")}


def event_id(r):
    return "kp19.wgd."+r["index"].zfill(3)


def lineage_id(r):
    return "kp19.edge."+r["node"][6:]


class Published:
    def __init__(self,where=DIRECTORY):
        self.markers=list(rows(where/"markers.tsv"))
        self.links={r["code"]:r for r in rows(where/"links.tsv")}
        self.events={r["code"]:r for r in self.markers if r["style"]!="square"}
        self.signals={r["code"]:r for r in self.markers if r["style"]=="square"}
        self.tree=Index(rows(where/"figure.tsv"))
        self.terms={r["sample"]:r for r in rows(where/"samples.tsv")}
        self.summary=read(where/"summary.json")
        self.files={}
        self.tables={}
        self.where=where
        ensure(self.links.keys()==self.events.keys() and len(self.links)==244 and len(self.signals)==15 and
               len(self.markers)==259 and self.terms.keys()==self.tree.leaf.keys(),"OneKP record coverage")
        ensure({int(a["index"]) for a in self.events.values()}==set(range(1,245)),"WGD index range")
        for name,key in (("markers","code"),("links","code"),("peaks","code"),("divergence","code"),("maps","analysis")):
            f=where/(name+".tsv")
            self.files[name]=dict(file=f.relative_to(ROOT).as_posix(),digest=check_file(f),column=key)
            table=self.tables[name]=defaultdict(list)
            for r in rows(f):
                table[r[key]].append(r)
        for k,r in self.events.items():
            ensure(self.links[k]["index"]==r["index"] and self.tables["peaks"][k] and self.tables["divergence"][k],
                   "missing WGD comparison "+k)

    def refs(self,name,key):
        n=len(self.tables[name][key])
        ensure(n,"no selected evidence record")
        return dict(**self.files[name],equals=key,rows=n)

    def analyses(self,r):
        return [k.strip() for k in r["maps"].split(",") if k.strip()]

    def sources(self,r):
        code=r["code"]
        ref=[self.refs(x,code) for x in ("markers","links","peaks","divergence")]
        ref.extend(self.refs("maps",k) for k in self.analyses(r))
        return ref

    def detail(self,term):
        r=self.events.get(term) or next((v for v in self.events.values() if term in (v["index"],event_id(v))),None)
        ensure(r is not None,"unknown OneKP WGD ID")
        k=r["code"]
        details={}
        for analysis in self.analyses(r):
            details[analysis]=[]
            for record in self.tables["maps"][analysis]:
                hit=[tag for tag in ("null","positive","selected") if k in
                     {s.strip() for s in record[tag+"_code"].split(",")}]
                details[analysis].append(dict(**record,explicit_for=hit))
        return dict(code=k,event=event_id(r),lineage=lineage_id(r),marker=r,links=self.links[k],
            peaks=self.tables["peaks"][k],divergence=self.tables["divergence"][k],
            analyses=details,source="https://doi.org/10.1038/s41586-019-1693-2",files=self.sources(r),
            interpretation="按补图 8 入边记载。补表 3、4 依据显式事件码选行，原索引同时保留。"
            "补表 5、6 列整个分析，explicit_for 标出在哪张表的节点行见到该代码。"
            "同边双标无已知先后。不据此断言每个后代都保留加倍状态。")


def add(doc,evidence):
    panel=Published()
    g=panel.tree
    source=next(s for s in doc["sources"] if s["id"]=="kp19")
    source["method"]=pair("410 个核基因家族的 ASTRAL 主树。另取补图 8 和补表 2–6 的重复证据。",
                          "ASTRAL nuclear tree with 410 gene families. Duplication reports in Supplementary Fig. 8 and Tables 2–6.")
    source["scope"]=pair("1,178 个取样末端，含 692 份被子植物材料。不能排除样本复用。",
                         "1,178 tips, including 692 sampled angiosperms. Reuse possible.")
    source["version"]+=", PMC6872490.1"
    tree_path=DIRECTORY/"figure.tsv"
    sample_path=DIRECTORY/"samples.tsv"
    evidence(doc,"ev.kp.figure","kp19","Supplementary Fig. 8, p. 20, and Table 1",
        ("由矢量路径读出分组、标记和编号。与核树的 692 份被子取样逐节点对照。",
         "Vector paths, symbols and sample codes. Angiosperm clades matched node by node to the nuclear tree."),
        extraction="programmatic")
    doc["genealogies"].append(dict(id=FIG,evidence=["ev.kp.figure"],scope="nuclear",
        title=pair("1KP 重复假说原图树","OneKP tree as drawn for duplication hypotheses"),
        sampleFile=sample_path.relative_to(ROOT).as_posix(),treeFile=tree_path.relative_to(ROOT).as_posix(),
        treeDigest=check_file(tree_path),sampleDigest=check_file(sample_path),nodeCount=len(g.pre),sampleCount=len(g.tips),
        interpretation=pair("标记以父子间分支为限。图形长度不换算成年代。",
                            "Symbols attach to incoming branches. Drawing lengths have no assumed time scale.")))
    seen=set()
    for r in panel.markers:
        code=r["code"]
        lid=lineage_id(r)
        count=g.n(r["node"])
        ensure(count==int(r["descendants"]) and r["node"]!=g.root,"missing branch")
        scope,en=SCOPE[r["scope"]]
        if lid not in seen:
            doc["lineages"].append(dict(id=lid,genealogy=FIG,anchor=r["node"],evidence=["ev.kp.figure"],
                label=pair("1KP 图支 "+r["node"],"1KP figure branch "+r["node"]),
                scope=pair(f"{scope}，图中有 {count} 个后代末端。",f"{en} with {count} sampled descendants.")))
            seen.add(lid)
        if r["style"]=="square":
            evid="ev.kp.signal."+code.lower()
            evidence(doc,evid,"kp19","Supplementary Fig. 8, blue square "+code,
                ("原图蓝方块，报告基因复制增加。","An increase in gene duplications, drawn as a blue square."),
                basis="interpretation",extraction="programmatic")
            doc["evidence"][-1]["records"]=[panel.refs("markers",code)]
            doc["hypotheses"].append(dict(id="kp19.signal."+code.lower(),basis="author",targets=[lid],
                evidence=[evid],title=pair(code+" 复制增加",code+" duplication increase"),
                claim=pair("作者在此分支标出复制增加，未据该方块指定全基因组加倍。",
                           "A marked increase on this branch, with no WGD assigned by the square."),
                prediction=pair("独立资料应可比较该分支与其他分支的复制频率。",
                                "Duplication frequencies should be comparable across branches in independent data."),
                test=pair("核对原表的节点、空值和替代解释。","Check nodes, missing records and alternatives in the source tables.")))
            continue
        eid=event_id(r)
        ev="ev."+eid
        link=panel.links[code]
        where=f"Supplementary Fig. 8, {code}, {r['node']}, Table 2 row {r['table_row']}, Tables 3–6 by ID"
        note=("红星，含作者标出的 MAPS 支持。","Red star, including author-marked MAPS support.") if r["style"]=="red" else (
            "黄星，图中依据同义替换分布和直系同源分化比较。","Yellow star for the Ks and ortholog divergence analyses.")
        evidence(doc,ev,"kp19",where,note,basis="interpretation",extraction="programmatic")
        doc["evidence"][-1]["records"]=panel.sources(r)
        caveat=["事件存在与位置为原作者假说，尚无完整遗传差分或精确年代。"]
        gaps=["An author hypothesis with no complete genetic decomposition or precise date."]
        if r["label_mode"]!="single":
            caveat.append("同一入边有两次标记，先后顺序未定。")
            gaps.append("Two markings on this branch with no assigned order.")
        if link["orthopipe_agreement"]!="exact" or link["mixture_agreement"]!="exact":
            caveat.append("表 2 索引与显式代码记录不同，按事件码核对并保留两者。")
            gaps.append("Table 2 indices differ from explicit ID matches. Both are retained.")
        if r["maps"] and r["style"]=="yellow":
            caveat.append("有 MAPS 分析编号，原图保留黄星。")
            gaps.append("A MAPS analysis is indexed. The figure retains a yellow star.")
        doc["events"].append(dict(id=eid,source="kp19",reportedAs=code,level=1,knowledge="B",kind="wgd",taxa=[],
            lineage=lid,location="incoming",evidence=[ev,"ev.kp.figure"],
            title=pair("1KP 加倍候选 "+code,"OneKP WGD hypothesis "+code),
            claim=pair(f"作者将候选加倍定位在{scope} {r['node']} 的入边。图中含 {count} 个后代末端。",
                       f"The authors place a WGD on the incoming edge to {r['node']} with {count} sampled descendants."),
            gap=pair("".join(caveat)," ".join(gaps))))
    ensure(len(seen)==253,"unexpected figure assignments")
