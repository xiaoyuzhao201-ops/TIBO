"""Offline reader and export for the unranked G20–G22 research supplement.

The source is a set of fixed terminal memberships. Reference labels
are attached for navigation after each hierarchy has been read.
"""
import argparse
from collections import Counter, defaultdict
from pathlib import Path
from . import ROOT
from .systematics import DATA, GEN, REF, check_file, dump, ensure, rows, tsv
from .systematics.compare import signature
from .systematics.corroboration import FOLDER, LABELS
from .systematics.extent_view import entry
from .systematics.integrated import BUNDLES, VIEWS, comparison
from .systematics.materials import STUDIES
from .systematics.names import Names
from .systematics.reference import Reference
from .systematics.registrations import DIR
from .systematics.tree import Index
from .systematics.stability import SELECTION, choose, compare

BASE=DIR/"expanded"
TARGET=ROOT/"build"/"atlas"
ALL={"extent":"发表核树八种处理的共同分支", "strict":"补充材料全部允许位置都保留",
     "conditional":"另加各项检验稳定的纯补入组", "compatible":"排除所获支持是其他位置真子集的位置",
     "bundled":"共同移动的材料组，宽条件", "guarded":"共边，每个单位可撤回一项多来源信息",
     "combined":"同时使用相容位置和材料组", "joint":"四组联合拟合都保留且通过筛选"}
KIND={**ALL, **LABELS, **SELECTION}
STATUS={"full":"完整成支","projected":"删去未定标签后成支","singleton":"单例",
        "no_unanimous_label":"无一致标签","unseen":"未取样","no_context":"无外部对照",
        "crossing":"交叉","unresolved":"未解"}


def tree_path(key):
    if key in LABELS:
        return FOLDER/"results"/(key+".tsv.gz")
    return BASE/VIEWS.get(key,key)/BUNDLES.get(key,"")/"hierarchy.tsv.gz"


def material_table():
    ref=Reference()
    names=Names(ref,expanded=True)
    ids={(r["study"],r["sample"]):r["id"] for path in (GEN/"registry.tsv.gz",
         DATA/"reference/registry4.tsv.gz") for r in rows(path)}
    review={r["sample"]:r["issue"] for p in (REF/"check_samples.tsv", DATA/"reference/review.tsv")
            for r in rows(p)}
    material={(s,r["sample"]):r for s in STUDIES for r in rows(
              (DATA/"kew4" if s=="kew4" else GEN)/(s+"_samples.tsv.gz"))}
    lookup={}
    for row in map(entry,rows(BASE/"extent/roster.tsv.gz")):
        s=row["study"],row["sample"]
        r=material.pop(s)
        ensure(row["record"]==ids[s] and row["record"] not in lookup,"archive identity mismatch")
        label=names.classify(r)
        issue=review.get(s[1],r.get("review_flag","")) or r.get("possible_issues","")
        lookup[row["record"]]=dict(**row,scientific_name=r["scientific_name"],
                           issue=issue,**label)
    ensure(not material,"missing occurrence in expanded roster")
    return lookup,list(ref.table())


def label_group(unit,items):
    def fields(key):
        return sorted(set(r[key] for r in items))
    def common(key):
        values=fields(key)
        return values[0] if len(values)==1 else ""
    def all_known(key):
        return ",".join(x for x in fields(key) if x)
    return dict(unit=unit,lookup=" / ".join(fields("scientific_name")),records=len(items),
                materials=all_known("record"),studies=all_known("study"),issues=sum(bool(r["issue"]) for r in items),
                accepted_id=common("accepted_id"),ref_order=common("ref_order"),ref_family=common("ref_family"),
                orders=all_known("ref_order"),families=all_known("ref_family"))


def mappings(records):
    by_unit=defaultdict(list)
    anchors={}
    for r in records.values():
        by_unit[r["unit"]].append(r)
        if r["study"]=="kew4":
            anchors[r["record"]]=label_group(r["record"],[r])
    units={u:label_group(u,items) for u,items in by_unit.items()}
    counted=set()
    for r in rows(BASE/"extent/units.tsv.gz"):
        u=r["sample"]
        ensure(u not in counted and sorted(r["materials"].split(","))==units[u]["materials"].split(","),
               "inconsistent unit")
        counted.add(u)
    ensure(counted==units.keys(),"unregistered unit")
    return units,anchors


def checked_nodes(t,labels,anchor):
    ensure(labels.keys()==t.leaf.keys(),"incomplete terminal set")
    for pos,k in enumerate(t.pre,1):
        r=t.records[k]
        tip=r["sample"]
        recs=[m for u in t.descendants(k) for m in labels[u]["materials"].split(",")]
        expected=(tip if anchor and tip else ("tbc" if anchor else ("tbu" if tip else "tbg"))+signature(recs))
        ensure(k==expected and (not tip or k==tip),"content ID mismatch "+k)
        ensure(int(r.get("units",t.n(k)))==t.n(k) and int(r.get("occurrences",len(recs)))==len(recs),
               "wrong tip or occurrence count")
        a,b=t.bounds[k]
        yield dict(id=k,parent=t.parent[k],sample=tip,lookup=labels[tip]["lookup"] if tip else "",
                   position=pos,depth=t.depth[k],children=len(t.children[k]),tips=t.n(k),
                   occurrences=len(recs),first=a+1,last=b+1,source=r.get("source",r.get("anchor","")),
                   endpoint=r.get("endpoint",""))


def match(term,t,records,labels,reference,anchor):
    if term in t.records:
        return t.descendants(term)
    key=term.strip().casefold()
    ensure(key,"empty query")
    tag={r["name"] for r in reference
         if key in {s.casefold() for s in [r["name"],*r["zh"].split(" | ")]}}
    if tag:
        ensure(len(tag)==1,"ambiguous reference name")
        return [u for u,v in labels.items() if v["ref_family"] in tag or v["ref_order"] in tag]
    found=set()
    for r in records.values():
        if key in {r[field].casefold() for field in ("record","sample","scientific_name","accepted_id")}:
            u=r["record" if anchor else "unit"]
            if u in labels:
                found.add(u)
    return sorted(found)


def query(terms,key,limit):
    t=load_tree(key)
    records,ref=material_table()
    anchor=key in LABELS
    labels=mappings(records)[int(anchor)]
    ensure(labels.keys()==t.leaf.keys(),"incomplete leaf set")
    selected=set()
    hits={}
    for term in terms:
        match_ids=match(term,t,records,labels,ref,anchor)
        ensure(match_ids,"无法在此范围定位 "+term+"，请核对树、标签一致性和编号")
        hits[term]=len(match_ids)
        selected.update(match_ids)
    node=t.mrca(selected)
    example=sorted(selected,key=t.position.__getitem__)
    extras=[s for s in t.descendants(node) if s not in selected]
    out=dict(view=key,meaning=KIND[key],scope="Kew" if anchor else "all",matched=hits,
             tips=len(selected),mrca=node,clade_size=t.n(node),extra=len(extras),
             path=t.path(node),examples=[labels[u] for u in example[:limit]],
             other_examples=[labels[u] for u in extras[:limit]])
    if anchor:
        out["screen"]=next((r for r in rows(FOLDER/"results/decisions.tsv.gz")
                            if r["id"]==node),None)
    return out


def save(out,name,body):
    path=out/name
    path.parent.mkdir(exist_ok=True,parents=True)
    path.write_text(body,encoding="utf-8")


def conflicts(out,comparisons,t,labels):
    fields=[]
    for r in comparisons:
        if r["status"]!="crossing":
            continue
        field="ref_"+r["rank"]
        name=r["name"]
        inside=set(t.descendants(r["witness"]))
        outside=set(t.descendants(r["mrca"]))-inside
        x=min(u for u in inside if labels[u][field]==name)
        y=r["other"]
        z=min(u for u in outside if labels[u][field]==name)
        ensure(y in inside and labels[y][field] and labels[y][field]!=name,
               "crossing witness has no outside label")
        ensure(t.mrca([x,z])==r["mrca"] and t.mrca([x,y])!=r["mrca"],"malformed witness")
        fields.append(dict(rank=r["rank"],name=name,zh=r["zh"],target=r["mrca"],
             branch=r["witness"],x=x,x_label=labels[x]["lookup"],y=y,y_label=labels[y]["lookup"],
             y_reference=labels[y][field],z=z,z_label=labels[z]["lookup"]))
    if fields:
        save(out,"crossings.tsv",tsv(fields))
    return len(fields)


def contested(out):
    records=list(rows(FOLDER/"opposed/summary.tsv"))
    arms=list(rows(FOLDER/"opposed/arms.tsv"))
    screen={r["node"]:r for r in rows(FOLDER/"results/decisions.tsv.gz")}
    slim={(r["node"],r["scope"],r["panel"]):r for r in records}
    ensure(len(slim)==len(records),"duplicated contrast")
    lines=["# 共同材料上的 13 条反向多数","",
           "A 和 B 是原始候选分支的两侧，C 为它的姊妹支，D 为剩余材料。AB 表示 AB 与 CD 配对。"
           "逐位点对两项研究同时出现的材料取交。每个位点占一票，折叠未解的比例保留在分母中。"
           "列出任删一个有效位点后，双方都各自保持超过一半却方向不同的案例。","",
           "[回到总表](README.md) · [每次处理的计数](opposed.tsv) · "
           "[前三侧的编号和名称](arms.tsv) · [全候选逐枝筛选](decisions.tsv)","",
           "展示每一侧的第一条来源名和该侧条数。较严对照仅允许唯一且字面集合相等的测序运行号。"
           "如果一侧消失就不能检验。最后一列只描述全量 Kew 的局部筛查。"
           "13 条在扩展登记的发表树筛选后都没有进入 published。","",
           "|候选节点|A|B|C|位点|Kew|Z24|较严对照|局部通过|",
           "|---|---|---|---|---:|---|---|---|---|"]
    for k in sorted({r["node"] for r in records}):
        a,b=(slim[k,level,"main"] for level in ("expanded","literal"))
        ensure(a["opposed"]=="1" and screen[k]["published"]=="0","not a screened contrast")
        def desc(side):
            names=[r["kew_label"] for r in arms if r["node"]==k and r["side"]==side]
            return (names[0] or "无名").replace("|","／")+" ×"+str(len(names))
        def vote(r,p):
            v=r[p+"_vote"]
            return v.upper()+" %.2f%%"%(float(r[p+"_q_"+v])*100) if v else "无多数"
        literal=vote(b,"k")+" / "+vote(b,"z") if int(b["opportunities"]) else "不可检验"
        lines.append("|"+"|".join([k,desc("a"),desc("b"),desc("c"),a["k_decisive"],
                      vote(a,"k"),vote(a,"z"),literal,"是" if screen[k]["local"]=="1" else "否"])+"|")
    lines+=["","两份资料可能复用同一批材料。上面的比例用于比较发表拓扑，不能解释为哪棵树正确的概率。"
            "处理之间不一定有相同的可比范围，完整结果请同时查 main、raw_common 和 raw_full。",""]
    save(out,"反向案例.md","\n".join(lines))
    save(out,"arms.tsv",tsv(arms))


def load_tree(key,evidence=None):
    if key in SELECTION:
        return choose(evidence if evidence is not None else list(compare()),key)
    return Index(rows(tree_path(key)))


def report(key,t,comparisons):
    label="锚点记录" if key in LABELS else "取样单位"
    lines=[f"# {key}　{KIND[key]}","",
           f"{len(t.tips):,} 个{label}，{len(t.pre)-len(t.tips)-1:,} 个非根内部分支。"
           f"根下直接分出 {len(t.children[t.root]):,} 支。编号由成员决定。","",
           "[上一级](../README.md) · [含学名的树](names.nwk) · [全部节点](nodes.tsv) · "
           "[逐项对照及反例](reference.tsv) · [纯编号树](tree.nwk)","",
           "下列名称来自 APG V，仅用于检索。分支由遗传资料决定。仅统计标签一致的单位。"
           "「投影」指删去无一致标签的单位后才成支。「未解」允许多种细分。"
           "「交叉」有已保留的分支同时包含目标单位和其他有标签的单位，并排除部分目标成员。"
           "列出的共同祖先同时涵盖后两列中的其他成员。单例不足以检验成支。",""]
    if key in SELECTION:
        lines+=["这棵树将十六份结果按原始记录集合取交，末端采用扩展登记。"
                "tested 的复核只针对该分支的 Kew 成员，其他材料与 Kew 的关系仍须单独验证。"
                "[跨版逐组对照](../stability.tsv) 列出每个分支的依据。",""]
    if any(r["status"]=="crossing" for r in comparisons):
        lines+=["[逐项交叉见证](crossings.tsv) 中 X、Z 有同一参照名，Y 有另一参照名。"
                "树上 X、Y 成组且排除了 Z。三者为可回查的例子，不能直接用于修订科、目。",""]
    for rank,title in (("order","目"),("family","科")):
        subset=[r for r in comparisons if r["rank"]==rank]
        counts=Counter(r["status"] for r in subset)
        lines+=["## "+title,""," · ".join(f"{STATUS[s]} {counts[s]}" for s in STATUS if counts[s]),"",
                "|对照名|中文检索名|成员|结果|最近共同祖先|其他已知|未定|",
                "|---|---|---:|---|---|---:|---:|"]
        for r in subset:
            lines.append("|"+"|".join(str(s).replace("|","／") or "—" for s in [
                r["name"],r["zh"],r["members"],STATUS[r["status"]],r["mrca"],
                r["other_known"],r["unknown"]])+"|")
        lines.append("")
    return "\n".join(lines)


def overview(stats):
    lines=["# TIBO　被子植物取样分类","",
           "**研究补编 G20–G22**　先看 [两套登记下都稳定的分支](stable/分支目录.md)，"
           "[全部材料的联合拟合](joint/分支目录.md)，"
           "再看 [严格位置检验](strict/分支目录.md) 和 [同时有位点复核的锚点分支](both/分支目录.md)。"
           "两种取样范围的分支数不能直接比较。每个目录提供树、节点、名称对照和可核对的交叉例子。","",
           "主资料版为 r20261226.20，使用 TEL 0.15。这里单独重算了材料归并和分支证据，"
           "保留原版本以便复查。没有用名录补齐未取样的物种。","",
           "[来源记录](records.tsv) · [取样单位](units.tsv) · [锚点](anchors.tsv) · "
           "[逐枝复核](decisions.tsv) · [13 项反向案例](反向案例.md) · [跨版逐组对照](stability.tsv) · [统计](summary.json)",""]
    for title,keys,scope in [
          ("跨版本复核",SELECTION,"16 份结果按同一条原始记录比较。先固定两种登记各八份全材料分类都保留的成员集合，"
           "再核对其中 Kew 成员是否也在 both 中完整成支。两份树的末端采用扩展登记分区。"
           "1,011 个全材料分支对应 1,009 个不同的锚点分支。这个复核不能扩大到未参与的补充材料。"),
          ("G20–G21　四份研究取样",ALL,"四个核遗传研究共 30,770 条末端记录。严格登记对应后形成 22,006 个单位。"
           "它们包括 20,475 个含 Kew 记录的单位，以及 1,531 个补充单位。"
           "首行取八种树和配对处理的交集，其余各行以 G10 的核位点树为基础，改变补充材料的位置约束。"),
          ("G22　固定锚点，分开看证据",LABELS,"同一棵候选树的五种筛选，只含 Kew 的 20,475 条记录。"
           "未发现反向票的分支可能完全没有外部检验。genetic 还有 94 条与其他发表树的分组交叉。"
           "both 同时满足两套条件。共用材料和位点不算独立重复。")]:
        lines+=["## "+title,"",scope,"","|分支目录|内部枝，根除外|最大直接子支数|条件|",
                "|---|---:|---:|---|"]
        for k in keys:
            r=stats[k]
            lines.append(f"|[{k}]({k}/分支目录.md)|{r['groups']:,}|{r['maximum']:,}|{KIND[k]}|")
        lines.append("")
    lines+=["## 沿着成员查一条分支","",
            "在任意 `nodes.tsv` 查编号。`parent` 指向上一级。`first` 和 `last` 是在该树叶序中的闭区间，"
            "从 1 计数。取 `sample` 非空的行再按该区间截取，即为全部成员。"
            "通过 `units.tsv` 的 `materials` 反查 `records.tsv` 的 `record`。"
            "材料前缀为 `tbm`，合并单位为 `tbu`，全材料分支为 `tbg`，锚点分支为 `tbc`。"
            "同一编号只保证原始记录集合相同，父子关系、证据和覆盖范围仍须随树核对。","",
            "在 `reference.tsv` 查看 `witness` 和 `other` 可定位交叉实例。"
            "`decisions.tsv` 的 `ab` 表示原配对，`ac` 和 `bc` 是两个竞争方向，"
            "`absent` 表示投影不存在，`changed_sister` 指原姊妹支未直接保留，"
            "`unseen` 指没有可用位点，`undecided` 指达不到稳健多数。"
            "判断保留与否请读最后几列。`q1` 不是分支为真的概率。","",
            "Newick 无枝长，内部编号仅标识成员。`names.nwk` 的每个末端含有明确编号，"
            "同名材料仍可辨认。多分叉表示本次条件下未继续细分。",""]
    return "\n".join(lines)


def export(out):
    records,ref=material_table()
    maps=mappings(records)
    save(out,"records.tsv",tsv(records.values()))
    for name,d in zip(("units","anchors"),maps):
        save(out,name+".tsv",tsv(d[k] for k in sorted(d)))
    save(out,"decisions.tsv",tsv(rows(FOLDER/"results/decisions.tsv.gz")))
    save(out,"opposed.tsv",(FOLDER/"opposed/summary.tsv").read_text(encoding="utf-8"))
    stats={}
    memberships={}
    evidence=list(compare())
    save(out,"stability.tsv",tsv(evidence))
    contested(out)
    for key in KIND:
        anchor=key in LABELS
        labels=maps[int(anchor)]
        path=out/"stability.tsv" if key in SELECTION else tree_path(key)
        t=load_tree(key,evidence)
        comp=list(comparison(t,list(labels.values()),ref))
        ensure(len(comp)==473,"incomplete name comparison")
        memberships[key]={k for k in t.pre if k!=t.root and t.children[k]}
        data=dict(tips=len(t.tips),groups=len(memberships[key]),root=t.root,
                  maximum=max(map(len,t.children.values())),source=check_file(path),
                  labels={f:dict(Counter(r["status"] for r in comp if r["rank"]==f))
                          for f in ("order","family")})
        data["crossings"]=conflicts(out/key,comp,t,labels)
        save(out,key+"/nodes.tsv",tsv(checked_nodes(t,labels,anchor)))
        save(out,key+"/reference.tsv",tsv(comp))
        save(out,key+"/tree.nwk",t.newick())
        save(out,key+"/names.nwk",t.newick(tip_labels={k:v["lookup"]+" | "+k for k,v in labels.items()}))
        save(out,key+"/分支目录.md",report(key,t,comp))
        stats[key]=data
        print(key,data["tips"],data["groups"],flush=True)
    if memberships:
        m=memberships
        ensure(m["tested"]<=m["stable"]<=set.intersection(*(m[k] for k in ALL)),"invalid comparison")
        ensure(m["strict"]<=m["joint"],"unexpected strict counterexample")
        ensure(m["both"]==m["genetic"]&m["published"] and m["genetic"]<=m["no_contrary"]<=m["local"],
               "incorrect corroboration filter")
        save(out,"README.md",overview(stats))
    save(out,"summary.json",dump(stats))
    save(out,"SHA256SUMS","".join(f"{check_file(p)}  {p.relative_to(out).as_posix()}\n"
         for p in sorted(out.rglob("*")) if p.is_file() and not p.name.startswith(".") and p.name!="SHA256SUMS"))


def configure(p):
    p.add_argument("terms",nargs="*")
    p.add_argument("--view",choices=KIND,default="joint")
    p.add_argument("--limit",type=int,default=5)
    p.add_argument("--export",action="store_true")
    p.add_argument("--output",type=Path,default=TARGET)
    p.add_argument("--verify",action="store_true")
    p.add_argument("--history",metavar="TBG",help="跨两套登记和八种模型逐项核对原始成员")
    return p


def run(p,a):
    if a.history:
        if a.export or a.verify or a.terms:
            p.error("跨版本核查只接受一个全材料分支号")
        from .systematics.stability import history
        try:
            print(dump(history(a.history)),end="")
        except ValueError as e:
            p.error(str(e))
        return
    if a.export or a.verify:
        if a.terms:
            p.error("导出与查询分开运行")
        if a.export:
            export(a.output)
        if a.verify:
            from tempfile import TemporaryDirectory
            with TemporaryDirectory() as tmp:
                dest=Path(tmp)
                export(dest)
                def hashes(root):
                    return {str(x.relative_to(root)):check_file(x) for x in root.rglob("*")
                            if x.is_file() and not x.name.startswith(".")}
                ensure(hashes(dest)==hashes(a.output),"导出内容与复算结果不一致")
                print("verified")
        return
    if not a.terms or a.limit<0:
        p.error("请输入编号或名称，且限制不得为负")
    try:
        print(dump(query(a.terms,a.view,a.limit)),end="")
    except ValueError as e:
        p.error(str(e))


if __name__=="__main__":
    parser=configure(argparse.ArgumentParser(description="按原始记录、单位、分支或分类名查研究补编"))
    run(parser,parser.parse_args())
