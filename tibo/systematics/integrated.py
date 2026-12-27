"""Expose the all-unit classifications separately from the original anchor hierarchy."""
from collections import Counter,defaultdict
from . import DATA,rows,tsv,dump,ensure
from .tree import Index
from .compare import signature
from .extent_view import entry
from .panels import PANELS
from ..validate import read


BASES=("g10",)
JOINT_BASES=("g10",)
BUNDLES={"bundled":"wide","guarded":"guarded","combined":"compatible"}
VIEWS={"strict":"extensions","conditional":"screened","compatible":"compatible",**dict.fromkeys(BUNDLES,"bundled")}


def view_path(basis,view):
    if view=="jointfit":
        ensure(basis in JOINT_BASES,"unavailable joint fit")
        return DATA/"jointfit"/basis/"comparison"
    return DATA/VIEWS[view]/basis/BUNDLES.get(view,"")


def samples(c):
    items=defaultdict(list)
    for r in map(entry,rows(DATA/"extent/roster.tsv.gz")):
        raw=c.samples[r["study"]][r["sample"]]
        ensure(raw["id"]==r["record"],"occurrence identity changed")
        items[r["unit"]].append(raw)
    for u in sorted(items):
        data=items[u]
        labels=sorted({r["scientific_name"] for r in data})
        def tag(key):
            values={r[key] for r in data}
            return values.pop() if len(values)==1 else ""
        def mentions(key):
            return ",".join(sorted({r[key] for r in data if r[key]}))
        yield dict(unit=u,lookup=" / ".join(labels),names=len(labels),records=len(data),
                   orders=mentions("ref_order"),families=mentions("ref_family"),
                   accepted_id=tag("accepted_id"),ref_order=tag("ref_order"),ref_family=tag("ref_family"),
                   issues=int(any(r.get("review_flag") or r.get("possible_issues") for r in data)),
                   anchor=next((r["sample"] for r in data if r["sample"] in c.samples["kew4"]),""))


def annotated(tree,roster):
    for i,k in enumerate(tree.pre,1):
        r=tree.records[k]
        u=r["sample"]
        recs=[m for x in tree.descendants(k) for m in roster[x]["materials"].split(",")]
        ensure(int(r["units"])==tree.n(k) and len(recs)==int(r["occurrences"]) and
               k==("tbu" if u else "tbg")+signature(recs),"wrong all-unit identity")
        first,last=tree.bounds[k]
        yield dict(**r,position=i,depth=tree.depth[k],children=len(tree.children[k]),
                   first_tip=first+1,last_tip=last+1,kind="unit" if u else
                   "root" if k==tree.root else "supplemental" if r["endpoint"]=="P" else "universal")


def comparison(tree,mapping,reference):
    """Classify a name on its informative projection. Never feed the result back."""
    for field in ("order","family"):
        unit={r["unit"]:r["ref_"+field] for r in mapping if r["ref_"+field]}
        partial=Counter()
        conflict=Counter()
        for r in mapping:
            key="families" if field=="family" else "orders"
            if not r["ref_"+field] and r[key]:
                (conflict if "," in r[key] else partial).update(r[key].split(","))
        group=defaultdict(list)
        for u,value in unit.items():
            group[value].append(u)
        total={}
        for v in reversed(tree.pre):
            if tree.children[v]:
                total[v]=sum(total[k] for k in tree.children[v])
            else:
                total[v]=int(tree.records[v]["sample"] in unit)
        for r in reference:
            if r["rank"]!=field:
                continue
            members=group[r["name"]]
            n=len(members)
            root=tree.mrca(members) if n else ""
            observed=total[root] if n else 0
            size=tree.n(root) if n else 0
            crossing=""
            example=""
            if observed>n:
                ids=set(members)
                for v in tree.children[root]:
                    active={u for u in tree.descendants(v) if u in unit}
                    if active&ids and active-ids:
                        crossing=v
                        example=min(active-ids)
                        break
            status=("no_unanimous_label" if not n and partial[r["name"]]+conflict[r["name"]] else
                    "unseen" if not n else "singleton" if n==1 else "no_context" if n==len(unit) else
                    "crossing" if crossing else "unresolved" if observed>n else
                    "full" if size==n else "projected")
            yield dict(rank=field,name=r["name"],zh=r["zh"],status=status,known=len(unit),members=n,
                       partial=partial[r["name"]],disputed=conflict[r["name"]],
                       mrca=root,units=size,other_known=observed-n,unknown=size-observed,
                       witness=crossing,other=example)


def trees(basis):
    for view in VIEWS:
        yield view,Index(rows(view_path(basis,view)/"hierarchy.tsv.gz"))


def all_trees(basis):
    # The prior comparisons use exactly the six independent placement models.
    yield from trees(basis)
    if basis in JOINT_BASES:
        yield "jointfit",Index(rows(view_path(basis,"jointfit")/"hierarchy.tsv.gz"))


def data(c,basis):
    labels=list(samples(c))
    roster={r["sample"]:r for r in rows(DATA/"extent/units.tsv.gz")}
    reference=list(c.ref.table())
    symbols={r["unit"]:r["lookup"]+" | "+r["unit"] for r in labels}
    for view,t in all_trees(basis):
        ensure(set(t.tips)==symbols.keys()==roster.keys(),"incomplete expanded register")
        nodes=list(annotated(t,roster))
        if view=="compatible":
            stability={r["id"]:r for r in rows(DATA/"compatible"/basis/"sensitivity.tsv.gz")}
            for r in nodes:
                if r["kind"]=="universal":
                    test=stability[r["id"]]
                    ensure(test["compatible"]=="retained","missing study support")
                    if test["strict"]=="0":
                        r["kind"]="compatible_after_withdrawal" if test["all_modes"]=="1" else "compatible"
        if view in BUNDLES:
            comparison_file=DATA/"bundled"/basis/"comparison.tsv.gz"
            phase={x["id"]:x for x in rows(comparison_file)}
            for r in nodes:
                if r["kind"]=="universal":
                    rec=phase[r["id"]]
                    level=rec[BUNDLES[view]]
                    ensure(level in {"baseline","anchored"},"incorrect result in bundle summary")
                    if level=="anchored":
                        r["kind"]="co_insertion"
                    elif rec["wide"]!="baseline":
                        r["kind"]="independent_withdrawals" if rec["guarded"]=="baseline" else "compatible"
        if view=="jointfit":
            for r in nodes:
                if r["kind"] in {"universal","supplemental"}:
                    r["kind"]="joint_fit"
        tests=list(comparison(t,labels,reference))
        ensure(len(tests)==473,"missing post-hoc references")
        yield view,t,nodes,tests,symbols


def index(db,save,c):
    save(db,"integrated_labels",samples(c),"unit",("names","records","issues"))
    def objects(kind):
        for basis in BASES:
            for view,t,nodes,tests,symbols in data(c,basis):
                for r in nodes if kind=="nodes" else tests:
                    yield dict(basis=basis,model=view,**r)
    save(db,"integrated_nodes",objects("nodes"),"basis,model,id",
         ("units","occurrences","position","depth","children","first_tip","last_tip"))
    db.execute("CREATE INDEX integrated_parent ON integrated_nodes(basis,model,parent,position)")
    db.execute("CREATE INDEX integrated_tip ON integrated_nodes(basis,model,first_tip,last_tip)")
    save(db,"integrated_names",objects("tests"),"basis,model,rank,name",
         ("known","members","partial","disputed","units","other_known","unknown"))


def validate_index(db):
    for basis in BASES:
        for view,t in all_trees(basis):
            values=db.execute("select id,parent,sample,units,endpoint,anchor,position,first_tip,last_tip from "
                    "integrated_nodes where basis=? and model=? order by position",(basis,view))
            for i,(v,r) in enumerate(zip(t.pre,values,strict=True),1):
                rec=t.records[v]
                ensure(tuple(r)==(v,t.parent[v],rec["sample"],t.n(v),rec["endpoint"],rec["anchor"],i,
                                  t.bounds[v][0]+1,t.bounds[v][1]+1),"expanded index changed")
            n,=db.execute("select count(*) from integrated_names where basis=? and model=?",(basis,view)).fetchone()
            ensure(n==473,"missing reference comparisons")
    ensure(db.execute("select count(*) from integrated_labels").fetchone()[0]==22729,
           "incomplete unit label table")


def products(c):
    labels=list(samples(c))
    yield "units.tsv",tsv(labels)
    results={}
    for basis in BASES:
        ext=DATA/"extensions"/basis
        config=read(ext/"summary.json")
        checks=read(DATA/"screened"/basis/"summary.json")
        runs=[]
        for item in config["representatives"]:
            label=item["label"]
            base=DATA/"mobile"/basis/("" if label=="solution" else label)
            for panel in PANELS:
                s=read(base/panel/"summary.json")
                runs.append(dict(fit=label,**{k:s[k] for k in ("panel","ingroup","queries","loci","scans",
                                 "moves","changes","final_ties","tested","first","last","gain")}))
        yield basis+"/mobile.tsv",tsv(runs)
        yield basis+"/anchors.tsv",tsv(rows(ext/"anchors.tsv.gz"))
        yield basis+"/decisions.tsv",tsv(rows(ext/"hull-decisions.tsv.gz"))
        yield basis+"/choices.tsv",tsv(dict(fit=r["label"],**x) for r in config["representatives"]
                                       for x in rows(ext/(r["label"]+"-choices.tsv.gz")))
        yield basis+"/proposals.tsv",tsv(proposals(basis))
        other=DATA/"compatible"/basis
        agreement=read(other/"summary.json")
        yield basis+"/compatible/decisions.tsv",tsv(rows(other/"compatible-decisions.tsv.gz"))
        yield basis+"/compatible/profiles.tsv",tsv(dict(fit=r["label"],**x) for r in config["representatives"]
                                               for x in rows(other/(r["label"]+"-profiles.tsv.gz")))
        yield basis+"/compatible/sensitivity.tsv",tsv(rows(other/"sensitivity.tsv.gz"))
        bundle=DATA/"bundled"/basis
        report=read(bundle/"summary.json")
        yield basis+"/assumptions.tsv",tsv(rows(bundle/"comparison.tsv.gz"))
        for view,choice in BUNDLES.items():
            source=bundle/choice
            for key in ("decisions","baseline","dependence"):
                yield basis+"/"+view+"/"+key+".tsv",tsv(rows(source/(key+".tsv.gz")))
            for kind in ("groups","units"):
                yield basis+"/"+view+"/"+kind+".tsv",tsv(dict(fit=f["label"],**x) for f in report["modes"][choice]["fits"]
                         for x in rows(source/(f["label"]+"-"+kind+".tsv.gz")))
        from .score_review import products as score_products
        for file,body in score_products(basis,labels):
            yield basis+"/compromise/"+file,body
        views={}
        for mode,t,nodes,tests,symbols in data(c,basis):
            prefix=basis+"/"+mode+"/"
            if mode=="jointfit":
                for item in ("decisions","comparisons","witnesses"):
                    yield prefix+item+".tsv",tsv(rows(view_path(basis,mode)/(item+".tsv.gz")))
            if mode in BUNDLES:
                from .bundle_report import impact,report as dependency_guide
                impact_table=list(impact(view_path(basis,mode)))
                yield prefix+"impact.tsv",tsv(impact_table)
                yield prefix+"假设影响.md",dependency_guide(basis,mode,t,labels,impact_table)
            yield prefix+"tibo.tsv",tsv(nodes)
            yield prefix+"tibo.nwk",t.newick()
            yield prefix+"tibo-names.nwk",t.newick(tip_labels=symbols)
            yield prefix+"references.tsv",tsv(tests)
            from .label_sensitivity import review
            yield prefix+"conflicts.tsv",tsv(review(t,labels,tests))
            yield prefix+"分支目录.md",guide(basis,mode,t,nodes,tests,labels)
            views[mode]=dict(nodes=len(nodes),internal=len(nodes)-len(t.tips)-1,
                units=len(t.tips),occurrences=int(nodes[0]["occurrences"]),largest_fan=max(r["children"] for r in nodes),
                families=dict(Counter(x["status"] for x in tests if x["rank"]=="family")),
                orders=dict(Counter(x["status"] for x in tests if x["rank"]=="order")))
        ensure(views["compatible"]["internal"]==agreement["modes"]["compatible"]["retained"] and
               views["strict"]["internal"]+agreement["additional"]==views["compatible"]["internal"],
               "incorrect totals in compatible version")
        ensure(all(views[view]["internal"]==report["modes"][choice]["retained"] for view,choice in BUNDLES.items()),
               "incorrect co-insertion totals")
        results[basis]=dict(overview=views,anchors=config,conditional=checks,agreement=agreement,bundled=report)
        if basis in JOINT_BASES:
            result=read(view_path(basis,"jointfit")/"summary.json")
            ensure(result["groups"]==views["jointfit"]["internal"],"joint fit mismatch")
            results[basis]["jointfit"]=result
    yield "summary.json",dump(results)
    yield "README.md",overview(results)


def proposals(basis):
    for r,s in zip(rows(DATA/"conditional"/basis/"decisions.tsv.gz"),
                   rows(DATA/"screened"/basis/"decisions.tsv.gz"),strict=True):
        ensure(r["id"]==s["id"] and r["decision"]==s["preliminary"],"supplement group mismatch")
        yield dict(**{k:v for k,v in r.items() if k!="decision"},preliminary=s["preliminary"],
                   move_failures=s["failures"],decision=s["decision"])
def safe(s):
    return s.replace("|"," / ").replace("\n"," ")


def guide(basis,mode,t,nodes,tests,labels):
    conditional=mode=="conditional"
    label={"jointfit":"四情景联合搜索","conditional":"有条件补充","strict":"严格","compatible":"研究间相容",
           "bundled":"宽范围共边","guarded":"独立撤源共边","combined":"相容共边"}[mode]
    command=" --bundled "+BUNDLES[mode] if mode in BUNDLES else " --"+mode if mode!="strict" else ""
    query="jointfit 组号 --basis "+basis if mode=="jointfit" else "integrated 组号 --basis "+basis+command
    assumption={"bundled":"保留各研究和处理允许的原始位置。","guarded":"每份材料允许独立撤去一项多来源信息，再对仍相容的位置取并。",
                "combined":"每种处理中只取支持集合不受严格支配的位置。"}.get(mode,"")
    names={r["unit"]:r["lookup"] for r in labels}
    anchor={r["unit"] for r in labels if r["anchor"]}
    context={r["unit"]:r["ref_order"] for r in labels if r["ref_order"]}
    extra=sum(r["kind"]=="supplemental" for r in nodes)
    known={r["mrca"]:[] for r in tests if r["status"]=="full"}
    for x in tests:
        if x["status"]=="full":
            known[x["mrca"]].append(x["zh"] or x["name"])
    lines=[f"# {basis.upper()} 全材料分支目录 · {label}版","",
        f"共 {len(t.tips):,} 个登记单位，{len(nodes)-len(t.tips)-1:,} 个非根分组。"
        f"根直接连到 {len(t.children[t.root]):,} 个子项。最上层的多叉反映成员边界未定，不能据此推断同时分化。","",
        ("固定锚材料的候选二叉树，让补入材料共同参与计分。交集取自每种情景的全部相同投影解。"
         "另须通过锚材料、纯补入组和其他核树的核查。搜索停在没有单叶改进的树上。"
         "条件与逐份独立补位不同。[筛选](decisions.tsv) · [旧组去留](comparisons.tsv) · [交叉三叶](witnesses.tsv)")
        if mode=="jointfit" else
        (assumption+f"以下结果假设 {extra} 个纯补入组成立，每个最外层组必须接在一条原边上。"
         "“依赖共边”指撤去这个条件后分组不再必然。多个分组可以依赖同一份证据。"
         "[假设影响](假设影响.md) · [共边交集](groups.tsv) · [各单位位置](units.tsv) · [逐组假设](dependence.tsv) · "
         "[未假设共边](baseline.tsv) · [全部决定](decisions.tsv)") if mode in BUNDLES else
        f"下表中 {extra} 组只含补入单位，需额外的固定位置与重新落边检验。" if conditional else
        ("逐种处理组合，位置获支持的研究集合不能被另一处严格包含。"
         "“撤源仍在”指该增补在每种单撤试验都出现，未排除共同数据或系统偏差。"
         "[候选集](profiles.tsv) · [撤去单项来源](sensitivity.tsv) · [分组决定](decisions.tsv)") if mode=="compatible" else
        "只收录独立补入模型下所有位置选择和全部并列骨架一致、且没有其他核树明确交叉的分组。",
        "每行的数值均按登记单位计。参考目按所有记录同意的目名统计。首末样本用于定位，不能当作祖先。"
        "表内只列与完整成员集完全相同的参考名称。", "",
        "[逐节点父子表](tibo.tsv) · [全部名称检验](references.tsv) · [逐项交叉诊断](conflicts.tsv) · [带标签 Newick](tibo-names.nwk) · "
        "[补入候选](../proposals.tsv) · [原始登记](../../../extent/records.tsv)","",
        f"用 `.venv/bin/python -m tibo {query}"+
        "` 取路径、子项和证据。用 `--members` 分页列成员。","",
        "| 分组 | 单位 | 补入 | 子项 | 条件 | 参考目 | 同集参考名 | 首末材料 |",
        "|---|---:|---:|---:|---|---|---|---|"]
    for r in nodes:
        if not r["children"]:
            continue
        k=r["id"]
        ids=t.descendants(k)
        extra=sum(x not in anchor for x in ids)
        scope=sorted({context[x] for x in ids if x in context})
        printed="、".join(scope) if len(scope)<=2 else f"{len(scope)} 目"
        display=safe(names[ids[0]])+" … "+safe(names[ids[-1]])
        exact=safe("、".join(known.get(k,())))
        kind={"joint_fit":"联合搜索","supplemental":"边内条件","root":"根","universal":"严格",
              "compatible":"相容","compatible_after_withdrawal":"相容，撤源仍在",
              "co_insertion":"依赖共边","independent_withdrawals":"独立撤源仍在"}[r["kind"]]
        lines.append(f"| `{k}` | {len(ids)} | {extra} | {r['children']} | {kind} | {printed} | {exact} | {display} |")
    return "\n".join(lines)+"\n"


def overview(results):
    lines=["# 全核研究登记单位的分类","",
        "一片叶是一个登记单位。每个单位包含一至四份有共同身份依据的研究记录。不同单位可能属于同一物种。"
        "先用遗传资料拟合分组，再附名称。[单位索引](units.tsv)和[逐份材料](../extent/records.tsv)可互查。","",
        "同一批样本可以有两个层面的结论。骨架回答已测锚材料之间的亲缘关系，"
        "严格全材料树要求连后来补入的成员边界也稳定。后者出现多叉时请回看前者。",""]
    for key in reversed(results):
        r=results[key]
        meta=r["overview"]["strict"]
        proof=r["anchors"]
        screened=r["conditional"]
        agreement=r["agreement"]
        bundles=r["bundled"]["modes"]
        ref="inferred" if key=="g10" else "backbone"
        lines.extend([f"## {key.upper()} 骨架",""])
        if "jointfit" in r:
            joint=r["jointfit"]
            lines.extend([f"[固定二叉骨架后联合放置补入单位]({key}/jointfit/分支目录.md)得到 {joint['groups']:,} 个组。"
                          f"其中 {joint['additional']:,} 个未列入此前六种方案。联合搜索只检验指定起点和权重下的局部最优。"
                          f"[各模型旧组的去留]({key}/jointfit/comparisons.tsv)另列，不能把组数增加当作精度提高。",""])
        lines.extend([
            f"{len(proof['representatives'])} 个全量最优代表，{meta['units']:,} 个材料单位，"
            f"{meta['occurrences']:,} 份来源记录。严格版有 {meta['internal']:,} 个非根内部组，"
            f"条件版另收 {screened['conditional']:,} 组，涉及 {screened['members']:,} 个不同的补入单位。","",
            f"逐来源比较可用位置后，[相容版]({key}/compatible/分支目录.md)在严格版外另得 "
            f"{agreement['additional']:,} 组，其中 {agreement['new_in_all']:,} 组在逐一撤去一种补位信息时仍保留。"
            "这项检验维持骨架与交叉检查，至少保留一种信息。相容版与边内条件版各自独立列出。","",
            f"如果再假定纯补入组各自共边，[宽范围]({key}/bundled/分支目录.md)有 {bundles['wide']['retained']:,} 组，"
            f"[各单位独立撤源]({key}/guarded/分支目录.md)有 {bundles['guarded']['retained']:,} 组，"
            f"[研究间相容]({key}/combined/分支目录.md)有 {bundles['compatible']['retained']:,} 组。"
            f"[分组对各条件的依赖]({key}/assumptions.tsv)区分了原有组、共边才出现的组、和纯补入组。","",
            f"[多来源分数折中]({key}/compromise/README.md)检查各研究的次优位置能否在加权后胜出。"
            "表内列出假设范围变化后各组的去留。","",
            f"[骨架](../{ref}/分支目录.md) · [严格全材料分支]({key}/strict/分支目录.md) · "
            f"[条件分支]({key}/conditional/分支目录.md) · [否决记录]({key}/decisions.tsv) · "
            f"[补入候选]({key}/proposals.tsv) · [移动核验]({key}/mobile.tsv)","",
            "| 参考层级 | 同集 | 去除无一致标签单位后同集 | 单个 | 未解 | 交叉 | 仅不完整标签 | 未见 |",
            "|---|---:|---:|---:|---:|---:|---:|---:|"])
        for field,display in (("families","科"),("orders","目")):
            d=meta[field]
            lines.append("| "+display+" | "+" | ".join(str(d.get(k,0)) for k in
                   ("full","projected","singleton","unresolved","crossing","no_unanimous_label","unseen"))+" |")
        lines.extend(["",f"[逐名称证据]({key}/strict/references.tsv)按所有来源记录的参考标签一致性计算。"
                      "去掉无法一致标注的材料只用于此表。交叉列出可定位的反例，多叉本身不计反例。",""])
    lines.extend(["## 如何使用","",
        "- `tibo integrated root` 查询严格全材料树。给多个材料号可查最小共同组。"
        "附加 `--conditional` 进入边内条件版，`--compatible` 进入研究间相容版。检验共边时使用 `--bundled wide`、`--bundled guarded` 或 `--bundled compatible`。用 `--members` 列成员，`--newick` 导出子树。",
        "- `tibo integrated 泽泻目` 对比参考名称与分组。名称没有进入建树、补位或筛选。",
        "- `tibo placements c22-limn2cly19018` 逐处理查询材料位置。"
        "`tibo placements i10-n00092 --basis g10` 查询原始骨架分支的必入、可入和跨界单位。附加 `--compatible` 可看收窄后的可用位置。","",
        "以上示例在项目目录运行，`tibo` 代表 `.venv/bin/python -m tibo`。目录内每版使用同一规则生成永久记录集标识。"
        "拓扑、处理或证据发生变化时需同时保留发布号和标识。"])
    return "\n".join(lines)+"\n"
