"""Report the coverage-restricted analysis alongside the full-material tree."""
from collections import Counter
from . import DATA,rows,dump,tsv,ensure
from .compare import Crossings,group_audit,signature,alismatales
from .observed import DIR,SIZE,selected
from .tree import Index
from ..validate import read

PUBLISH=DIR/"classification"
ANALYSIS=DIR/"analysis"


def roster(samples,folder=DIR):
    serial=selected(folder)
    items=iter(rows(folder/"register.tsv"))
    for i in range(1,20476):
        s=f"k4-s{i:05d}"
        r=next(items)
        a=samples[s]
        yield dict(record=a["id"],sample=s,ordinal=serial.get(s,""),even=int(r["even"]),odd=int(r["odd"]),
                   status=r["role"],scientific_name=a["scientific_name"],ref_order=a["ref_order"],
                   ref_family=a["ref_family"],flag=a["review_flag"],possible_issues=a.get("possible_issues",""))


def split_audit(t,whole):
    """Compare on exactly the same register. Do not discard the list of original nodes."""
    ensure(t.leaf.keys()<whole.leaf.keys(),"expected a proper restriction")
    identity={k:k for k in t.tips}
    a=t.projected_splits(identity)
    b=whole.projected_splits(identity)
    for side,one,other,origin in (("subset",a,b,t),("complete",b,a,whole)):
        cross=Crossings(other)
        for group,chain in one.items():
            opposite=other.get(group,())
            witness=""
            inside=outside=rest=""
            if not opposite:
                key=next(cross.matches(group),None)
                if key is not None:
                    alt,nodes=cross.pairs[key]
                    witness=nodes[0]
                    inside=min(group&alt)
                    outside=min(alt-group)
                    rest=min(group-alt)
            reduced="tbc"+signature(group)
            ensure(reduced in chain or (side=="complete" and all(origin.n(k)>len(group) for k in chain)),
                   "membership changed without a projection")
            yield dict(side=side,id=reduced,units=len(group),original=",".join(chain),
                       after_pruning=int(reduced not in chain),matching=",".join(opposite),
                       status="shared" if opposite else "crossing" if witness else "compatible",
                       conflict=witness,inside=inside,intruder=outside,other=rest)


def fold_report(folder=DIR):
    probes=[]
    report={}
    for j in range(2):
        source=folder/"analysis"/("half"+str(j))
        summary=read(source/"summary.json")
        probes.append({r["split_sha256"]:int(r["passes_all"]) for r in rows(source/"edges.tsv.gz")
                       if r["representative"]=="1"})
        report["fold"+str(j)]={k:summary[k] for k in ("training","test","representatives","robust_heldout",
                                                       "heldout","denominator")}
    a,b=probes
    shared=a.keys()&b.keys()
    report.update(shared=len(shared),pass_both=sum(a[k] and b[k] for k in shared))
    return report


def info(summary,folds,labels,cross):
    return dict(release="g20261226.14",claim="fit.g14",scope="Kew 4.0 的 353 个核基因座位。内群材料在每个交替半集均出现至少 89 次。",
                selection=summary,tests=folds,reference={f:Counter(r["status"] for r in labels if r["field"]=="ref_"+f)
                                                        for f in ("family","order")},
                comparison={f:Counter(r["status"] for r in cross if r["side"]==f)
                            for f in ("subset","complete")})


def label_table(t,metadata,ref):
    return [r for name in ("ref_order","ref_family") for r in group_audit(t,metadata,ref,name)]


def products(c):
    base=Index(rows(PUBLISH/"hierarchy.tsv.gz"))
    decision=list(rows(PUBLISH/"decisions.tsv.gz"))
    previous=Index(rows(DATA/"inference/hierarchy.tsv.gz"))
    roster_all=list(roster(c.samples["kew4"]))
    metadata={r["record"]:c.samples["kew4"][r["sample"]] for r in roster_all if r["ordinal"]}
    ensure(len(metadata)==SIZE and metadata.keys()==base.leaf.keys(),"subset material links")
    labels=label_table(base,metadata,c.ref)
    differences=list(split_audit(base,previous))
    detail=info(read(PUBLISH/"summary.json"),fold_report(),labels,differences)
    detail["alismatales"]=alismatales(base,metadata)
    from .masking import audit as masking
    gap,components,links,solutions,people=masking(base,previous)
    detail["masking"]=gap
    ensure(gap["first"]==detail["comparison"]["subset"].get("crossing",0)
           and gap["second"]==detail["comparison"]["complete"].get("crossing",0),"conflict counts differ")
    if links:
        yield "components.tsv",tsv(components)
        yield "crossings.tsv",tsv(links)
        yield "minimum.tsv",tsv(solutions)
        yield "implicated.tsv",tsv({**r,**{field:metadata[r["record"]][field]
              for field in ("sample","scientific_name","ref_order","ref_family")}} for r in people)
    symbols={k:r["scientific_name"]+" | "+r["sample"]+" | "+k for k,r in metadata.items()}
    yield "material.tsv",tsv(roster_all)
    yield "groups.tsv",tsv(base.records.values())
    yield "g14.nwk",base.newick()
    yield "names.nwk",base.newick(tip_labels=symbols)
    yield "decisions.tsv",tsv(decision)
    yield "compare-g10.tsv",tsv(differences)
    yield "labels.tsv",tsv(labels)
    yield "summary.json",dump(detail)
    yield "README.md",guide(detail,labels,roster_all)


def guide(report,labels,register):
    a=report["selection"]
    b=report["tests"]
    shared=report["comparison"]["subset"]
    group=next(r for r in labels if r["label"]=="Alismatales")
    target=next(r for r in register if r["sample"]=="k4-s00082")
    gap=report["masking"]
    lines=["# G14　高覆盖材料的独立重建","",
           f"20,475 份内群材料中，{a['units']:,} 份在两个交替半集中各自出现至少 89 次。"
           f"重建后保留 **{a['kept']:,} 个非根内部组**。另 {a['eligibility_omitted']:,} 份继续保留在全材料版。"
           "少观测的材料没有被判错，入选也不能保证任何四份材料都同现。","",
           "[全部分组](groups.tsv) · [登记与出现次数](material.tsv) · [学名树](names.nwk) · "
           "[ID 树](g14.nwk) · [逐枝判据](decisions.tsv) · [汇总](summary.json)","",
           "## 两个方向分别检验","",
           "| 训练基因数 | 留出基因数 | 通过的分组 | 留出同向四元组数 | 总机会 |",
           "|---:|---:|---:|---:|---:|"]
    for j in (0,1):
        r=b["fold"+str(j)]
        lines.append(f"| {r['training']} | {r['test']} | {r['robust_heldout']:,} | {r['heldout']:,} | {r['denominator']:,} |")
    lines.extend(["",f"两棵训练树共享 {b['shared']:,} 个非根内部组，其中 {b['pass_both']:,} 个在两个方向都通过。"
        "之后还要检查全量树、单个基因和预定区块撤回、根位置、其他核研究在登记交集上的反例。"
        "入选用到了两半的出现信息。两次检验共用数据。","",
        "## 与全样本 G10 对照","",
        f"把 G10 限制在同样的 {a['units']:,} 份材料后，G14 保留组中有 {shared.get('shared',0):,} 个也在投影中出现，"
        f"{shared.get('crossing',0):,} 个有明确交叉，{shared.get('compatible',0):,} 个没有交叉但未显示。"
        "投影压缩一条链时保留原 ID。`after_pruning=1` 表示原组还包含被排除的材料。","",
        "[双向比对与交叉三叶](compare-g10.tsv) · [名称对照](labels.tsv)","",
        f"两侧共 {gap['crossings']} 对交叉，分布在 {gap['components']} 个不重叠的材料范围。"
        f"若只为检验分歧而临时遮去少量材料，最少要遮去 {gap['minimum']} 份，满足这个最小数共有 {gap['alternatives']} 种方案。"
        f"其中 {gap['essential']} 份材料在每种最小方案中都出现。相容只说明没有明确交叉，不代表两棵树完全一致。"
        "该检验不更改任何材料或分组，也没有诊断材料是否正确。","",
        "[交叉三部分](crossings.tsv) · [各组范围](components.tsv) · [每组最小方案](minimum.tsv) · [涉及材料](implicated.tsv)","",
        f"按 APG V 名称定位的泽泻目有 {group['n']} 个末端，对照结果为 `{group['status']}`。"
        f"编号 `k4-s00082` 的两个出现次数为 {target['even']} 和 {target['odd']}，处理为 `{target['status']}`。"
        "名称只用于对照。","","```sh",".venv/bin/python -m tibo dense 泽泻目 --limit 10",
        ".venv/bin/python -m tibo dense k4-s00082","```",""])
    return "\n".join(lines)
def query(q,term=None,offset=0,limit=40,members=False):
    import json
    from .domain_query import verified
    from .reference import Reference
    ensure(offset>=0 and 1<=limit<=500,"page size must be 1..500, offset nonnegative")
    checked=set()
    def source(p):
        if p not in checked:
            verified(q,p)
            checked.add(p)
        return p
    report=read(source(PUBLISH/"summary.json"))
    tree=Index(rows(source(PUBLISH/"hierarchy.tsv.gz")))
    source(DIR/"register.tsv")
    labels={r["sample"]:json.loads(r["detail"]) for r in q.select(
                "SELECT sample,detail FROM material WHERE study='kew4'")}
    allrows=list(roster(labels))
    by_id={r["record"]:r for r in allrows}
    by_name={r["sample"]:r for r in allrows}
    ensure(len(by_id)==len(by_name)==20475 and
           {k for k,v in by_id.items() if v["ordinal"]}==tree.leaf.keys(),"wrong coverage register")
    ref=Reference()
    values={k:labels[by_id[k]["sample"]] for k in tree.tips}
    groups=label_table(tree,values,ref)
    if not term:
        for i in range(2):
            for f in ("summary.json","edges.tsv.gz"):
                source(ANALYSIS/f"half{i}"/f)
        previous=Index(rows(source(DATA/"inference/hierarchy.tsv.gz")))
        from .masking import audit as masking
        return dict(**info(report,fold_report(),groups,list(split_audit(tree,previous))),
                    masking=masking(tree,previous)[0])
    def page(terms):
        return dict(total=len(terms),offset=offset,limit=limit,records=[by_id[x] for x in terms[offset:offset+limit]])
    result=dict(release="g20261226.14",scope="已筛选的共同观测子集。缺测只影响本版入选，名称用于检索。")
    if term in ("omitted","restricted"):
        result["selection"]=term
        result["members"]=page([k for k,v in by_id.items() if v["status"]==term])
        return result
    decisions=list(rows(source(PUBLISH/"decisions.tsv.gz")))
    record=by_id.get(term) or by_name.get(term)
    decision=next((r for r in decisions if term in (r["node"],r["id"])),None)
    node=tree.root if term in ("root",tree.records[tree.root]["source"]) else (
        term if term in tree.records else next((k for k,r in tree.records.items() if r["source"]==term),None))
    if not (node or decision or record):
        possible=set(q.terms(term))
        named=[r for r in groups if r["label"] in possible]
        if named:
            ensure(len(named)==1,"multiple label comparisons")
            entry=named[0]
            result["label"]=entry
            ids=[k for k,r in by_id.items() if r[entry["field"]]==entry["label"]]
            result["omitted"]=sum(not by_id[k]["ordinal"] for k in ids)
            result["observed"]=page([k for k in ids if by_id[k]["ordinal"]])
            if entry["status"]!="clade":
                return result
            node=entry["mrca"]
            decision=next((r for r in decisions if r["id"]==node),None)
        else:
            matches=q.search(term)
            hit=[r for r in matches["sampled"] if r["study"]=="kew4"]
            ensure(len(hit)==1 and not hit[0].get("review_flag") and not hit[0].get("possible_issues")
                   and len(matches["uses"])<=1 and hit[0]["name_status"] in ("accepted","synonym"),
                   "no unique unflagged occurrence in G14, try a Kew or tbm identifier")
            record=by_name[hit[0]["sample"]]
    if record:
        result["material"]=record
        from .masking import audit as masking
        previous=Index(rows(source(DATA/"inference/hierarchy.tsv.gz")))
        entry=next((r for r in masking(tree,previous)[-1] if r["record"]==record["record"]),None)
        if entry:
            result["sensitivity"]=dict(**entry,scope="与 G10 在共同材料上的最小遮蔽情景。仅作拓扑敏感性诊断。")
        if not record["ordinal"]:
            result["status"]="omitted"
            return result
        node=record["record"]
    if decision:
        result["tests"]=decision
        if decision["decision"]!="retained":
            result["status"]="unresolved"
            if members:
                original=Index(rows(source(ANALYSIS/"full/candidate.tsv.gz")))
                result["candidate_members"]=page([by_name[s]["record"] for s in original.descendants(decision["node"])])
            return result
        node=decision["id"]
    ensure(node and node in tree.records,"unknown branch")
    result.update(status="observed" if record else "retained",node=tree.records[node],
                  ancestors=tree.path(node)[:-1],children_total=len(tree.children[node]))
    if members:
        result["members"]=page(tree.descendants(node))
    else:
        result.update(offset=offset,limit=limit,children=[tree.records[k] for k in tree.children[node][offset:offset+limit]])
    return result
