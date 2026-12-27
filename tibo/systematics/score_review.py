"""Exact study-score sensitivity, with reversible links to the published register."""
from fractions import Fraction
from . import DATA,check_file,rows,tsv,ensure
from .insertion import unpack,packed
from .panels import PANELS
from .compromise import dot
from ..validate import read

SCORE="compromise"


def inventory(basis,folder):
    for p in sorted(folder.rglob("*")):
        if p.is_file() and p.name!="inventory.tsv" and not p.name.startswith("."):
            yield dict(basis=basis,file=p.relative_to(folder).as_posix(),digest=check_file(p))


def check_inventory(basis,folder):
    ensure((folder/"inventory.tsv").read_text()==tsv(inventory(basis,folder)),"score evidence index drift")


def declare(doc,name,source,evidence):
    """Bind the analysis and all its individual tables as a TEL evidence record."""
    from ..inference_science import resource
    base=DATA/SCORE/name
    check_inventory(name,base)
    info=read(base/"fits/summary.json")
    outcomes=info["outcomes"]
    missing=outcomes["pareto_wide"]["strict_lost"]
    key="ev.scores"+name[1:]
    evidence(doc,key,source,"data/compromise/"+name+" · tools/compromise_scores.py · tools/compromise_groups.py",
        (f"加上全量分数各自未支配的折中位置及撤源结果后，严格层有 {missing:,} 组不再必然。"
         "权重仅用于敏感性分析。保留不同条件的原声明。",
         f"Adding full-panel Pareto placements, including single-source withdrawal, removes the guarantee "
         f"for {missing:,} strict groups. Weight sensitivity only. Original claims have their own scope."),
         extraction="programmatic",stance="context")
    entry=base/"inventory.tsv"
    doc["evidence"][-1]["records"]=[dict(**resource(entry),column="basis",equals=name,rows=sum(1 for _ in rows(entry)))]
    doc["extensions"][-1]["evidence"].append(key)


def changed(r):
    return any(int(r[k]) for k in ("promoted","discarded","unsupported","new_primary","add_positive","add_pareto"))


def endpoint_changes(basis,path):
    for original,filename,variants in (
        ("strict",DATA/"extensions"/basis/"hierarchy.tsv.gz",("positive_wide","pareto_wide")),
        ("compatible",DATA/"compatible"/basis/"hierarchy.tsv.gz",("positive","pareto"))):
        source={r["id"]:r for r in rows(filename) if r["parent"] and not r["sample"]}
        for variant in variants:
            new={r["id"]:r for r in rows(path/(variant+"-hierarchy.tsv.gz")) if r["parent"] and not r["sample"]}
            ensure(new.keys()<=source.keys(),"expanded placement range added a group")
            for k,old in source.items():
                after=new[k]["endpoint"] if k in new else ""
                if after!=old["endpoint"]:
                    yield dict(id=k,anchor=old["anchor"],original=original,model=variant,previous=old["endpoint"],
                               now=after,decision="retained" if after else "unresolved")


def products(basis,labels):
    folder=DATA/SCORE/basis
    check_inventory(basis,folder)
    d=folder/"fits"
    info=read(d/"summary.json")
    names={r["unit"]:r["lookup"] for r in labels}
    out=[]
    for fit in info["fits"]:
        key=fit["label"]
        for r in rows(d/(key+"-options.tsv.gz")):
            if changed(r):
                out.append(dict(fit=key,name=names[r["unit"]],**r))
    yield "changes.tsv",tsv(out) if out else "fit\tname\tunit\n"
    changes=list(endpoint_changes(basis,d))
    yield "endpoints.tsv",tsv(changes) if changes else "id\tanchor\toriginal\tmodel\tprevious\tnow\tdecision\n"
    yield "frontier.tsv",tsv(dict(fit=fit["label"],**r) for fit in info["fits"]
                            for r in rows(d/(fit["label"]+"-frontier.tsv.gz")))
    yield "comparison.tsv",tsv(rows(d/"comparison.tsv.gz"))
    yield "README.md",guide(basis,info,out,changes)


def guide(basis,info,changes,ends):
    body=[f"# {basis.upper()} · 多项研究给出的最优位置不同，分组还能保留吗","",
          "同一份补入材料有多个研究记录时，按每种研究处理分别给每个原始位置计分。差值 0 是该研究的最高分。"
          "所有处理组合分开，不能混成独立重复。每次每个研究恰选一种处理。","",
          "- 指标只记一个研究是否把该位置列为最优。比较各位置的支持集合。",
          "- 正权重允许任意一组严格正的研究权重，只要有一种权重能把位置推到第一，包括并列，就保留。",
          "- 未支配要求不存在另一个位置在所有研究中都不差且至少在一个研究中更好。"
          "其中有些选择无法通过任何正权重线性求和得到。","",
          "这些分数只给单份材料定位，其他补入叶未参与计分。可在不同单位上采用不同权重。"
          "一个来源的权重数值受计数总量影响，不能解释为该研究的可信度。","",
          "| 原范围 | 合并的全量处理位置 | 保留非根组 | 原严格组未保留 |",
          "|---|---|---:|---:|"]
    for key,origin,space in (
        ("full_indicator","只算全量","指标"),("full_positive","只算全量","正权重"),("full_pareto","只算全量","未支配"),
        ("positive","相容","正权重"),("pareto","相容","未支配"),
        ("positive_guarded","独立撤源","正权重及撤源"),("pareto_guarded","独立撤源","未支配及撤源"),
        ("positive_wide","宽范围","正权重及撤源"),("pareto_wide","宽范围","未支配及撤源")):
        r=info["outcomes"][key]
        body.append(f"| {origin} | {space} | {r['retained']:,} | {r['strict_lost']:,} |")
    body.extend(["","原严格组以[严格版](../strict/分支目录.md)为准。各行均重复端点和其他核树交叉检验，未假设共边。"
        "下表的新增原边以正在比较的整棵候选骨架的前序编号表示，1 是虚拟根干。编号仅在该骨架上可解读。","",
        "| 骨架 | 单位 | 材料标签 | 原宽范围大小 | 正权重新增 | 未支配新增 |",
        "|---|---|---|---:|---|---|"])
    for r in changes:
        if int(r["add_pareto"]):
            name=r["name"].replace("|"," / ")
            body.append(f"| {r['fit']} | `{r['unit']}` | {name} | {r['wide']} | {r['positive_outside'] or '无'} | {r['pareto_outside']} |")
    body.extend(["",f"共有 {len(ends):,} 条[证明端点或保留状态变化](endpoints.tsv)。同一成员集可以由不同的端点作证，"
                 "仅从 DI 收窄到 D 仍保留该组。D 为冠点以下的严格后代，I 包括冠点入边。","",
                 "[变化单位](changes.tsv) · [分数与可行权重](frontier.tsv) · [逐分组对照](comparison.tsv)","",
                 f"`tibo compromise --basis {basis}` 汇总敏感性。加单位编号可看原边与分数。"
                 "同时提供 `--panels chen,z24 --weights 60,1` 可算一个明确的权重例子。只支持对应材料实际有的研究。",""])
    return "\n".join(body)


def study_weights(panels,weights):
    if not panels:
        ensure(not weights,"--weights needs --panels")
        return {},{}
    ordered=panels.split(",")
    ensure(all(k in PANELS for k in ordered) and len({PANELS[k][1] for k in ordered})==len(ordered),
           "use one named treatment per study")
    values={}
    if weights:
        fields=weights.split(",")
        ensure(len(fields)==len(ordered),"one positive weight per treatment")
        try:
            values={k:Fraction(s.strip()) for k,s in zip(ordered,fields,strict=True)}
        except (ValueError,ZeroDivisionError) as err:
            raise ValueError("expected positive rational weights") from err
        ensure(min(values.values())>0,"expected strictly positive weights")
    return set(ordered),values


def query(q,basis,term=None,variant=None,panels=None,weights=None):
    from .domain_query import check,detail,unit_of,verified
    from .tree import Index
    check(q,basis,0,1)
    selected,values=study_weights(panels,weights)
    folder=DATA/SCORE/basis/"fits"
    verified(q,folder.parent/'inventory.tsv')
    check_inventory(basis,folder.parent)
    def file(basename):
        return verified(q,folder/basename)
    report=read(file("summary.json"))
    out=dict(basis=basis,claim="ev.scores"+basis[1:],
             scope="允许多项研究的同一单位选择折中落点。分数以该项研究最优位置为零，越接近零越好。权重不表示可信度。")
    if not term:
        ensure(not panels and variant is None,"select a unit before a treatment or fit")
        out.update(summary=report,endpoint_changes=list(endpoint_changes(basis,folder)))
        return out
    if term.startswith("tbg"):
        ensure(not panels and variant is None,"group look-up applies to all fits")
        result=next((r for r in rows(file("comparison.tsv.gz")) if r["id"]==term),None)
        ensure(result,"group not tested by the independent placement sensitivity analysis")
        out.update(group=result,changes=[r for r in endpoint_changes(basis,folder) if r["id"]==term])
        return out
    u=unit_of(q,term)
    out["unit"]=detail(q,u)
    ensure(not out["unit"]["anchor"],"an anchor has no supplementary placement score")
    fits=[]
    for fit in report["fits"]:
        label=fit["label"]
        if variant and label!=variant:
            continue
        row,=[r for r in rows(file(label+"-options.tsv.gz")) if r["unit"]==u]
        records=[r for r in rows(file(label+"-frontier.tsv.gz")) if r["unit"]==u and
                 (not selected or set(r["panels"].split(","))==selected)]
        ensure(not selected or records,"no such full or one-study-withdrawal treatment for this unit")
        entry=dict(variant=label,positions=row,frontier=records)
        if "," not in row["studies"]:
            entry["note"]="仅一项来源。全量正权重最优位置与原全量最优位置相同。"
        if values:
            first=records[0]["panels"].split(",")
            ensure(all(r["panels"]==records[0]["panels"] for r in records),"unsupported treatment combination")
            w=[values[k] for k in first]
            scores=[dot(w,map(int,r["scores"].split(","))) for r in records]
            top=max(scores)
            chosen=set.union(*(unpack(r["locations"]) for r,s in zip(records,scores,strict=True) if s==top))
            entry["weighted"]=dict(panels=first,weights=list(map(str,w)),score=str(top),locations=packed(chosen),
                                   count=len(chosen))
        highlight=unpack(row["pareto_outside"])|(chosen if values else set())
        if highlight:
            source=(DATA/("inference" if basis=="g10" else "regraft")/"scores/candidate.tsv.gz" if label=="solution" else
                    DATA/"positions"/basis/label/"anchor.tsv.gz")
            tree=Index(rows(verified(q,source)))
            entry["examples"]=[dict(position=i,node=tree.pre[i-1],tips=tree.n(tree.pre[i-1]),
                first=tree.descendants(tree.pre[i-1])[0],last=tree.descendants(tree.pre[i-1])[-1],
                outside_hull=i in unpack(row["pareto_outside"])) for i in sorted(highlight)[:40]]
        fits.append(entry)
    ensure(fits,"unknown fit label")
    return dict(out,fits=fits)
