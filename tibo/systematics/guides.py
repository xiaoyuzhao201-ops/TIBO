"""Reader-facing indices generated from the genetic hierarchy and the reference audit."""
from collections import Counter
from . import COMBINED,ensure, tsv, dump
from .compare import matched

ZH={"clade":"成支","singleton":"单样本","interrupted":"交叉","unresolved":"未解",
    "incomplete":"标签不全","unsampled":"无样本"}


def coverage(c):
    sets={s:set(matched(raw,"strict").values()) for s,raw in c.samples.items()}
    sets["any_source"]=set.union(*sets.values())
    counts={s:Counter(c.names.by_id[v]["parent_plant_name_id"] for v in values) for s,values in sets.items()}
    records=[]
    for key,g in sorted(c.names.genera.items(),key=lambda kv:kv[1]["name"]):
        row=dict(wcvp_id=key,genus=g["name"],source_family=g["source_family"],target_family=g["target_family"],
                 species_rows=int(g["species_rows"]),**{s:v[key] for s,v in counts.items()})
        ensure(all(row[s]<=row["species_rows"] for s in counts),"mismatched coverage denominator")
        records.append(row)
    report={s:dict(species=sum(r[s] for r in records),genera=sum(r[s]>0 for r in records),
                   outside=sum(counts[s][p] for p in counts[s].keys()-c.names.genera.keys()))
            for s in counts}
    for name,r in report.items():
        ensure(r["species"]+r["outside"]==len(sets[name]),"coverage count")
    return records,report


def clean(s):
    return s.replace("|"," · ").replace("\n"," ").strip()


def tree_guide(c,study="tibo"):
    t=c.tibo if study=="tibo" else getattr(c,study).tree
    edition=c.release if study=="tibo" else getattr(c,study).release
    definitions={r["source_node"]:r for r in (c.classification if study=="tibo" else c.edition(study)[0])}
    header=["# TIBO 被子植物分支目录","",
        f"{edition} · 以 {c.anchor} 为核树来源，共 {len(t.tips):,} 个取样末端。",
        "","前两层与至少 100 份材料的分支依原树顺序列出。缩进一级表示一个保留节点。"
        "在深处省略的小分支仍计入括号内的直接子节点数。无名称时用首末两个样本定位，省略号不表示亲缘距离。",
        "","[完整父子表](tibo.tsv) · [学名版 Newick](tibo-names.nwk) · [逐边判据](branches.tsv) · "
        "[参考名称核对表](reference/对照表.md) · [泽泻目](泽泻目.md)","",
        "~~~text","样本数    已保留分支 · 子节点数 · 来源节点号"]
    alis=next(r["mrca"] for r in c.audit if r["study"]==study and r["label"]=="Alismatales" and
              r["field"]=="ref_order" and r["status"]=="clade")
    focal=["# 泽泻目取样树","",
        f"{edition} · {t.n(alis)} 份材料。每一行均对应一个保留节点，末端显示论文名称和材料编号。"
        "原树支持值与折叠原因见[分支记录](branches.tsv)。多分叉保持未决。",
        "","[返回分支目录](分支目录.md)","", "~~~text"]
    if study=="inferred":
        header[2]=f"{edition} · 从 353 棵核基因树重新估计，共 {len(t.tips):,} 个被子植物取样末端。"
        focal[2]=f"{edition} · {t.n(alis)} 份材料。每一行对应一个保留节点，末端显示作者名称和材料编号。"
        for section in (header,focal):
            section.insert(3,"\n三个搜索起点与合并结果一致，各自逐基因平均经单基因删除仍过半。"
                "在候选集合内删去任一基因后，全部最优解仍含此分组，并通过三项核树登记材料对照。"
                "多分叉保留未解关系。可查[全部候选](candidate.tsv)、[逐枝判据](branches.tsv)、"
                "[G9 对照](changes.tsv)、[发表树中未出现的保留分组](novel.tsv)。")
    if study=="locus":
        focal[2]=focal[2].replace("原树支持值","逐基因复算值")
        for section in (header,focal):
            section.insert(3,"\n353 棵基因树逐枝复算。任删一个可判基因后仍过半，并且直接材料对照没有交叉。"
                "另有[全部基因等权过半版](majority.tsv)、[与 G5 对照](changes.tsv)及[对单基因敏感的分支](one-locus.tsv)。")
    if study in COMBINED:
        for section in (header,focal):
            section[4]=section[4].replace("依原树顺序","依综合树顺序")
            section.insert(3,"\n条件综合假说。原树没有的分组不标注原枝支持度。详见[新增分支](additions.tsv)及[方案对照](summary.json)。")
    for key in t.pre:
        r=definitions[key]
        main=t.depth[key]<=2 or t.n(key)>=100
        focus=t.bounds[alis][0]<=t.bounds[key][0] and t.bounds[key][1]<=t.bounds[alis][1]
        if not (main or focus):
            continue
        label=" ".join(s for s in [r["zh"],r["lookup"]] if s)
        if not label:
            label=" … ".join(c.samples[c.anchor][t.tips[i]]["scientific_name"] for i in t.bounds[key])
        kids=len(t.children[key])
        tag=(f"  ({kids})" if kids else "")
        desc=f"{label}{tag}  {key}" + (f"  {r['sample']}" if r["sample"] else "")
        if main:
            header.append(f"{t.n(key):>6}    "+"│  "*t.depth[key]+desc)
        if focus:
            focal.append(f"{t.n(key):>3}   "+"│  "*(t.depth[key]-t.depth[alis])+desc)
    return tuple("\n".join(section+["~~~",""]) for section in (header,focal))


def concordance(c,study="tibo"):
    edition=c.release if study=="tibo" else getattr(c,study).release
    rows={(r["study"],r["field"],r["label"]):r for r in c.audit}
    def row(name,field,study):
        r=rows[study,"ref_"+field,name]
        return r,ZH[r["status"]]+f" {r['n']}"
    out=["# 参考名称与遗传树对照","",f"{edition} · 66 目、407 科。按 APG V 名录顺序便于检索，"
         "两个未定目科单列。每个数字是样本数。名称只用于投影和检索。",
         "","成支表示该名称对应的全部取样成员正好构成一个保留分支。单样本不能检验单系性。"
         "交叉表示有已知外部样本和部分组内样本共同成支。未解表示多分叉容许该组合。"
         "标签不全表示已知标签不足以判定。详细数据见[完整检验](../groups.tsv)。",
         "","[分支目录](../分支目录.md) · [参考目录](apgv.tsv) · [中文名原出处](zh.tsv) · [属名取样](coverage.tsv)",""]
    table=list(c.ref.table())
    for order in [r for r in table if r["rank"]=="order"]+[None]:
        key=order["name"] if order else ""
        if order:
            _,src=row(key,"order",c.anchor)
            _,work=row(key,"order",study)
            out+=[f"## {int(order['number']):02d} {clean(order['zh'])} {key}","",
                  f"来源核树{src}，工作树{work}。",""]
        else:
            out+=["## 未定目",""]
        out+=["| 编号 | 科名 | 中文名 | 原核树 | 工作树 | 工作树节点或最近共同祖先 |",
              "| ---: | --- | --- | --- | --- | --- |"]
        for entry in (item for item in table if item["rank"]=="family" and item["order"]==key):
            name=entry["name"]
            _,src=row(name,"family",c.anchor)
            b,work=row(name,"family",study)
            ident=(c.identifiers if study=="tibo" else getattr(c,study).identifiers).get(b["mrca"],"")
            out.append(f"| {entry['number']} | {name} | {clean(entry['zh']) or '待核'} | {src} | {work} | {ident} |")
        out.append("")
    return "\n".join(out)


def guides(c):
    records,summary=coverage(c)
    yield "reference/coverage.tsv",tsv(records)
    yield "reference/coverage.json",dump(summary)
    yield "reference/对照表.md",concordance(c)
    guide,focal=tree_guide(c)
    yield "分支目录.md",guide
    yield "泽泻目.md",focal
