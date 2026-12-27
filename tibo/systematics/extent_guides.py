"""Readable guides keyed to occurrence IDs. Printed labels are joined only at this step."""
from collections import Counter
from . import ensure,tsv
from .focus_profile import FOCUS


def _label(text):
    return text.replace("|"," / ").replace("\n"," ")


def _proposals(c, bounds):
    destination = {r["group"]:r for r in bounds}
    before = {r["id"]:r for r in c.synthesis.rows}
    base = c.samples["kew4"]
    output = ["# 96 个新增分组逐项核查","",
        "按 G6 的 Kew 末端数排序。八案都保留的 78 个群列出 G7 最近共同祖先的外部记录范围。"
        "左值是所有解都包含的记录数，右值为逐条可包含记录的总数，未必同时可达。另 18 个只在固定 G5 后是必需群。","",
        "首末样本只用于定位。依赖项固定 G5 和既有撤枝，在 screen_exact 下逐一撤去辅助来源。"
        "加号表示需要共同使用，斜杠表示可以分别证明。最高 q1 属于与新群交叉的原枝。","",
        "[原始成员](../synthesis/additions.tsv) · [四案复查](../balanced/review.tsv) · [外部成员表](bounds.tsv)","",
        "| G7 | Kew 末端 | 参考科名或科数 | 首末样本 | 依赖 | 相交原枝最高 q1 | 外部记录 | 节点 |",
        "|---|---:|---|---|---|---:|---|---|"]
    for r in before.values():
        meta = [base[k] for k in r["members"].split(",")]
        labels = {x["ref_family"] or "无参考" for x in meta}
        families = "、".join(sorted(labels)) if len(labels)<=2 else f"{len(labels)} 科名"
        names = _label(meta[0]["scientific_name"]+" … "+meta[-1]["scientific_name"])
        status = r["node"] in c.balanced.keep
        ext = destination.get(r["id"])
        ensure(status==bool(ext), "incorrect proposal status")
        limits = (str(ext["must_n"]) if ext["must_n"]==ext["may_n"] else
                  ext["must_n"]+"–"+ext["may_n"]) if ext else "—"
        sources = r["minimum_sources"].replace("nuclear","Z24").replace("onekp","1KP").replace("chen","Chen").replace(","," / ")
        output.append(f'| {"保留" if status else "可选"} | {r["tips"]} | {families} | {names} | {sources} | '
                      f'{r["highest_opposing_q1"] or "—"} | {limits} | `{r["node"]}` |')
    return "\n".join(output)+"\n"


def _variants(items):
    for u,group in sorted(items.items()):
        if len(group)<2:
            continue
        def distinct(field):
            return sorted({r[field] for r in group if r[field]})
        names, ids, families = (distinct(f) for f in ("scientific_name","accepted_id","ref_family"))
        if len(names)>1 or len(families)>1 or len(ids)>1:
            yield dict(unit=u,records=",".join(r["record"] for r in group),
                       issue="family_labels" if len(families)>1 else
                             "different_accepted_ids" if len(ids)>1 else
                             "same_accepted_id" if ids and all(r["accepted_id"] for r in group) else "missing_accepted_id",
                       source_names=" | ".join(names),accepted=",".join(ids),reference_families=",".join(families))


def guides(c, world, table, items, bounds):
    yield "联合分组.md",_proposals(c,bounds)
    variants = list(_variants(items))
    types = Counter(v["issue"] for v in variants)
    yield "labels.tsv",tsv(variants)
    lines=["# 相同单位的不同标签","",
           "按登记编号归并的 7,645 个多记录单位中，406 个出现不同的学名写法。"
           f"其中 {types['same_accepted_id']} 个都指向同一接受种，"
           f"{types['missing_accepted_id']} 个缺少完整的接受种对应，{types['different_accepted_ids']} 个指向不同的接受种。"
           "另外两个单位的打印学名相同，原研究的科名在对照后仍不同。","",
           "这里只列异接受种和异科名。用名改变、材料重鉴定、异名表和原始数据失误都有可能。"
           "标签差异不用于撤枝或替换末端。","",
           "[所有差异](labels.tsv) · [逐研究原名及编号](records.tsv)","",
           "| 来源与原编号 | 物种用名 | WCVP 接受种键 | 参考科 |",
           "|---|---|---|---|"]
    for v in variants:
        if v["issue"] not in ("different_accepted_ids","family_labels"):
            continue
        codes=" · ".join(r["study"]+" "+r["sample"] for r in items[v["unit"]])
        lines.append(f'| {codes} | {_label(v["source_names"])} | {v["accepted"]} | {v["reference_families"]} |')
    yield "用名差异.md","\n".join(lines)+"\n"
    g7 = {r["id"]:r for r in c.g7_records}
    records = {r["id"]:r for r in table}

    def name(k):
        r=records[k]
        if r["sample"]:
            return f'{r["lookup"]}  {k}'
        if r["g7"] and g7[r["g7"]]["lookup"]:
            v=g7[r["g7"]]
            return " ".join(filter(None,(v["zh"],v["lookup"])))+"〔Kew 投影〕  "+k
        a,b=world.bounds[k]
        return records[world.tips[a]]["lookup"]+" … "+records[world.tips[b]]["lookup"]+"  "+k

    for heading,root in (("分支目录",world.root),("泽泻目",FOCUS)):
        whole = root==world.root
        content=["# G8 全来源核树"+heading,"",
             f"此范围共 {world.n(root):,} 个比较单位，来自 {int(records[root]['occurrences']):,} 条核树末端记录。"
             "同一单位可含多项研究记录。共同树仅保留八案都强制的完整成员组，未解处不表示同时分化。","",
             "[父子表](tibo.tsv) · [学名 Newick](tibo-names.nwk) · [原始取样](records.tsv) · [来源原枝](source-branches.tsv) · [相反原枝](original-crossings.tsv) · "
             "[逐条位置](positions.tsv) · [G7 各节点范围](bounds.tsv) · [新增群](联合分组.md) · [用名差异](用名差异.md)",""]
        if whole:
            content.extend(["列出根的全部直接子群和至少 100 个单位的深层群。"
                            "部分分支用 Kew 投影的名称提示方向，其余用本表首尾记录定位。"
                            "可用 `tibo universe` 查询完整的直接子群。","",
                            "[泽泻目完整切片](泽泻目.md) · [保留更多局部关系的 G7](../balanced/分支目录.md)",""])
        else:
            content.extend(["包含全部末端。入口下 301 条 Kew 记录和全部 275 条对照记录的范围固定。"
                            "下方仍有很大的未解分叉。祖先状态分析使用各条件的四棵来源树约束。","",
                            "[G7 泽泻目](../balanced/泽泻目.md) · [联合分析](../../research/joint-classes.tsv)",""])
        content.extend(["~~~text","  单位  记录  子群    定位"])
        start,end=world.bounds[root]
        for k in world.pre:
            lo,hi=world.bounds[k]
            if lo<start or hi>end or world.depth[k]<world.depth[root]:
                continue
            if whole and world.depth[k]>1 and world.n(k)<100:
                continue
            indent="│  "*(world.depth[k]-world.depth[root])
            content.append(f'{world.n(k):6} {int(records[k]["occurrences"]):5} {len(world.children[k]):5}    {indent}{name(k)}')
        content.append("~~~")
        yield heading+".md","\n".join(content)+"\n"
