"""Reverse the group-level sensitivity certificates. Counts overlap across assumptions."""
from collections import defaultdict
from . import rows,ensure


def impact(folder):
    singles=defaultdict(set)
    entire=defaultdict(set)
    for r in rows(folder/"dependence.tsv.gz"):
        for field,out in (("essential",singles),("necessary",entire)):
            for k in filter(None,r[field].split(",")):
                out[k].add(r["id"])
    groups={g["id"]:g for g in rows(folder/"solution-groups.tsv.gz") if g["retained"]=="1"}
    ensure(singles.keys()<=groups.keys() and entire.keys()<={k for k,g in groups.items() if k==g["largest"]},
           "unknown essential assumption or missing component")
    for g in groups.values():
        k=g["id"]
        yield dict(id=k,largest=g["largest"],units=g["units"],individual=len(singles.get(k,())),
            individual_groups=",".join(sorted(singles.get(k,()))),
            component=len(entire.get(k,())) if k==g["largest"] else "",component_groups=",".join(sorted(entire.get(k,()))))


def report(basis,mode,tree,labels,items):
    names={r["unit"]:r["lookup"].replace("|"," / ") for r in labels}
    title={"bundled":"宽范围共边","guarded":"各单位独立撤源共边","combined":"相容共边"}[mode]
    text=[f"# {basis.upper()} · {title}版的分组依赖","","[返回分支目录](分支目录.md) · "
        "[全部依赖和受影响组号](impact.tsv) · [逐端点成立条件](dependence.tsv) · [可用位置](units.tsv)","",
        "每行对应一个只含补入材料的组。数值只统计含至少一个骨架材料且原先需要共边条件的分组，不含撤去的纯补入组。"
        "单撤只放开该组，其他组不动。整组撤回同时放开这个最外层组和它的所有嵌套组。"
        "若同一分组需要多条假设，它会出现在多行中。不能相加。","",
        "下表只列影响至少一个含锚分组的最外层组，按整组撤回时失去保证的分组数排列。"
        "这些数字衡量敏感性，不对物种或事件赋重要性等级。","",
        "| 最外层组 | 单位 | 单撤 | 整组撤回 | 材料标签 |","|---|---:|---:|---:|---|"]
    for r in sorted((r for r in items if r["component"]),key=lambda x:(-x["component"],x["id"])):
        name=" · ".join(names[k] for k in tree.descendants(r["id"]))
        text.append(f"| `{r['id']}` | {r['units']} | {r['individual']} | {r['component']} | {name} |")
    return "\n".join(text)+"\n"
