"""Generate the TEL version matrix and type index from the public schema."""
import argparse
from pathlib import Path
import sys

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from tibo import ROOT,VERSION
from tibo.schema import collections_for,TYPES,VERSIONS,COLLECTIONS

DEST=ROOT/"docs/tel/type-index.md"


def variants(key,ancestors=()):
    if key in ancestors:
        raise ValueError("recursive union")
    spec=TYPES[key]
    if "oneOf" in spec:
        for v in spec["oneOf"]:
            yield from variants(v["$ref"].split("/")[-1],(*ancestors,key))
    else:
        yield key,spec


def fields(items):
    return "、".join("`"+key+"`" for key in items) or "—"


def guide():
    output=[f"# TEL {VERSION}　集合与记录类型","",
        "[语言说明](README.md) · [结构定义](tel.schema.json) · [生成程序](../../tools/language_reference.py)","",
        "该索引从不同修订版的集合定义逐项生成。单条记录选择一种结构。必填和可选列只概括记录的直接字段。"
        "条件约束、嵌套字段、枚举和引用请看机器规范与语义校验器。行式的 `id` 放在 JSON 对象前。","",
        "## 修订版对照","",
        "| 语言版本 | 集合数 | 新增集合 | 更换记录类型的集合 |","|---|---:|---|---|"]
    previous={}
    for version in VERSIONS:
        types=collections_for(version)
        if not previous.keys()<=types.keys():
            raise ValueError("collection removed")
        added=fields(k for k in types if k not in previous)
        changed=fields(k for k,v in types.items() if k in previous and previous[k]!=v)
        output.append(f"| {version} | {len(types)} | {added} | {changed} |")
        previous=types
    output+=["","早期版某些语义约束由版本号决定，例如 0.1.2 的区间类型。表中只列集合和直接记录类型名的变化。","",
        "## 现行集合索引","",
        " · ".join(f"[{k}](#{k})" for k in COLLECTIONS)]
    for collection,key in COLLECTIONS.items():
        output+=["",f"### {collection}","",
               "| 记录类型 | 必填 | 可选 |","|---|---|---|"]
        for k,spec in variants(key):
            required=spec["required"]
            optional=[name for name in spec["properties"] if name not in required]
            output.append(f"| `{k}` | {fields(required)} | {fields(optional)} |")
    return "\n".join(output)+"\n"


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write",action="store_true")
    args=p.parse_args()
    expected=guide()
    if args.write:
        DEST.write_text(expected,encoding="utf-8")
    if DEST.read_text(encoding="utf-8")!=expected:
        raise ValueError("outdated TEL type index")
    print("TEL",VERSION,len(VERSIONS),"versions",len(COLLECTIONS),"collections",
          sum(len(list(variants(key))) for key in COLLECTIONS.values()),"alternatives")
