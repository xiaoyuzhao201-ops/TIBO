"""Make the research file index and the source register from a frozen release."""
import argparse
import csv
import gzip
from io import StringIO
import json
from pathlib import Path
import re
from urllib.parse import quote

ROOT=Path(__file__).resolve().parents[1]
RESEARCH=ROOT/"docs/research"
SERIES=[(0,"研究起点、名称、取样与参照"),(13,"扩大取样与原始发表树"),
        (24,"材料锚点、事件、时间与复核"),(39,"投影、登记和联合树"),(51,"多分叉与完整成员范围"),
        (61,"位点、四叶与独立推断"),(80,"候选树、证据与遗传事件"),(96,"补入材料和局部移动"),
        (113,"条件分组、相容性和材料冲突"),(128,"联合拟合、观测覆盖和海草"),
        (134,"归档登记、跨研究位点与交付复核")]


def pages():
    docs=sorted(RESEARCH.glob("[0-9]*-*.md"),key=lambda p:int(p.name.split("-")[0]))
    lines=["# 研究记录索引","",
        f"共 {len(docs)} 份编号记录。编号用于引用，空号没有对应的已交付文档。"
        "早期记录保留各自日期的判断和版本。当前可复用结果先看[项目首页](../../README.md)和[研究日志](../../RESEARCH_LOG.md)。","",
        "[最初六个问题](README.md) · [取样分类](../taxonomy/README.md) · [语言规范](../tel/README.md) · "
        "[来源](../../DATA_SOURCES.md) · [未解问题](../../OPEN_QUESTIONS.md)",""]
    seen=set()
    for i,(start,title) in enumerate(SERIES):
        lines+=["## "+title,""]
        for p in docs:
            k=int(p.name.split("-")[0])
            if k<start or (i+1<len(SERIES) and k>=SERIES[i+1][0]):
                continue
            assert k not in seen
            seen.add(k)
            title=p.read_text(encoding="utf-8").splitlines()[0].lstrip("# ").strip()
            title=re.sub("^"+r"0*"+str(k)+r"(?:[. ｜　·、：:—-]+)","",title)
            title=re.sub(r"\[([^\]]+)\]\([^)]+\)",r"\1",title)
            title=title.replace("[","【").replace("]","】")
            lines.append(f"- [{k:02d} · {title}]({p.name})")
        lines.append("")
    assert len(seen)==len(docs)
    return "\n".join(lines)


def escape(s):
    return str(s).replace("|","／").replace("\n"," ").replace("[","【").replace("]","】")


def source_register():
    src=ROOT/"data/history"
    latest=max(src.glob("r*.tel.json.gz"),key=lambda p:tuple(map(int,p.name[1:].split(".")[:2])))
    with gzip.open(latest,"rt",encoding="utf-8") as f:
        doc=json.load(f)
    table=StringIO()
    writer=csv.writer(table,delimiter="\t",lineterminator="\n")
    fields=["id","group","year","title","authors","version","locator","url","license"]
    writer.writerow(fields+["method_zh","scope_zh","depends_on"])
    lines=["# TEL 来源逐条登记","",
           "由 ["+doc["release"]+"](../../data/history/"+latest.name+") 的 sources 生成。"
           "项目方法、文献、元数据和原始数据共同登记。多条登记可以使用同一份材料。"
           "原许可栏依照各记录存档，不能从总表推断统一再发布许可。","",
           "[来源说明](../../DATA_SOURCES.md) · [完整作者、版本、定位和依赖表](sources.tsv)","",
           "|来源 ID|文献或数据|适用范围|许可或用途记录|","|---|---|---|---|"]
    for r in doc["sources"]:
        writer.writerow([r[k] for k in fields]+[r["method"]["zh"],r["scope"]["zh"],",".join(r.get("dependsOn",[]))])
        label=escape(r["title"])
        if r["url"].startswith("https://"):
            url=quote(r["url"],safe=":@+/#%=?&;,$!~-_")
            label=f"[{label}]({url})"
        lines.append(f'|`{r["id"]}`|{label} ({r["year"]})|{escape(r["scope"]["zh"])}|{escape(r["license"])}|')
    return "\n".join(lines)+"\n",table.getvalue()


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write",action="store_true")
    a=p.parse_args()
    md,table=source_register()
    for name,value in [("INDEX.md",pages()),("sources.md",md),("sources.tsv",table)]:
        f=RESEARCH/name
        if a.write:
            f.write_text(value,encoding="utf-8")
        if f.read_text(encoding="utf-8")!=value:
            raise ValueError("stale research index "+name)
        print(name,len(value.splitlines()),"lines")
