"""Minimal external branch report with one checksum-bound observation row."""
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from tibo import ROOT
from tibo.catalog import pair
from tibo.notation import read_document,encode
from tibo.research import upgrade,verify_resources
from tibo.systematics import check_file
from tibo.validate import validate

FIX=ROOT/"tests/fixtures"


def make():
    doc=upgrade(read_document(FIX/"fit.tel"),"test.008")
    del doc["extensions"]
    doc["tel"]="0.8.0"
    table=FIX/"toy"/"gene-manifest.tsv"
    text=pair("合成分支标记，先后与遗存未知。","Synthetic branch symbol. Order and retention unresolved.")
    ev=next(e for e in doc["evidence"] if e["id"]=="test.line")
    doc["evidence"].append({**ev,"id":"test.selection","records":[dict(
        file=table.relative_to(ROOT).as_posix(),digest=check_file(table),column="locus",equals="g2",rows=1)]})
    doc["events"].append(dict(id="toy.mark",lineage="toy.edge",source=ev["source"],reportedAs="SYMBOL-2",
        location="incoming",taxa=[],knowledge="B",level=1,kind="wgd",evidence=["test.selection"],
        title=text,claim=text,gap=text))
    validate(doc)
    verify_resources(doc)
    (FIX/"lineage.tel").write_text(encode(doc),encoding="utf8")


if __name__=="__main__":
    make()
