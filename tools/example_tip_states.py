"""Small categorical matrix with an explicitly unknown cell and two root states."""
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
    doc=upgrade(read_document(FIX/"modern.tel"),"test.010.states")
    del doc["extensions"]
    doc["tel"]="0.10.0"
    f=FIX/"toy/tip-cells.tsv"
    f.write_text("sample\ttrait\tvalue\tlocator\nxX\tsymbol\toff\trow1\nyY\tsymbol\ton\trow2\nzZ\tsymbol\tna\trow3\n")
    note=pair("符号测试，缺测不限制状态。","Symbolic fixture. Missing data leave both states available.")
    doc["matrices"].append(dict(id="toy.tips",format="tip-states-1",genealogy="tree.demo",anchor="xroot",
        file=f.relative_to(ROOT).as_posix(),digest=check_file(f),sampleCount=3,traits=["symbol"],
        assumptions=note,evidence=["test.line"]))
    doc["reconstructions"].append(dict(id="model.tips",matrix="toy.tips",trait="symbol",
        method="categorical_sankoff",states=["off","on"],costs=[[0,1],[1,0]],assumptions=note,evidence=["test.line"]))
    validate(doc)
    verify_resources(doc)
    (FIX/"tip-states.tel").write_text(encode(doc),encoding="utf-8")


if __name__=="__main__":
    make()
