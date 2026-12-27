"""Tiny exact example of a restricted search and every omission of four abstract trees."""
from pathlib import Path
import sys

sys.path[:0]=[str(Path(__file__).resolve().parents[1]),str(Path(__file__).resolve().parent)]
from tibo import ROOT
from tibo.catalog import pair
from tibo.notation import read_document,encode
from tibo.research import upgrade,verify_resources
from tibo.systematics import check_file,tsv
from tibo.validate import validate

FIX=ROOT/"tests/fixtures"


def make(tied=False):
    if tied:
        from example_loci import make as panel
        doc=upgrade(panel(tied=True),"test.010")
        del doc["extensions"]
        doc["tel"]="0.10.0"
    else:
        doc=upgrade(read_document(FIX/"loci.tel"),"test.007")
        del doc["extensions"]
        doc["tel"]="0.7.0"
    old={x["id"]:x for x in doc["genealogies"]}
    raw="fit.binary"
    reduced="fit.fan"
    doc["genealogies"].extend([{**old["tree.binary"],"id":raw,"scope":"derived","uses":["tree.binary"]},
                               {**old["tree.demo"],"id":reduced,"scope":"derived","uses":[raw]}])
    panel=doc["ensembles"][0]
    doc["ensembles"].append({**panel,"id":"test.recount","reference":raw,"recountOf":panel["id"]})
    # Every consistent quartet contributes once at each of two incident vertices.
    arcs=[dict(id=i,tip=i+1,a="",b="",value=0,optimal_subtree=1,uses=1) for i in range(3)]
    for i,a,b,v,chosen,uses in [(3,0,1,2,1,1),(4,0,2,1,1,0),(5,3,2,2,1,1),(5,4,1,1,0,1)]:
        arcs.append(dict(id=i,tip="",a=a,b=b,value=v,optimal_subtree=chosen,uses=uses))
    if tied:
        for row in arcs:
            row["uses"]=1 if row["id"] in (3,4) else 2
            if row["id"]>=3:
                row.update(value=2,optimal_subtree=1)
    vals=[dict(locus=f"g{i+1}",shared=int(code=="A"),total=int(code!=".")) for i,code in enumerate("ABBA" if tied else "AB.A")]
    tests={"complete":()}
    tests.update({f"omit.g{i+1}":(i,) for i in range(4)})
    tests.update({f"keep.half.{i}":range(1-i,4,2) for i in range(2)})
    tests.update({f"omit.tenth.{i}":range(i,4,10) for i in range(10)})
    searches=[]
    changes=[]
    outcomes=""
    for label,excluded in tests.items():
        keep=[v for i,v in enumerate(vals) if i not in excluded]
        n=sum(v["total"] for v in keep)
        a=sum(v["shared"] for v in keep)
        b=n-a
        tie=a==b
        searches.append(dict(test=label,kept=len(keep),total=n,full_solution=a,optimum=max(a,b),gain=max(0,b-a),
                 solutions=1+int(tie),split_changes=2*int(a<=b),forced=int(a>b),conditional=int(tie),absent=int(a<b)))
        if label!="complete":
            outcomes+="C" if tie else ("F" if a>b else "-")
        if a<=b:
            changes.extend([dict(test=label,cluster=3,node="f",in_full=1,uses=int(tie)),
                            dict(test=label,cluster=4,node="",in_full=0,uses=1)])
    loo,halves,tenths=outcomes[:4],outcomes[4:6],outcomes[6:]
    branches=[dict(node="f",cluster=3,forced=loo.count("F"),conditional=loo.count("C"),absent=loo.count("-"),
        forced_in_halves=halves.count("F"),forced_in_tenths=tenths.count("F"),loo=loo,halves=halves,tenths=tenths)]
    files={}
    for name,items in dict(weights=arcs,fitted=vals,deletions=searches,branches=branches,deviations=changes).items():
        p=FIX/"toy"/(("tie-" if tied else "fit-")+name+".tsv")
        p.write_text(tsv(items),encoding="ascii")
        files[name]=dict(file=p.relative_to(ROOT).as_posix(),digest=check_file(p))
    doc["inferences"].append(dict(id="test.fit",format="quartet-search-1",ensemble="test.recount",
        screened=reduced,comparisons=[],pivot=4,clusters=6,partitions=4,objective="shared_unrooted_quartets",
        score=2,total=3,solutions=1,files=files,evidence=["test.line"],
        assumptions=pair("四棵合成基因树。删去第一或第四棵会产生并列。","Abstract example. Omitting g1 or g4 produces a tie.")))
    if tied:
        doc["inferences"][-1].update(format="quartet-search-2",solutions=2,total=4,
            boundary="reference_vs_external",traceback="first_optimal_row",retention="forced_full_single_and_blocks",
            assumptions=pair("四棵符号树。两种二分并列，保留未解状态。","Four abstract trees with tied resolutions."))
    validate(doc)
    verify_resources(doc)
    (FIX/("tied.tel" if tied else "fit.tel")).write_text(encode(doc),encoding="utf8")


if __name__=="__main__":
    make()
    make(tied=True)
