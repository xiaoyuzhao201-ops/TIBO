"""Four abstract units, two tied reference trees, one stable terminal extension."""
from pathlib import Path
import sys

HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE),str(HERE.parent)]
from example_loci import make as loci
from tibo import ROOT
from tibo.catalog import pair
from tibo.notation import read_document,encode
from tibo.research import upgrade,verify_resources
from tibo.systematics import tsv
from tibo.systematics.compare import signature
from tibo.inference_science import resource
from tibo.validate import validate

FIX=ROOT/"tests/fixtures"


def make():
    doc=upgrade(read_document(FIX/"tied.tel"),"test.011")
    doc["tel"]="0.11.0"
    def file(key,header,entries):
        p=FIX/"toy"/("domain-"+key+".tsv")
        p.write_text(tsv(dict(zip(header.split(),line,strict=True)) for line in entries),encoding="ascii")
        return resource(p)
    def bind(name,f):
        return {name+"File":f["file"],name+"Digest":f["digest"]}
    ref=next(x for x in doc["genealogies"] if x["id"]=="tree.binary")
    peer=file("peer","id parent sample",[("r","",""),("f","r",""),("x2","f","x2"),("w2","f","w2"),("y2","r","y2")])
    obs=file("peer-tips","sample scientific_name",[(s,"symbol-"+s) for s in ("x2","w2","y2")])
    doc["genealogies"].append({**ref,"id":"tree.peer",**bind("tree",peer),**bind("sample",obs)})
    doc["ensembles"].append({**loci(consistent=True)["ensembles"][0],"id":"loci.peer","reference":"tree.peer"})
    doc["inferences"][0]["comparisons"].append("tree.peer")
    next(r for r in doc["genealogies"] if r["id"]=="fit.fan")["uses"].append("tree.peer")
    reg=file("register","record genealogy sample unit focal",[
        ("rx","tree.binary","xX","ux","xX"),("ry","tree.binary","yY","uy","yY"),
        ("rz","tree.binary","zZ","uz","zZ"),("sx","tree.peer","x2","ux",""),
        ("sy","tree.peer","y2","uy",""),("sw","tree.peer","w2","uw","")])
    groups=file("units","sample materials",[("ux","rx,sx"),("uy","ry,sy"),("uz","rz"),("uw","sw")])
    top="tbg"+signature(("rx","ry","rz","sx","sy","sw"))
    added="tbg"+signature(("rx","sx","sw"))
    hierarchy=file("hierarchy","id parent sample units occurrences anchor endpoint",[
        (top,"","",4,6,"r","DI,DI"),(added,top,"",2,3,"x","I,I"),
        ("ux",added,"ux",1,2,"",""),("uw",added,"uw",1,1,"",""),
        ("uy",top,"uy",1,2,"",""),("uz",top,"uz",1,1,"","")])
    doc["genealogies"].append({**ref,"id":"tree.plus","scope":"derived","sampleCount":4,"nodeCount":6,
        **bind("tree",hierarchy),**bind("sample",groups),"uses":["fit.fan","tree.binary","tree.peer"]})
    alt=file("alt","id parent sample",[("r","",""),("g","r",""),("x","g","xX"),("z","g","zZ"),("y","r","yY")])
    choices=file("choices","unit studies panels fixed_position primary_n primary shared_n shared all_fits_n all_fits core_n core hull_n hull",
                 [("uw","peer","peer","x",1,3,1,3,1,3,1,3,1,3)])
    columns="node screened strict_min strict_max incl_min incl_max d_min d_max i_min i_max"
    def bounds(name,inner,a,b):
        return file(name,columns,[("r","xroot",1,1,1,1,"0x1","0x1","0x1","0x1"),
            (inner,"",1,1,1,1,"0x1","0x1","0x1","0x1"),("x","xX",0,0,1,1,"0x0","0x0","0x1","0x1"),
            (a,a+a.upper(),0,0,0,0,"0x0","0x0","0x0","0x0"),(b,b+b.upper(),0,0,0,0,"0x0","0x0","0x0","0x0")])
    primary=dict(file=ref["treeFile"],digest=ref["treeDigest"])
    cases=[dict(key="solution",files=dict(tree=primary,choices=choices,bounds=bounds("first","f","y","z"))),
           dict(key="alternative-1",files=dict(tree=alt,choices=choices,bounds=bounds("second","g","z","y")))]
    decisions=file("decisions","id anchor anchor_id anchors additions units occurrences endpoint peer peer_tips peer_mrca peer_crossing decision",
        [(top,"r","xroot",3,1,4,6,"DI,DI","no_context",3,"","","root"),
         (added,"x","xX",1,1,2,3,"I,I","same",2,"f","","retained")])
    doc["extensions"].append(dict(id="toy.extension",format="edge-domain-1",reference="tree.binary",
        focal="fit.binary",anchor="fit.fan",inputs=["tree.binary","tree.peer"],panels=["loci.peer"],primary=["loci.peer"],
        consensus="tree.plus",recordCount=6,fit="test.fit",candidateSet="independent_hull",
        retention="universal_endpoints_no_peer_crossing",variants=cases,
        interpretation=pair("符号 w 与 x 合组，两种并列树都保留。","Symbols w and x form a group on both tied trees."),
        files=dict(registry=reg,decisions=decisions),evidence=["test.line"]))
    validate(doc)
    verify_resources(doc)
    (FIX/"domains.tel").write_text(encode(doc),encoding="utf8")


if __name__=="__main__":
    make()
