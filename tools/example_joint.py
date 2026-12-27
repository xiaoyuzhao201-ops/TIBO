"""Construct a small synthetic TEL 0.4 bundle. No biological records."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from tibo import ROOT
from tibo.notation import read_document,encode
from tibo.research import upgrade, verify_resources
from tibo.systematics import check_file
from tibo.validate import validate

FIX = ROOT/"tests/fixtures"


def make():
    doc = upgrade(read_document(FIX/"modern.tel"),"test.004")
    del doc["inferences"]
    del doc["extensions"]
    doc["tel"]="0.4.0"
    del doc["ensembles"]
    def asset(name, columns, body):
        path = FIX/"toy"/(name+".tsv")
        with path.open("w",encoding="utf-8",newline="") as f:
            for row in [columns,*body]:
                f.write("\t".join(row)+"\n")
        return path.relative_to(ROOT).as_posix(),check_file(path)

    info = doc["genealogies"][0]
    echo,world = dict(info,id="tree.echo"),dict(info,id="tree.world",scope="derived",
             uses=["tree.demo","tree.echo"],sampleCount=4,nodeCount=5)
    doc["genealogies"].extend([echo,world])
    for t,root,tips in [(echo,"eroot",["y2","z2","w2"]),(world,"root",["ux","uy","uz","uw"])]:
        name = t["id"].split(".")[1]
        t["treeFile"],t["treeDigest"]=asset(name,("id","parent","sample"),
            [(root,"",""),*((k,root,k) for k in tips)])
    echo["sampleFile"],echo["sampleDigest"]=asset("echo-samples",("sample","scientific_name"),
            [(k,"toy-"+k) for k in ("y2","z2","w2")])
    world["sampleFile"],world["sampleDigest"]=asset("world-samples",("sample","materials"),
            [("ux","rx"),("uy","ry,sy"),("uz","rz,sz"),("uw","sw")])
    roster = [(m,"tree."+s,x,u,x if s=="demo" else "") for m,s,x,u in (
            ("rx","demo","xX","ux"),("ry","demo","yY","uy"),("rz","demo","zZ","uz"),
            ("sy","echo","y2","uy"),("sz","echo","z2","uz"),("sw","echo","w2","uw"))]
    registry,rsha=asset("records",("record","genealogy","sample","unit","focal"),roster)
    table,tsha=asset("extents",("mode","group","kew_n","must_n","may_n","must","may_only"),
         [(mode,*data) for mode in ("basic","all") for data in (
           ("xroot","3","2","3","sy,sz","sw"),("xX","1","0","0","",""),
           ("yY","1","1","1","sy",""),("zZ","1","1","1","sz",""))])
    envelope = dict(id="bounds.toy",file=table,digest=tsha,registryFile=registry,registryDigest=rsha,
          format="mrca-records-1",recordCount=6,inputs=world["uses"],reference="tree.demo",
          focal="tree.demo",consensus="tree.world",interpretation=info["interpretation"],evidence=["test.line"],
          settings=[dict(key="basic",assumptions=info["interpretation"])])
    doc["extents"].append(envelope)
    path,sha=asset("positive",("mode","genealogy","id","parent","sample","record"),
          [("basic",g,root,"","","") for g,root in [("tree.demo","xroot"),("tree.echo","eroot")]]+
          [("basic",g,x,"xroot" if f else "eroot",u,m) for m,g,x,u,f in roster])
    doc["reconstructions"].append(dict(id="toy.joint",method="joint_binary",format="positive-restrictions-1",
            extent="bounds.toy",anchor="root",matrices=["table"],file=path,digest=sha,
            trait="symbol",field="marine",scope="all",states=["off","on"],root=["off"],costs=[[0,1],[1,0]],
            assumptions=info["interpretation"],evidence=["test.line"]))
    validate(doc)
    verify_resources(doc)
    (FIX/"joint.tel").write_text(encode(doc),encoding="utf-8")


if __name__=="__main__":
    make()
