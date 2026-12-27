"""Synthetic TEL 0.12 example with two peers, two tied backbones and one conditional group.

The two projections each erase one tip. Their intersection identifies one
position on each tied tree. Removing either study erases the x+w group again.
"""
from pathlib import Path
from copy import deepcopy
import gzip,sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from tibo import ROOT
from tibo.inference_science import resource
from tibo.notation import read_document,encode
from tibo.research import upgrade,verify_resources
from tibo.systematics import rows,dump,tsv
from tibo.systematics.tree import Index
from tibo.systematics.compare import signature
from tibo.systematics.insertion import collapse,SETS
from tibo.validate import validate

EXAMPLE=ROOT/"tests/fixtures"
STORE=EXAMPLE/"toy/agreement"


def make():
    doc=upgrade(read_document(EXAMPLE/"domains.tel"),"test.012")
    doc["tel"]="0.12.0"
    o=doc["extensions"][0]
    source={g["id"]:g for g in doc["genealogies"]}
    STORE.mkdir(exist_ok=True,parents=True)
    def file(key,body):
        obj=STORE/key
        data=body if isinstance(body,str) else tsv(body)
        obj.write_bytes(gzip.compress(data.encode(),mtime=0) if key.endswith(".gz") else data.encode())
        return resource(obj)
    def table(key,fields,lines):
        return file(key+".tsv",[dict(zip(fields.split(),line,strict=True)) for line in lines])
    def bind(g,k,r):
        g[k+"File"]=r["file"]
        g[k+"Digest"]=r["digest"]
    other=deepcopy(source["tree.peer"])
    other["id"]="tree.other"
    bind(other,"tree",table("other","id parent sample",[("r","",""),("f","r",""),
           ("x2","f","x3"),("w2","f","w3"),("y2","r","z3")]))
    bind(other,"sample",table("other-tips","sample scientific_name",[(s,"symbol-"+s) for s in ("x3","w3","z3")]))
    doc["genealogies"].append(other)
    panel=deepcopy(next(e for e in doc["ensembles"] if e["id"]=="loci.peer"))
    panel.update(id="loci.other",reference=other["id"])
    doc["ensembles"].append(panel)
    doc["inferences"][0]["comparisons"].append("tree.other")
    source["fit.fan"]["uses"].append("tree.other")
    o["inputs"].append("tree.other")
    for field in ("primary","panels"):
        o[field].append("loci.other")
    reg=list(rows(ROOT/o["files"]["registry"]["file"]))
    for k,s,u in [("tx","x3","ux"),("tz","z3","uz"),("tw","w3","uw")]:
        reg.append(dict(record=k,genealogy="tree.other",sample=s,unit=u,focal=""))
    o["recordCount"]=len(reg)
    o["files"]["registry"]=file("registry.tsv",reg)
    members={u:sorted(r["record"] for r in reg if r["unit"]==u) for u in ("ux","uw","uy","uz")}
    units=table("units","sample materials",[(u,",".join(m)) for u,m in members.items()])
    top="tbg"+signature([r["record"] for r in reg])
    added="tbg"+signature(members["ux"]+members["uw"])
    base=source["tree.plus"]
    base["uses"].append("tree.other")
    base["nodeCount"]=5
    bind(base,"sample",units)
    second=deepcopy(base)
    second.update(id="tree.maximal",nodeCount=6,uses=["tree.plus"])
    doc["genealogies"].append(second)
    for yes,g in enumerate((base,second)):
        lines=[(top,"","",4,9,"r","DI,DI")]
        if yes:
            lines.append((added,top,"",2,5,"x","I,I"))
        for u,ids in members.items():
            lines.append((u,added if yes and u in ("ux","uw") else top,u,1,len(ids),"",""))
        bind(g,"tree",table(g["id"],"id parent sample units occurrences anchor endpoint",lines))
    decisions=list(rows(ROOT/o["files"]["decisions"]["file"]))
    for r,new,n in zip(decisions,[top,added],[9,5]):
        r.update(id=new,occurrences=str(n))
        for k in ("","_tips","_mrca","_crossing"):
            r["other"+k]=r["peer"+k]
    old=o["files"]["decisions"]=file("universal.tsv",decisions[:1])
    new=file("compatible.tsv",decisions)
    sensitivity=table("sensitivity","id strict all_modes compatible drop_peer drop_other",sorted([
        (top,1,1,"root","root","root"),(added,0,0,"retained","absent","absent")]))
    candidates=table("choices","unit studies panels fixed_position primary_n primary shared_n shared "
        "all_fits_n all_fits core_n core hull_n hull",
        [("uw","peer,other","peer,other","",3,"2-4",1,"3",3,"2-4",1,"3",3,"2-4")])
    artifacts=[]
    tests=[]
    for j,v in enumerate(o["variants"]):
        key=v["key"]
        t=Index(rows(ROOT/v["files"]["tree"]["file"]))
        x=2 if j==0 else 3
        profile=table(key+"-profile","unit studies original_n compatible_n profiles inconsistent distinct "
            "compatible options_peer options_other results drop_peer drop_other",
            [("uw","peer,other",3,1,1,0,1,"3",*(("3","2-4") if x==2 else ("2-4","3")),
                "1=3",*(("2-4","3") if x==2 else ("3","2-4")))])
        tests.append(dict(key=key,files=dict(profiles=profile,bounds=v["files"]["bounds"])))
        proofs=[]
        for i,r in enumerate(rows(ROOT/v["files"]["bounds"]["file"])):
            if i==1:
                r.update(strict_min="0",d_min="0x0")
            if i in (2,3):
                r.update(incl_min="0",incl_max="1",i_min="0x0",i_max="0x1")
            proofs.append(r)
        v["files"].update(choices=candidates,bounds=file(key+"-bounds.tsv",proofs))
        for study,a,s,record,m,y in [("peer","yY","w2","sw","sx","sy"),("other","zZ","w3","tw","tx","tz")]:
            def artifact(section,role,data):
                link=file(key+"-"+role,data)
                artifacts.append(dict(fit=key,section=section,owner=study,role=role,**link))
                return link
            order,branches,image=collapse(t,{"xX",a})
            label={r["record"]:r for r in reg}
            register=[dict(sample=label[p]["sample"],entry=i,unit=label[p]["unit"],anchor=tip,local=local,
                         query=q,record=p) for i,(p,tip,local,q) in enumerate([(m,"xX",order["xX"],""),
                         (record,"",4,"1"),(y,a,order[a],"")],1)]
            ids=artifact("mapping",study+"-registry.tsv",register)
            artifact("mapping",study+"-tree.tsv",branches)
            artifact("mapping",study+"-positions.tsv.gz",(dict(node=node,edge=image[node]) for node in t.pre))
            artifact("fit",study+".json",dump(dict(panel=study,input=panel["files"]["topologies"]["digest"],
                reference_tree=v["files"]["tree"]["digest"],materials=o["files"]["registry"]["digest"],
                membership=ids["digest"],positions=5,projected=3,queries=1)))
            row=dict(unit="uw",panel=study,sample=s,record=record,query=1,valid=4,varying=0,present=4,
                     changed=0,disjoint=0,omissions="")
            for field in SETS:
                row[field]=2
                row[field+"_edges"]=1
                row[field+"_positions"]=sum(k==2 for k in image.values())
            artifact("fit",study+".tsv",[row])
    o["files"]["artifacts"]=file("index.tsv",artifacts)
    o.update(compatible=second["id"],agreement=dict(criterion="maximal_support_per_profile",
        sensitivity="omit_one_if_other_observed",trials=tests,withdrawals=[
            dict(study="tree."+s,files=dict(decisions=old)) for s in ("peer","other")],
        files=dict(decisions=new,stability=sensitivity)))
    o["interpretation"]=dict(zh="只在相容位置模型中，符号 w 与 x 同组。",en="x+w only with maximal-support placement.")
    validate(doc)
    verify_resources(doc)
    (EXAMPLE/"agreement.tel").write_text(encode(doc),encoding="utf8")


if __name__=="__main__":
    make()
