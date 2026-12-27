"""Generate a completely fictional 0.2 example. Never used in research builds."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from tibo import ROOT
from tibo.systematics import tsv,check_file
from tibo.build import write
from tibo.catalog import pair
from tibo.research import upgrade,verify_resources
from tibo.validate import validate,read
from tibo.extended import run_model
from tibo.notation import encode

HERE=ROOT/"tests/fixtures"


def example():
    d=upgrade(read(HERE/"synthetic.tel.json"),"test.002")
    ev=["test.line"]
    def put(group,key,**fields):
        d[group].append(dict(id=key,evidence=ev,**fields))
    label=pair("虚构符号检验","Synthetic symbol test")
    tr="symbol"
    put("traits",tr,label=label,domain=["off","on","na"],missing=["na"],definition=label)
    for i,x in enumerate(["off","on","na"]):
        put("observations","obs"+str(i),trait=tr,taxon=["tx","ty","tz"][i],value=x,note=label)
    put("organisms","unit",taxon="tx",kind="individual",label="fixture",references=["ref"])
    put("populations","pop",taxon="tx",members=["unit"],scope=label)
    put("states","seen",subject="tx",trait=tr,status="observed",value=dict(type="literal",value="off"),
        observations=["obs0"],note=label)
    put("states","gap",subject="tz",trait=tr,status="unknown",value=dict(type="unknown"),observations=["obs2"],note=label)
    put("states","open",subject="pop",trait=tr,status="hypothesis",value=dict(type="candidates",values=["off","on"]),note=label)
    put("states","inference",subject="unit",trait=tr,status="inferred",value=dict(type="literal",value="off"),note=label)
    put("reconstructions","fit",tree="tr",trait=tr,states=["off","on"],method="posterior",
        prior=[0.5,0.5],transitions=[[0.8,0.2],[0.2,0.8]],observations=["obs0","obs1","obs2"],
        code=dict(off=["off"],on=["on"],na=["off","on"]),assumptions=label)
    result=run_model(d,"fit")
    put("states","posterior",subject="root",trait=tr,status="reconstructed",reconstruction="fit",
        value=dict(type="distribution",weights=dict(zip(["off","on"],result["nodes"]["root"]))),note=label)
    put("references","altref",version="1",alphabet="abstract",length=4,accession="fixture-alternative")
    put("homologies","hom",**{"from":"ref","to":"altref"},sourceStart=0,sourceEnd=1,
        targetStart=2,targetEnd=3,orientation="+",mode="exact")
    d["changes"].append(dict(d["changes"][0],id="other.delta",reference="altref",start=2,end=3))
    put("structures","gap.form",kind="indel",meaning="observed",references=["ref","altref"],direction="relative",
        stateBefore=dict(type="unknown"),stateAfter=dict(type="unknown"),context=label,uncertainty=label,
        size=dict(unit="bp",value=1,precision="approximate"),
        junctions=[dict(label="?",unit="bp",resolution="toy",minimum=0,maximum=1)])
    for v in ("aa","bb"):
        put("lineages",v,label=label,scope=label)
    put("lineages","mixed",label=label,scope=label,parents=[dict(lineage=k,weight=w,evidence=ev)
        for k,w in (("aa",0.3),("bb",0.7))])
    put("temporal","age",subject="mixed",unit="Ma",kind="distribution",method="toy",
        points=[dict(age=2,probability=0.3),dict(age=5,probability=0.7)])
    put("temporal","limit",subject="aa",unit="Ma",kind="fossil",method="toy",younger=3)
    for h,a in (("h.aa","h.bb"),("h.bb","h.aa")):
        put("hypotheses",h,title=label,claim=label,prediction=label,test=label,basis="open",
            targets=["gap.form"],alternatives=[a])
    # Three arbitrary symbols on one fictitious tree.
    tree=[dict(id="xroot",parent="",sample="")]
    samples=[]
    scores=[]
    for i,x in enumerate(["xX","yY","zZ"]):
        tree.append(dict(id=x,parent="xroot",sample=x))
        samples.append(dict(sample=x,scientific_name="test-"+x))
        scores.append(dict(**samples[-1],marine=["0","1",""][i],marine_broad=["0","1",""][i],
          submerged=["0","1",""][i],material_direct="0",match="fixture",source="test.source",
          locator="synthetic",possible_issues=""))
    fields={}
    for name,items in (("tree",tree),("sample",samples),("states",scores)):
        p=HERE/"toy"/(name+".tsv")
        write(p,tsv(items))
        fields[name]=(p.relative_to(ROOT).as_posix(),check_file(p))
    put("genealogies","tree.demo",title=label,scope="gene",treeFile=fields["tree"][0],treeDigest=fields["tree"][1],
        sampleFile=fields["sample"][0],sampleDigest=fields["sample"][1],sampleCount=3,nodeCount=4,interpretation=label)
    put("lineages","joined",label=label,scope=label,genealogy="tree.demo",anchor="xroot")
    put("projections","match",event="bx",lineage="joined",status="candidate",note=label,
        matches=[dict(sample="xX",name="test-xX",identity="same_label")])
    put("matrices","table",genealogy="tree.demo",anchor="xroot",file=fields["states"][0],digest=fields["states"][1],
        sampleCount=3,format="habitat-tsv-1",assumptions=label)
    put("reconstructions","cost",matrix="table",field="marine",scope="all",method="sankoff",
        states=["off","on"],trait=tr,costs=[[0,1],[1,0]],root=["off"],assumptions=label)
    verify_resources(validate(d))
    return d


if __name__=="__main__":
    write(HERE/"modern.tel",encode(example()))
