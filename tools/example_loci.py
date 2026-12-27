"""Write a four-gene abstract example with one missing side. No biological data."""
from hashlib import sha256
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from tibo import ROOT
from tibo.catalog import pair
from tibo.locus_science import metric_value
from tibo.notation import read_document,encode
from tibo.research import upgrade,verify_resources
from tibo.systematics import check_file,tsv
from tibo.systematics.loci import summary
from tibo.validate import validate

FIX=ROOT/"tests"/"fixtures"
TOY=FIX/"toy"


def make(tied=False,consistent=False):
    doc=upgrade(read_document(FIX/"modern.tel"),"test.005")
    del doc["inferences"]
    del doc["extensions"]
    doc["tel"]="0.5.0"
    old=next(g for g in doc["genealogies"] if g["id"]=="tree.demo")
    def file(name,body):
        p=TOY/(("adjacent-" if consistent else "tied-" if tied else "gene-")+name+".tsv")
        p.write_text(body,encoding="ascii")
        return dict(file=p.relative_to(ROOT).as_posix(),digest=check_file(p))
    tree=file("reference","id\tparent\tsample\nr\t\t\nf\tr\t\nx\tf\txX\ny\tf\tyY\nz\tr\tzZ\n")
    doc["genealogies"].append({**old,"id":"tree.binary","nodeCount":5,"treeFile":tree["file"],
                                "treeDigest":tree["digest"]})
    # Reference f has A=1, B=2, C=3. D is the one external label.
    example=[("((1,2),3,4);",(1,1,1,1,1,0,0)),
             ("((1,3),2,4);",(1,1,1,1,0,1,0)),
             ("(1,2,4);",(1,1,0,1,0,0,0)),
             ("(4,3,(2,1));",(1,1,1,1,1,0,0))]
    if tied:
        example[2]=("(2,4,(3,1));",(1,1,1,1,0,1,0))
    if consistent:
        example=[example[0]]*4
    manifest=[]
    topologies=[]
    for i,(s,r) in enumerate(example,1):
        locus="g"+str(i)
        manifest.append(dict(locus=locus,file=locus+".tree",bytes=len(s),sha256=sha256(s.encode()).hexdigest(),
                             tips=sum(r[:4]),flowering=sum(r[:3]),external=r[3],integer=0,decimal=0,
                             blank=sum(r[:4])-3))
        topologies.append(dict(locus=locus,tree=s))
    ev=["test.line"]
    comment=pair("符号测试，非真实序列。","Synthetic abstract labels only.")
    total=summary("f",[r for _,r in example])
    tables=dict(manifest=tsv(manifest),topologies=tsv(topologies),evidence=tsv([total]),outgroups="tip\tlabel\n4\tO\n",
                quartets="node\tordered_counts\nf\t"+";".join(",".join(map(str,r)) for _,r in example)+"\n")
    doc["ensembles"].append(dict(id="toy.loci",format="local-quartets-1",reference="tree.binary",
        locusCount=4,externalCount=1,files={k:file(k,v) for k,v in tables.items()},assumptions=comment,evidence=ev))
    doc["lineages"].append(dict(id="toy.edge",label=comment,scope=comment,genealogy="tree.binary",anchor="f",evidence=ev))
    for code in ("gCF","q1","q2","q3"):
        doc["metrics"].append(dict(id="toy."+code.lower(),target="toy.edge",axis="concordance",measure=code,
            ensemble="toy.loci",value=metric_value(total,code),method="local-quartets-1",definition=comment,evidence=ev))
    validate(doc)
    verify_resources(doc)
    return doc


if __name__=="__main__":
    (FIX/"loci.tel").write_text(encode(make()),encoding="utf-8")
