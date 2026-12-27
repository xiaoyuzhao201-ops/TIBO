"""Minimal TEL 0.6 panel, one real contraction of a synthetic split and one missing side."""
from hashlib import sha256
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from tibo import ROOT
from tibo.locus_science import metric_value,parse_tree
from tibo.notation import read_document,encode
from tibo.panel_science import DEFINITIONS
from tibo.research import upgrade,verify_resources
from tibo.systematics import check_file,tsv
from tibo.systematics.panels import summary
from tibo.validate import validate

FIX=ROOT/"tests"/"fixtures"
TOY=FIX/"toy"


def make(pruned=False):
    doc=upgrade(read_document(FIX/"loci.tel"),"test.006")
    if not pruned:
        del doc["inferences"]
    del doc["extensions"]
    doc["tel"]="0.9.0" if pruned else "0.6.0"
    if pruned:
        doc["release"]="test.009"
    prototype=doc["ensembles"].pop()
    old=next(r for r in doc["metrics"] if r["id"]=="toy.q1")
    doc["metrics"]=[m for m in doc["metrics"] if "ensemble" not in m]
    example=[("((1,2),3,4);",(1,1,1,1,1,0,0,0)),
             ("((1,3),2,4);",(1,1,1,1,0,1,0,0)),
             ("(1,2,4);",(1,1,0,1,0,0,0,0)),
             ("(4,3,(2,1));",(1,1,1,1,1,0,0,0))]
    base=example
    for title in (("full","cut","subset","both") if pruned else ("full","cut")):
        example=base.copy()
        def file(name,body):
            p=TOY/("panel-"+title+"-"+name+".tsv")
            p.write_text(body,encoding="ascii")
            return dict(file=p.relative_to(ROOT).as_posix(),digest=check_file(p))
        if title in ("subset","both"):
            example[1]=("(4,2,3);",(0,1,1,1,0,0,0,0))
        if title in ("cut","both"):
            example[0]=("(1,2,3,4);",(1,1,1,1,0,0,0,1))
        manifest=[]
        topologies=[]
        for i,(s,r) in enumerate(example,1):
            locus="g"+str(i)
            parts=set()
            parse_tree(s,4,parts)
            manifest.append(dict(locus=locus,file=locus+".tree",bytes=len(s),sha256=sha256(s.encode()).hexdigest(),
                                 tips=sum(r[:4]),reference=sum(r[:3]),external=r[3],internal=len(parts),
                                 unresolved=sum(r[:4])-3-len(parts)))
            topologies.append(dict(locus=locus,tree=s))
        total=summary("f",[r for _,r in example])
        tables=dict(manifest=tsv(manifest),topologies=tsv(topologies),evidence=tsv([total]),outgroups="tip\tlabel\n4\tO\n",
                    quartets="node\tordered_counts\nf\t"+";".join(",".join(map(str,r)) for _,r in example)+"\n")
        key="panel."+title
        e={**prototype,"id":key,"format":"local-quartets-2","files":{k:file(k,v) for k,v in tables.items()}}
        if title=="cut":
            e["contractionOf"]="panel.full"
        if title in ("subset","both"):
            e["inducedFrom"]="panel.full" if title=="subset" else "panel.cut"
        if title=="both":
            e["contractionOf"]="panel.subset"
        doc["ensembles"].append(e)
        for code in DEFINITIONS:
            doc["metrics"].append({**old,"id":key+"."+code.lower(),"measure":code,"ensemble":key,
                "value":metric_value(total,code),"method":"local-quartets-2"})
    validate(doc)
    verify_resources(doc)
    return doc


if __name__=="__main__":
    (FIX/"panels.tel").write_text(encode(make()),encoding="utf-8")
    (FIX/"induced.tel").write_text(encode(make(True)),encoding="utf-8")
