"""G48. Project every G44 maximal choice back to the exact 362-unit placement domain."""
import argparse
import gzip
from collections import Counter,defaultdict
from hashlib import sha256
from pathlib import Path

from .benchmark import deliver
from .boundary_input import STUDY,LAYERS,Design
from .boundary_logic import Framework,requirements
from .histories import slices
from .placement_input import conditioned,products
from .sensitivity_results import block_source,PANELS
from .systematics import dump,ensure,rows

VERSION="g20261227.48"
HOME=STUDY/"g48"
OUTPUT=HOME/"domains"
G44=STUDY/"g44/results"


def read44(name):
    file=G44/name
    meta=next(r for r in rows(G44/"manifest.tsv") if r["file"]==name)
    body=gzip.decompress(file.read_bytes()) if file.suffix==".gz" else file.read_bytes()
    ensure(sha256(body).hexdigest()==meta["sha256"] and body.count(b"\n")==int(meta["rows"])+1,"bad G44 input")
    return rows(file)


def contracted(terms,frame,text):
    discard=set()
    for name in filter(None,text.split(",")):
        n,b,a=name.split("/")
        discard.add((frame.id[n,b],a))
    ensure(discard<=terms,"unknown withdrawal")
    result=frame.closure.solve(terms-discard)
    ensure(result.feasible,"incompatible retained requirements")
    return result


def check():
    baseline={(t[0],t[1]):s for t,r,s,v in products()}
    old=slices()["g28_working"]
    design=Design()
    frames={l:Framework(design,l) for l in LAYERS}
    plans={(r["panel"],r["layer"],r["dropped"]):r for r in read44("plans.tsv.gz")}
    dimensions=defaultdict(dict)
    for r in read44("locations.tsv.gz"):
        if r["scope"]=="split":
            dimensions[r["panel"],r["layer"],r["domain"]][r["block"]]=set(r["locations"].split(","))
    summaries={(r["panel"],r["layer"],r["family"],r["domain"]):r for r in read44("local.tsv.gz") if r["scope"]=="split"}
    signatures=defaultdict(int)
    distinct=defaultdict(dict)
    audits=[]
    details=list(rows(STUDY/"g44/independent/split.tsv"))
    for panel in PANELS:
        matrix=requirements(block_source(panel))
        for layer,frame in frames.items():
            terms=frame.demands(matrix[layer])["split"]
            base=baseline[panel,layer]
            for entry in details:
                if entry["panel"]!=panel or entry["layer"]!=layer:
                    continue
                result=contracted(terms,frame,entry["dropped"])
                ref=plans.pop((panel,layer,entry["dropped"]))
                domain=ref["domain"]
                actual=conditioned(frame,result,old)
                ensure({k:set(v) for k,v in actual.options.items()}==dimensions[panel,layer,domain] and
                       actual.parent==base.parent and actual.blocks==base.blocks and actual.anchors==base.anchors,
                       "G44 domain or slice mismatch")
                ensure(all(set(v)<=set(base.options[k]) for k,v in actual.options.items()),"larger domain after restriction")
                ensure(distinct[panel,layer].setdefault(domain,actual.options)==actual.options,"ambiguous domain")
                for f in ("maximal","maximum") if entry["maximum"]=="1" else ("maximal",):
                    key=panel,layer,f,domain
                    signatures[key]+=1
                    ensure(int(summaries[key]["positions"])==actual.count,"position count mismatch")
                audits.append(dict(panel=panel,layer=layer,plan=ref["plan"],maximum=entry["maximum"],
                          retained=len(result.requirements),domain=domain,placements=actual.count))
            print(panel,layer,len(audits),flush=True)
    ensure(not plans and signatures=={k:int(r["plans"]) for k,r in summaries.items()} and len(audits)==206,
           "incomplete maximal selection")
    detail=[]
    for (panel,layer),domains in distinct.items():
        space=baseline[panel,layer]
        changed={b for possible in domains.values() for b,loc in possible.items() if loc!=space.options[b]}
        ensure(len(changed)==(layer=="working"),"expected at most one varying block")
        b=next(iter(changed),"")
        all_places=space.options[b] if b else ("*",)
        mapping={k:set(v[b]) if b else {"*"} for k,v in domains.items()}
        maximal=set.union(*mapping.values())
        widest=set.union(*(v for k,v in mapping.items() if (panel,layer,"maximum",k) in signatures))
        ensure(widest<=maximal<=set(all_places),"invalid domain unions")
        for label,selected in [("deferred",set(all_places)),*sorted(mapping.items()),
                    ("maximal_union",maximal),("maximum_union",widest),("gap",set(all_places)-maximal)]:
            n=len(selected)
            values=[x for x in all_places if x in selected]
            detail.append(dict(panel=panel,layer=layer,domain=label,block=b,n=n,
                          owners=",".join(values),placements=space.count//len(all_places)*n))
    return {"plans":audits,"domains":detail,"summary.json":dump({"version":VERSION,"plans":len(audits),
           "local_domains":len(dimensions),"sets":len(detail)})}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path)
    a=p.parse_args()
    print(deliver(a.out or OUTPUT,check(),not a.out))
