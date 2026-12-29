"""G45. Read any internal branch subset and verify all minimal certificates offline."""
import argparse
import json
from collections import defaultdict

from .branch_histories import HOME,RESULTS,VERSION,Cube,at,analyze
from .branch_support import OUTPUT as SUPPORT
from .character import ROOTS,RATES,compact
from .early_decisions import source
from .placement_input import LAYERS
from .placement_results import TREATMENTS,RESULTS as G42
from .systematics import dump,ensure,rows,tsv


def condition(row):
    return tuple(row[k] for k in ("layer","treatment","root","cost"))


def outcomes():
    mapped=defaultdict(dict)
    for r in rows(source(RESULTS,"classes.tsv.gz")):
        s=(int(r["score"]),tuple(tuple(int(n) for n in v.split(",")) for v in r["optima"].split("|")))
        m=int(r["masks"],16)
        table=mapped[condition(r)]
        ensure(s not in table and m.bit_count()==int(r["trees"]) and (m&-m).bit_length()-1==int(r["first"]),
               "class size or order mismatch")
        table[s]=m
    return mapped


def verify():
    """Reconstruct certificates, neighboring scores, full digests and all controls from the bitmaps."""
    for folder in (RESULTS,SUPPORT):
        for key in json.loads((folder/"manifest.json").read_text()):
            source(folder,key)
    controls={condition(r):r for r in rows(source(G42,"controls.tsv.gz")) if r["panel"]=="g40"}
    cover=outcomes()
    output=defaultdict(list)
    for (layer,t,root,cost),groups in cover.items():
        cube=Cube(6 if layer=="working" else 17)
        params=dict(layer=layer,treatment=t,root=root,cost=cost)
        analyze(cube,groups,params,controls.pop((layer,t,root,cost)),output)
    ensure(not controls and len(cover)==144,"missing model")
    for name,values in output.items():
        key=name if "." in name else name+".tsv.gz"
        ensure(list(rows(source(RESULTS,key)))==[{k:str(v) for k,v in r.items()} for r in values],"replay differs "+key)
    digests=source(RESULTS,"digests.tsv")
    ensure(digests.read_bytes()==(HOME/"independent/digests.tsv").read_bytes(),"different independent enumerations")
    return dict(version=VERSION,models=len(cover),masks=sum(x["trees"] for x in output["digests.tsv"]),
                adjacent_comparisons=sum(x["trees"]*((6 if x["layer"]=="working" else 17))//2 for x in output["digests.tsv"]),
                checked_against_independent=True,original_observations_reloaded=False)


def query(layer="strict",treatment="native",root="0",cost="1:1",mask=None,node=None):
    key=layer,treatment,root,cost
    branches=[r for r in rows(source(RESULTS,"branches.tsv")) if r["layer"]==layer]
    cube=Cube(len(branches))
    ensure(key in (groups:=outcomes()),"unknown treatment")
    table=groups[key]
    cube.validate(table)
    mask=cube.last if mask is None else mask
    ensure(0<=mask<cube.size,"branch subset outside this layer")
    best,v=at(table,mask)
    def names(k):
        return [r["node"] for r in branches if (1<<int(r["bit"]))&k]
    cert=[]
    for item in rows(source(RESULTS,"certificates.tsv.gz")):
        if condition(item)==key:
            cert.append({"goal":item["goal"],"test":item["test"],"sets":[
                  {"mask":q,"branches":names(q)} for q in map(int,filter(None,item["masks"].split(",")))]})
    data={"version":VERSION,"condition":key,"mask":mask,"selected":names(mask),"score":best,"optima":v,
          "certificates_against_full":cert}
    if node:
        real=next((r for r in branches if r["node"]==node),None)
        ensure(real is not None,"not a new induced branch in this layer")
        data["branch"]=real
        data["matched_effects"],=(r for r in rows(source(RESULTS,"effects.tsv.gz"))
             if condition(r)==key and r["bit"]==real["bit"])
        proof=[r for r in rows(source(SUPPORT,"proofs.tsv.gz")) if r["layer"]==layer and r["node"]==node]
        data["requirements"]=proof
        triggers={(r["source_node"],r["source_block"],r["source_action"]) for r in proof}
        data["triggers"]=[r for r in rows(source(SUPPORT,"profiles.tsv.gz")) if (r["node"],r["block"],r["action"]) in triggers]
    return data


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("layer",choices=LAYERS,nargs="?",default="strict")
    p.add_argument("--treatment",choices=TREATMENTS,default="native")
    p.add_argument("--root",choices=ROOTS,default="0")
    p.add_argument("--cost",choices=tuple(RATES),default="1:1")
    p.add_argument("--mask",type=int)
    p.add_argument("--node")
    p.add_argument("--verify",action="store_true")
    a=p.parse_args()
    try:
        print(dump(verify() if a.verify else query(a.layer,a.treatment,a.root,a.cost,a.mask,a.node)))
    except ValueError as err:
        p.error(str(err))
