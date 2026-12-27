"""Remove nine overlapping registrations, then test the ten one-sided substitutions."""
from pathlib import Path
from tempfile import TemporaryDirectory
import argparse,sys
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from tibo.systematics import check_file,ensure,tsv,rows
from tibo.systematics.transfer import FOLDER,PRIMARY,path,PANELS,parse_graph,single,TYPES,content
from tibo.systematics.discordant import plans


def evaluate(key,items,folder):
    refs={int(r["k"]):int(r["z"]) for r in rows(folder/"contrast.tsv") if r["kind"]=="control"}
    ensure(len(refs)==len(set(refs.values()))==7392,"wrong reference pool")
    for record,a,b in items:
        for p in (a,b):
            ensure(int(p["k"]) not in refs and int(p["z"]) not in refs.values(),"overlapping control")
    streams=[content(d/"topologies.tsv.gz","locus\ttree") for d in (PRIMARY,path(key))]
    for i,((gene,x),(marker,y),prior) in enumerate(zip(*streams,rows(folder/"contrast"/key/"markers.tsv"),strict=True)):
        ensure(gene==marker==prior["locus"],"incorrect gene order")
        if i%25==0:
            print(key,i,gene,flush=True)
        left,right=parse_graph(x,20485),parse_graph(y,9524)
        shared={k:v for k,v in refs.items() if k in left and v in right}
        ensure(len(shared)==int(prior["controls"]),"different common reference roster")
        saved={}
        for spec,a,b in items:
            fixed=spec["fixed"]=="kew"
            k,z=(int(a[t]) for t in ("k","z"))
            new_k,new_z=(int(b[t]) for t in ("k","z"))
            flags=(k in left,z in right,new_z in right) if fixed else (z in right,k in left,new_k in left)
            tag="missing" if not all(flags) else "insufficient" if len(shared)<3 else "observed"
            result=dict(locus=gene,id=spec["id"],references=len(shared),fixed=int(flags[0]),
                        original=int(flags[1]),alternate=int(flags[2]),status=tag)
            for name,pair in (("linked",(k,z)),("named",(new_k,new_z))):
                if tag=="observed" and pair not in saved:
                    saved[pair]=single(left,right,*pair,shared)
                    ensure(saved[pair]["both"] and saved[pair]["references"]==len(shared),"target unavailable")
                result.update({name+"_"+t:saved[pair][t] if tag=="observed" else "" for t in TYPES})
            yield result


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--folder",type=Path,default=FOLDER)
    p.add_argument("--output",type=Path)
    p.add_argument("--panel",choices=PANELS,action="append")
    a=p.parse_args()
    with TemporaryDirectory() as d:
        dest=a.output or Path(d)/"new"
        dest.mkdir(parents=True,exist_ok=True)
        cases=list(plans(a.folder))
        ensure(len(cases)==10,"unexpected number of substitutions")
        (dest/"registry.tsv").write_text(tsv(r for r,x,y in cases))
        for label in a.panel or ["z24","z24raw","z24cut","z24retained"]:
            (dest/(label+".tsv")).write_text(tsv(evaluate(label,cases,a.folder)))
        if not a.output:
            ensure(all(check_file(p)==check_file(a.folder/"substitutions"/p.name) for p in dest.iterdir()),
                   "substitution test differs")
            print("verified")
