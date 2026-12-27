"""Matched-tip audit at a selected locus. Never use a taxonomic name to choose paired leaves."""
import argparse
from collections import Counter
import csv
from hashlib import sha256
from math import comb
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE.parent),str(HERE)]
from restrict_loci import restrict,trees,parse_tree
from tibo.systematics import rows,tsv,dump,ensure,check_file,GEN,DATA
from tibo.systematics.paired import DIR,PRIMARY,path
from tibo.systematics.tree import Index
from replay_inference import ARCHIVE,PIVOT
from partition_search import restore,GENES


def omitted(gene):
    """The registered G10 optimum and this omission must both be unique."""
    dag=restore(ARCHIVE/"joint8",GENES,PIVOT)
    q="omit."+gene
    test=next(r for r in rows(ARCHIVE/"omissions/searches.tsv") if r["test"]==q)
    ensure(dag.counts[-1]==1 and test["solutions"]=="1","need unique solutions")
    usage=dag.uses.copy()
    for r in rows(ARCHIVE/"omissions/deviations.tsv.gz"):
        if r["test"]!=q:
            continue
        j=int(r["cluster"])
        ensure(int(r["in_full"])==usage[j] and int(r["uses"])==1-usage[j],"change does not flip the split")
        usage[j]=int(r["uses"])
    ensure(sum(usage)==2*dag.n-3,"inconsistent new topology")
    text={}
    value=0
    for i,u in enumerate(usage):
        if not u:
            continue
        if dag.children[i]:
            (a,b),=[(a,b) for a,b in dag.children[i] if usage[a] and usage[b]]
            text[i]="("+text.pop(a)+","+text.pop(b)+")"
            value+=dag.values[i][a,b]
        else:
            text[i]=str(dag.mask[i].bit_length())
    ensure(len(text)==1,"disconnected reconstruction")
    return "("+text.popitem()[1]+","+str(PIVOT)+");",test,value//2


def select(gene):
    lookup={k:next(t for name,t in trees(p) if name==gene)
            for k,p in (("K",PRIMARY),("Z",path("z24")),("R",path("z24retained")))}
    present=parse_tree(lookup["K"],20485)
    z=parse_tree(lookup["Z"],9524,set())
    ensure(z==parse_tree(lookup["R"],9524,set()),"mismatched control")
    samples={int(r["pair"]):r for r in rows(DIR/"materials.tsv") if int(r["k"]) in present and int(r["z"]) in z}
    left={int(r["k"]):i for i,r in samples.items()}
    right={int(r["z"]):i for i,r in samples.items()}
    zt=Index(rows(GEN/"nuclear.tsv.gz"))
    estimate,trial,fullscore=omitted(gene)
    info=dict(K=restrict(lookup["K"],left),Z=restrict(lookup["Z"],right),R=restrict(lookup["R"],right),
              Kref=restrict((ARCHIVE/"published.nwk").read_text().replace("x",""),left),
              Zref=restrict(zt.newick(tip_labels={s:str(i) for i,s in enumerate(zt.tips,1)},internal=False),right),
              G10=restrict((ARCHIVE/"joint8/solution.nwk").read_text().replace("x",""),left),
              omit=restrict(estimate,left))
    for k,v in info.items():
        ensure(parse_tree(v,7401,set() if k in ("Z","R") else None)==samples.keys(),"misaligned candidate")
    observed=next(r for r in rows(DIR/"loci.tsv") if r["locus"]==gene)
    ensure(observed["k_sha256"]==sha256(info["K"].encode()).hexdigest() and
           observed["z_sha256"]==sha256(info["Z"].encode()).hexdigest(),"paired key mismatch")
    return info,samples,trial,fullscore


def counts(command,binary):
    sent="7401\n"+"".join(f"{name} {a} {b}\n" for name,(a,b) in command.items())
    for line in subprocess.check_output(binary,input=sent.encode()).decode().splitlines():
        key,n,same,conflict,star,total=line.split("\t")
        a,b=key.split(".")
        yield dict(left=a,right=b,index=int(n),same=int(same),conflict=int(conflict),unresolved=int(star),
                   total=int(total),fraction=format(int(same)/int(total),".15g"))


def run(gene,exe,target):
    info,samples,trial,fullscore=select(gene)
    query={}
    for i,a in enumerate(info):
        if a in ("Z","R"):
            continue
        for j,b in enumerate(info):
            if b in ("Z","R") or j>i:
                query[a+"."+b]=(info[a],info[b])
    result=list(counts(query,[exe]))
    n=len(samples)
    ensure(len(result)==len(query) and all(x["index"]==n and x["total"]==comb(n,4) for x in result),
           "unmatched sample counts")
    print("shared",n,"comparisons",len(result),"full score at omission solution",fullscore,flush=True)
    local=list(counts({"K.Z":query["K.Z"]},[exe,"--terminals"]))
    ensure(local.pop(0)==result[0] and {x["index"] for x in local}==samples.keys(),"marginal coverage")
    for field in ("same","conflict","unresolved","total"):
        ensure(sum(x[field] for x in local)==4*result[0][field],"marginals differ")
    names={r["sample"]:r for r in rows(DATA/"kew4/kew4_samples.tsv.gz")}
    ranks=sorted(local,key=lambda r:(r["same"],r["index"]))
    def append(r):
        pair=samples[r["index"]]
        name=names[pair["kew"]]
        return dict(pair=r["index"],kew=pair["kew"],nuclear=pair["nuclear"],label=name["scientific_name"],
                    reference_order=name["order"],same_literal=pair["same_literal"],
                    **{k:v for k,v in r.items() if k not in ("left","right","index")})
    labels=[append(r) for r in ranks]
    def by_order(group):
        total=sum(x["total"] for x in group)
        cases=Counter(x["same_literal"] for x in group)
        return dict(order=group[0]["reference_order"],n=len(group),literal=cases["1"],
            **{k:sum(x[k] for x in group) for k in ("same","conflict","unresolved")},
            total=total,average=format(sum(x["same"] for x in group)/total,".15g"))
    orders=[by_order([x for x in labels if x["reference_order"]==order]) for order in
            sorted({r["reference_order"] for r in labels})]
    orders.sort(key=lambda r:float(r["average"]))
    roster=(GENES.parent/"genes.txt").read_text().splitlines()
    i=roster.index(gene)
    kept={r["source"] for r in rows(ARCHIVE/"hierarchy.tsv.gz")}
    nodes=list(rows(ARCHIVE/"omissions/branches.tsv.gz"))
    changed=[r for r in nodes if r["loo"][i]!="F"]
    ensure(not kept&{r["node"] for r in changed} and len(changed)==int(trial["absent"]),
           "retained hierarchy changed")
    forms=Counter(r["forced"] for r in changed)
    print("absent",len(changed),"unique removal",forms["352"],"lowest",labels[0],flush=True)
    summary=dict(locus=gene,only_failure_in_loo=forms["352"],retained_changed=0,trial=trial,
                 full_score_at_omission=fullscore,
                 marginals_total_four_times=True,paired=n,below_half=sum(2*x["same"]<x["total"] for x in labels))
    for key,body in (("scores.tsv",tsv(result)),("marginal.tsv",tsv(labels)),("groups.tsv",tsv(orders)),
                     ("changed.tsv",tsv(changed)),("summary.json",dump(summary))):
        yield key,body


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--gene",default="6498")
    p.add_argument("--binary",type=Path)
    p.add_argument("--output",type=Path)
    a=p.parse_args()
    with TemporaryDirectory() as d:
        tmp=Path(d)
        exe=a.binary.resolve() if a.binary else tmp/"count"
        if not a.binary:
            subprocess.run(["c++","-std=c++17","-Wall","-Wextra","-O3",str(HERE/"poly_agreement.cpp"),"-o",exe],
                           check=True)
        if a.output:
            a.output.mkdir()
        for key,value in run(a.gene,exe,tmp):
            if a.output:
                (a.output/key).write_text(value)
            else:
                ensure(a.gene=="6498" and (HERE.parent/"docs/research"/("97-"+key)).read_text()==value,
                       "changed audit "+key)
