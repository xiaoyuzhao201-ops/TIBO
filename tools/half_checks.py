"""Audit all tied optima of a single training fold on unseen loci.

No full-data candidate, peer study or published reference topology enters
this scoring step. Neighbourhoods repeated across trees are scored once.
"""
import argparse
from collections import Counter
from hashlib import sha256
import mmap
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
from crossfit import (METRICS,GENES,summary,edge_grade,pooled_grade,score,score_table,
                      topology,flowering,read_genes,side_digest,RECORD,writer,
                      check_file,ensure,write,dump,tsv,extract)
from crown_series import latest,variants,read
from replay_regraft import REGRAFT


def audits(archive,fold,binary,tmp,out):
    base=latest(archive,"half"+str(fold))
    evaluate(base,fold,binary,tmp,out)


def evaluate(base,fold,binary,tmp,out,*,n=20475,source=GENES,ledger=None,series=11):
    meta=read(base/"summary.json")
    max_ties=int(meta["ties"])
    full=read_genes(source)
    parts=full.splitlines(keepends=True)
    roster=(GENES.parent/"genes.txt").read_text().splitlines()
    ensure(len(parts)==len(roster)==353 and int(meta["genes"])==len(parts[fold::2]),"unexpected panel size")
    by_set={}
    sets={}
    uses=Counter()
    vectors={}
    records={}
    conditions={}
    scores=[]
    held=b"".join(parts[1-fold::2])
    train=b"".join(parts[fold::2])
    cells=tmp/"cells"
    with writer(out/"alternatives.tsv.gz") as differences,writer(out/"quartets.tsv.gz") as details:
        details.writerow(["neighbourhood","ordered_counts"])
        differences.writerow(["representative","node","neighbourhood"])
        for rank,(label,path) in enumerate(variants(base)):
            t=topology(path,n+1,n+10)
            _,indices=flowering(t,n,series=series)
            # The trial count is checked by replaying every full training score.
            value,den,genes,local=score(t,binary,train)
            ensure((value,den)==(meta["score"],meta["total"]),"training representative differs from optimum")
            ensure([str(i) for i,x,y in genes]==roster[fold::2],"wrong training set")
            if not rank:
                ensure(score_table(genes)==(ledger or base/"scores.tsv").read_text(),"training ledger changed")
            value,den,genes,other=score(t,binary,held)
            ensure([str(i) for i,x,y in genes]==roster[1-fold::2],"wrong test set")
            if not rank:
                write(out/"heldout.tsv",score_table(genes))
            scores.append(dict(rank=rank,tree=check_file(path),heldout=value,opportunities=den))
            todo=[]
            current={}
            for mask,(k,i,arms) in indices.items():
                digest=side_digest(arms)
                node=by_set.setdefault(mask,f"h{fold}-"+k[4:] if not rank else f"h{fold}-r{rank}-"+k[4:])
                if not rank:
                    sets[node]=digest
                uses[node]+=1
                if digest not in vectors:
                    vectors[digest]=len(vectors)+1
                    todo.append((mask,node,i,digest))
                if rank and sets.get(node)!=digest:
                    differences.writerow([rank,node,vectors[digest]])
                current[node]=digest
            if rank:
                for node in sets.keys()-current.keys():
                    # Collect missing nodes in source order below.
                    ensure(uses[node]<rank+1,"inconsistent use counts")
                for node in sets:
                    if node not in current:
                        differences.writerow([rank,node,""])
            print("train",fold,"tree",rank,"heldout",value,"unique local tests",len(todo),flush=True)
            if todo:
                score(t,binary,full,cells=cells)
                with cells.open("rb") as f,mmap.mmap(f.fileno(),0,access=mmap.ACCESS_READ) as mat:
                    for mask,node,i,digest in todo:
                        v=vectors[digest]
                        data=extract(mat,t,i)
                        units=list(RECORD.iter_unpack(data))
                        a=summary(node,units[fold::2])
                        b=summary(node,units[1-fold::2])
                        ensure(pooled_grade(a)!="worse","unexpected NNI improvement")
                        for counts,scale in ((a,local),(b,other)):
                            ensure(tuple(counts["quartets_"+s] for s in ("ab","ac","bc"))==scale[t.edges[i]][:3],
                                   "held-out neighbourhood disagrees with all-gene NNI counts")
                        ok=all(edge_grade(r)=="robust" and pooled_grade(r)=="better" for r in (a,b))
                        rec=dict(node=node,neighbourhood=v,tips=mask.bit_count(),
                                 split_sha256=sha256(mask.to_bytes(2560,"little")).hexdigest(),
                                 arms_sha256=digest,cells_sha256=sha256(data).hexdigest(),
                                 train=edge_grade(a),test=edge_grade(b),train_pooled=pooled_grade(a),
                                 test_pooled=pooled_grade(b),passes=int(ok))
                        for prefix,result in (("train",a),("test",b)):
                            for m in METRICS:
                                rec[prefix+"_"+m]=result[m]
                        records[digest]=rec
                        conditions.setdefault(node,[]).append(ok)
                        details.writerow([v,";".join(",".join(map(str,x)) for x in units)])
                cells.unlink()
    with writer(out/"edges.tsv.gz") as f:
        f.writerow([*next(iter(records.values())).keys(),"representative","found","neighbourhoods","passes_all"])
        for digest,r in records.items():
            k=r["node"]
            f.writerow([*r.values(),int(sets.get(k)==digest),uses[k],len(conditions[k]),
                        int(uses[k]==max_ties and all(conditions[k]))])
    forced=sum(u==max_ties for u in uses.values())
    ensure(len(scores)==max_ties and sum(uses.values())==len(sets)*max_ties and len(sets)==n-2,
           "incomplete optimal set")
    write(out/"solutions.tsv",tsv(scores))
    stats=dict(method="tied-two-way-1",fold=fold,training=meta["genes"],test=len(genes),
           genes_sha256=check_file(source),training_sha256=sha256(train).hexdigest(),test_sha256=sha256(held).hexdigest(),
           score=meta["score"],total=meta["total"],representatives=max_ties,
           unique_splits=len(uses),unique_neighbourhoods=len(records),forced=forced,
           stable_neighbourhoods=sum(uses[k]==max_ties and len(x)==1 for k,x in conditions.items()),
           robust_heldout=sum(uses[k]==max_ties and all(x) for k,x in conditions.items()),
           heldout=scores[0]["heldout"],denominator=scores[0]["opportunities"],
           minimum=min(r["heldout"] for r in scores),maximum=max(r["heldout"] for r in scores))
    write(out/"summary.json",dump(stats))
    print(stats,flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("fold",type=int,choices=(0,1))
    p.add_argument("--archive",type=Path,default=REGRAFT)
    p.add_argument("--output",type=Path)
    p.add_argument("--binary",type=Path)
    a=p.parse_args()
    with TemporaryDirectory() as td:
        tmp=Path(td)
        exe=a.binary.resolve() if a.binary else tmp/"agreement"
        if not a.binary:
            subprocess.run(["c++","-std=c++17","-Wall","-Wextra","-O3",str(HERE/"agreement.cpp"),"-o",exe],check=True)
        out=a.output or tmp/"output"
        out.mkdir()
        audits(a.archive,a.fold,exe,tmp,out)
        if not a.output:
            for f in sorted(out.iterdir()):
                ensure(check_file(f)==check_file(a.archive/"heldout"/str(a.fold)/f.name),"fold drift "+f.name)
