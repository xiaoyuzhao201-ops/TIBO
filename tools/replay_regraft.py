"""Record or replay terminal relocations without storing working matrices.

replay verifies the entire schedule, path packing, accepted gains, moves,
and both checkpoint hashes. endpoints adds full fresh scoring/scanning of
the last unmodified tree. all recomputes every scan, score and NNI choice.
"""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
from optimize_spr import choose,moved,run,load_table,compile_cpp,visible
from replay_inference import (ARCHIVE,GENES,PIVOT,STARTS,ROUNDS,score,score_table,fingerprint,
                              topology,endpoint,read_genes,real_counts)
from tibo.systematics import DATA,ensure,rows,dump,tsv,check_file
from tibo.validate import read

REGRAFT=DATA/"regraft"
PRIMARY=("search","after",*STARTS)
HALVES=("half0","half1")


def seed(base,name):
    if name=="internal":
        return base/"search-internal/step-0036.nwk"
    if name.startswith("bound-"):
        _,kind,number,*choices=name.split("-")
        ensure(kind in ("full",*HALVES) and number.isdigit() and
               (not choices or len(choices)==1 and choices[0].isdigit()),"invalid conditional run")
        file=f"alternative-{choices[0]}.nwk" if choices else "solution.nwk"
        return base/"crown"/kind/("step"+number)/file
    if name in HALVES:
        j=int(name[-1])
        return DATA/f"crossfit/search-group{j}/step-{(41,54)[j]:04d}.nwk"
    if name=="search":
        return ARCHIVE/f"joint{ROUNDS}/solution.nwk"
    if name=="after":
        return base/"refit/joint2/solution.nwk"
    if name in STARTS:
        return endpoint(ARCHIVE,name)
    fit,_,choice=name.partition("-")
    ensure(fit.startswith("confirm") and fit[7:].isdigit() and (not choice or choice.isdigit()),
           "unknown starting tree "+name)
    return base/("fit"+fit[7:])/(f"alternative-{choice}.nwk" if choice else "solution.nwk")


def record(temp,base,name):
    """Assemble the compact ledger from one completed working directory."""
    ledger(temp/("spr" if name=="internal" else name),base/name)


def ledger(src,out):
    out.mkdir(parents=True)
    for key in ("inputs.json","summary.json","solution.nwk"):
        shutil.copyfile(src/key,out/key)
    transcript=[]
    for j in range(read(src/"summary.json")["sweeps"]):
        k=f"round-{j:03d}"
        cfg=read(src/(k+".json"))
        ensure(check_file(src/(k+".nwk"))==cfg["before"],"lost initial tree")
        if cfg["selected"]:
            cfg["placed"]=check_file(src/(k+".placed.nwk"))
        cfg["components"]=check_file(src/(k+".scores.tsv"))
        transcript.append(cfg)
        shutil.copyfile(src/(k+".tsv.gz"),out/(k+".tsv.gz"))
    (out/"trajectory.json").write_text(json.dumps(transcript,separators=(",",":"))+"\n")
    shutil.copyfile(src/(k+".scores.tsv"),out/"scores.tsv")


def verify(base,name,mode="replay",scan=None,agreement=None,restore=None):
    folder=base/name
    start=seed(base,name)
    ingroup=20475 if name.startswith("bound-") else 0
    group=name.split("-")[1] if ingroup else name
    pivot=1 if name=="internal" else PIVOT
    tree=topology(start,pivot,20475 if name=="internal" else 20485)
    if name=="internal":
        from ingroup import prepare
        with TemporaryDirectory() as d:
            tmp=Path(d)
            prepare(tmp)
            genes=read_genes(tmp/"ingroup.tsv.gz")
            manifest=list(rows(tmp/"manifest.tsv"))
            ensure(check_file(tmp/"manifest.tsv")==check_file(start.parent/"manifest.tsv"),
                   "internal roster differs")
    else:
        genes=read_genes(GENES)
        manifest=list(rows(DATA/"loci/manifest.tsv"))
    if group in HALVES:
        k=int(group[-1])
        genes=b"".join(genes.splitlines(keepends=True)[k::2])
        manifest=manifest[k::2]
    return replay(folder,name,start,pivot,tree,ingroup,genes,manifest,mode,scan,agreement,restore)


def replay(folder,name,start,pivot,tree,ingroup,genes,manifest,mode="replay",scan=None,agreement=None,restore=None):
    """Replay the same ledger on explicitly provided terminals and locus denominators."""
    doc=read(folder/"inputs.json")
    info=read(folder/"summary.json")
    logs=read(folder/"trajectory.json")
    ensure(doc==dict(initial=check_file(start),genes=sha256(genes).hexdigest(),anchor=pivot,
             score=info["score"]-info["improvement"],total=info["total"],algorithm="terminal-paths-1",
             **({"ingroup":ingroup} if ingroup else {})),
             "bad run metadata")
    ensure(len(logs)==info["sweeps"] and 0<len(logs)<=1000,"missing batches")
    full=list(range(1,tree.n+1))
    queries=full
    current=doc["score"]
    if restore:
        sub=restore/name
        sub.mkdir(parents=True)
    for j,r in enumerate(logs):
        k=f"round-{j:03d}"
        last=j+1==len(logs)
        fresh=mode=="all" or (mode=="endpoints" and last)
        ensure((r["round"],r["score"],r["before"],r["tested"],r["full"])==
               (j,current,fingerprint(tree),len(queries),queries==full),"bad trajectory "+k)
        if restore:
            (sub/(k+".nwk")).write_text(tree.newick()+"\n")
        tests=load_table(folder/(k+".tsv.gz"))
        ensure([v["tip"] for v in tests]==queries,"changed test panel")
        for v in tests:
            ensure(tree.adj[v["tip"]][0]==tree.pre[v["original_edge"]-1] and
                   1<=v["best_edge"]<=len(tree.pre) and 0<=v["gain"]<=v["total"] and
                   0<v["best_count"]<=len(tree.pre)-2 and 0<=v["genes"]<=len(manifest),
                   "wrong scan dimensions or scoring")
        if fresh:
            again=run(tree,queries,genes,scan,block=min(21000,24000000//len(queries)),ingroup=ingroup)
            ensure(tests==again,"different terminal scan "+k)
        batch,gain,available=choose(tree,tests)
        ensure((r["selected"],r["gain"],r["improvable"],r["tied"])==
               ([v["tip"] for v in batch],gain,available,sum(v["best_count"]>1 for v in tests)),
               "path selection differs")
        if batch:
            tree=moved(tree,batch)
            ensure(fingerprint(tree)==r["placed"],"bad intermediate tree")
            current+=gain
            if restore:
                (sub/(k+".placed.nwk")).write_text(tree.newick()+"\n")
        sequence=r["interchanges"]
        ensure(len(sequence)<=5,"too many NNI rounds")
        for i,step in enumerate([*sequence,None]):
            if step:
                ensure(0<step["gain"] and step["score"]==current and
                       0<len(step["edges"])<=step["active"],"NNI step mismatch")
                moves=[(tree.edges[a],b) for a,b in step["edges"]]
            if fresh:
                value,total,parts,table=score(tree,agreement,genes)
                ensure(value==current and total==info["total"],"objective mismatch")
                table=visible(tree,table,ingroup)
                actual,delta,active=tree.select(table)
                if step:
                    ensure((actual,delta,active)==(moves,step["gain"],step["active"]),"NNI choice mismatch")
                else:
                    ensure(r["improvable_nni"]==active and
                           sha256(score_table(parts).encode()).hexdigest()==r["components"],
                           "different final score table")
                    if last:
                        ensure(info["nni_ties"]==sum(max(y,z)==x for x,y,z,n in table.values()),"wrong NNI ties")
            if step:
                tree=tree.changed(moves)
                current+=step["gain"]
                if restore:
                    (sub/(k+f".nni{i}.nwk")).write_text(tree.newick()+"\n")
        ensure(r["now"]==current and r["after"]==fingerprint(tree) and
               (len(sequence)==5 or not r["improvable_nni"]),"movement chain broken")
        ensure(last==(not batch and not sequence and queries==full),"premature stop")
        active=[v["tip"] for v in tests if v["gain"]]
        queries=active if batch and len(active)>8 and (j+1)%5 else full
    real_counts(folder/"scores.tsv",current,manifest)
    ensure(current==info["score"] and r["tied"]==info["terminal_ties"] and
           check_file(folder/"solution.nwk")==r["after"] and check_file(folder/"scores.tsv")==r["components"]
           and sum(int(q["total"]) for q in rows(folder/"scores.tsv"))==info["total"],"endpoint mismatch")
    if restore:
        for k in ("solution.nwk","summary.json"):
            shutil.copyfile(folder/k,sub/k)
    print(name,mode,info["sweeps"],"sweeps",sum(r["tested"] for r in logs),"relocations tested",
          sum(len(r["selected"]) for r in logs),"chosen",
          sum(len(s["edges"]) for r in logs for s in r["interchanges"]),"NNI swaps",
          current,"of",info["total"],flush=True)


def compilers(tmp):
    scan,agreement=tmp/"scan",tmp/"agreement"
    compile_cpp(scan)
    subprocess.run(["c++","-std=c++17","-O3",str(HERE/"agreement.cpp"),"-o",agreement],check=True)
    return scan,agreement


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--archive",type=Path,default=REGRAFT)
    p.add_argument("--from-runs",type=Path,help="record in new directories before verifying")
    p.add_argument("--restore-steps",type=Path)
    p.add_argument("--start",action="append",help="one or more start names, otherwise all archived starts")
    p.add_argument("--mode",choices=("replay","endpoints","all"),default="replay")
    a=p.parse_args()
    names=a.start or [*PRIMARY,*HALVES,"internal",
        *sorted(p.name for p in a.archive.iterdir() if p.is_dir() and p.name.startswith(("confirm","bound-")))]
    with TemporaryDirectory() as d:
        binaries=compilers(Path(d)) if a.mode!="replay" else (None,None)
        for name in names:
            seed(a.archive,name)
            if a.from_runs:
                record(a.from_runs,a.archive,name)
            verify(a.archive,name,a.mode,*binaries,a.restore_steps)
