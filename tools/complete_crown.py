"""Close the local candidate set, rescan for conditional terminal moves and finish.

This orchestration is optional. Each step is a standalone command, can be
resumed at completed files, and has its own replay procedure. Only the
canonical tree is used to generate a fresh terminal scan at each step.
"""
import argparse
from pathlib import Path
from tempfile import TemporaryDirectory
import subprocess
import sys

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
from crown_fit import genes,M
from crown_series import latest,read,ensure
from replay_regraft import seed


def cmd(program,*values):
    args=[sys.executable,"-IBu",str(HERE/(program+".py")),*map(str,values)]
    print("run",*args[2:],flush=True)
    subprocess.run(args,check=True)


def solve(archive,tmp,runs,kind,matrix):
    raw=genes(kind,tmp)
    root=archive/"crown"/kind
    def extend(num,*optional):
        cmd("crown_fit",kind,"--archive",archive,"--append",num,*optional)
    if not (root/"step1").is_dir():
        ensure(kind!="full","specify the initial full fit with crown_fit first")
        extend(1)
    while True:
        home=latest(archive,kind,False)
        info=read(home/"summary.json")
        num=info["round"]
        ensure(num<50,"inspect the expansion trajectory")
        if info["missing_neighbours"]:
            extend(num+1)
            continue
        label=f"bound-{kind}-{num}"
        run=runs/label
        if not (archive/label/"summary.json").exists():
            if not (run/"summary.json").exists():
                cmd("optimize_spr",run,"--tree",seed(archive,label),"--ingroup",M,"--genes",raw)
            cmd("replay_regraft","--archive",archive,"--from-runs",runs,"--start",label)
        else:
            cmd("replay_regraft","--archive",archive,"--start",label)
        scan=read(archive/label/"summary.json")
        ensure(scan["score"]-scan["improvement"]==info["score"],"scan score is inconsistent")
        if scan["improvement"]:
            extend(num+1,"--scan",label)
            continue
        ensure(scan["sweeps"]==1,"unexpected scan after termination")
        break
    args=[] if (home/"scores.tsv").exists() else ["--finish"]
    if matrix:
        args.extend(["--matrix",matrix])
    cmd("crown_fit",kind,"--archive",archive,*args)
    print("complete",kind,home,flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("kind",choices=("half0","half1","full"))
    p.add_argument("--archive",type=Path,required=True)
    p.add_argument("--runs",type=Path,required=True)
    p.add_argument("--matrix",type=Path)
    a=p.parse_args()
    with TemporaryDirectory() as d:
        solve(a.archive,Path(d),a.runs,a.kind,a.matrix)
