"""A complete-run-collection control within the expanded G20 strict correspondence."""
from pathlib import Path
from tempfile import TemporaryDirectory
import argparse
import subprocess
import sys

HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE.parent),str(HERE)]
from matched_arms import run
from tibo.systematics import DATA,ensure,rows,tsv,dump,check_file
from tibo.systematics.registrations import DIR,registered_inputs,match
from tibo.systematics.insertion import register
from tibo.systematics.extent import _write


def literal(extent):
    units,recs=register(extent)
    raw=registered_inputs()[3]
    direct=match(raw["kew4"],raw["nuclear"],complete=True)
    kept=set()
    for k,r in units.items():
        s,t=r["kew4"],r["nuclear"]
        if not s or not t or direct.get(s)!=t:
            continue
        if raw["kew4"][s] and all(v.startswith("run:") for v in raw["kew4"][s]):
            ensure(raw["kew4"][s]==raw["nuclear"][t],"not a full run collection")
            kept.add(k)
    return kept,recs,units,raw


def subset(out,extent,base):
    kept,recs,units,raw=literal(extent)
    out.mkdir(parents=True)
    print("kept",len(kept),flush=True)
    def roster():
        for k,r in recs.items():
            pair=r["unit"] in kept and r["genealogy"] in ("gen.kew4","gen.nuclear")
            yield dict(r,unit=r["unit"] if pair else k)
    # Private singletons here prevent any additional cross-study match.
    # This is a projection index, not a replacement register of units.
    _write(out/"projection.tsv.gz",tsv(roster()))
    _write(out/"pairs.tsv.gz",tsv(dict(source_unit=k,kew4=units[k]["kew4"],nuclear=units[k]["nuclear"],
          runs=",".join(sorted(raw["kew4"][units[k]["kew4"]]))) for k in sorted(kept)))
    with TemporaryDirectory() as d:
        tmp=Path(d)
        exe=tmp/"binary"
        subprocess.run(["c++","-std=c++17","-O3","-Wall","-Wextra",HERE/"polytomy.cpp","-o",exe],check=True)
        run(base,out/"projection.tsv.gz",out/"matched",tmp,exe)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--extent",type=Path,default=DIR/"expanded/extent")
    p.add_argument("--base",type=Path,default=DATA/"inference/scores/candidate.tsv.gz")
    p.add_argument("--output",type=Path)
    p.add_argument("--verify",type=Path,default=DATA/"agreements/g10/runs")
    a=p.parse_args()
    with TemporaryDirectory() as d:
        dest=a.output or Path(d)/"recount"
        subset(dest,a.extent,a.base)
        if not a.output:
            checks=lambda folder:{p.relative_to(folder):check_file(p) for p in folder.rglob("*") if p.is_file()}
            ensure(checks(dest)==checks(a.verify),"literal pair counts changed")
            print("verified")
