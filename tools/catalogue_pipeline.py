"""Repeat all placement views for a dated, explicitly selected sample register.

Run one step per invocation. Keep the old inputs and results byte-for-byte.
Placement, ports, mobile and joint fit programs can also be run separately.
"""
import argparse
from pathlib import Path
from tempfile import TemporaryDirectory
import sys
import subprocess

HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE.parent),str(HERE)]
from tibo.systematics import rows, check_file, ensure, DATA, tsv
from tibo.systematics.integrated import BUNDLES,VIEWS
from tibo.systematics.inferred import Inferred,numeric
from tibo.systematics.registrations import DIR, VERSION, registered_inputs, normalized, extent_product
from tibo.systematics.extent import _write
from tibo.systematics.tree import Index
from tibo.validate import read
from extend_roster import study
from conditional_groups import publish
from mobile_groups import select
import compatible_groups, bundled_groups, compromise_groups, compromise_scores
import joint_groups
from combined_tree import Combined
from position_panel import SOURCE


STEPS=("extent","anchor","positions","ports","mobile","extensions","conditional","screened",
       "compatible","bundled","scores","compromise","fits","kernels","joint")


def run(script,*args):
    subprocess.run([sys.executable,"-IBu",HERE/(script+".py"),*args],check=True)


def views(root):
    for view,name in VIEWS.items():
        yield view, Index(rows(root/name/BUNDLES.get(view,"")/"hierarchy.tsv.gz"))


def produce(step,mode,root,cat,extent=None):
    base=DATA/"inference"
    extent=extent or root/"extent"
    positions=root/"positions"
    anchor=root/"base"
    ext=root/"extensions"
    ports=root/"ports"
    mobile=root/"mobile"
    local=root/"conditional"
    screened=root/"screened"
    compatible=root/"compatible"
    d=root/step
    if step=="extent":
        extent.mkdir(parents=True)
        extent_product(mode,extent,cat,progress=print)
        return
    ensure(read(extent/"summary.json")["release"]==VERSION+"."+mode,"wrong sample register")
    if step=="anchor":
        anchor.mkdir(parents=True)
        (anchor/"scores").mkdir()
        registry=normalized(registered_inputs(numeric()),mode,cat)
        result=Inferred(*registry)
        _write(anchor/"hierarchy.tsv.gz",tsv(result.table()))
        # The same primary tree is projected, without replacing its raw support.
        (anchor/"scores/candidate.tsv.gz").write_bytes((base/"scores/candidate.tsv.gz").read_bytes())
        print(result.summary["retained_nonroot"])
        return
    tree=anchor/"scores/candidate.tsv.gz"
    ensure(check_file(tree)==check_file(base/"scores/candidate.tsv.gz"),"candidate changed")
    if step=="positions":
        run("position_panel","--roster",extent/"roster.tsv.gz","--base",tree,"--output",positions)
    if step=="ports":
        run("fit_ports","--positions",positions,"--output",ports)
    if step=="mobile":
        run("free_ports","--positions",positions,"--ports",ports,"--output",mobile)
    if step in ("extensions","conditional","screened","compatible","bundled","compromise"):
        d.mkdir()
    if step=="extensions":
        study(ext,anchor,positions,10,extent)
    if step=="conditional":
        publish(ext,ports,local,extent)
    if step=="screened":
        select(ext,local,ports,positions,mobile,screened)
    if step=="compatible":
        compatible_groups.pilot(10,anchor,positions,ext,d,extent)
    if step=="bundled":
        bundled_groups.pilot(10,anchor,positions,ext,compatible,screened,d,extent)
    if step=="scores":
        with TemporaryDirectory() as tmp:
            compromise_scores.generate(10,anchor,positions,ext,d,Path(tmp),list(SOURCE),extent)
    if step=="compromise":
        compromise_groups.analyze(10,anchor,positions,ext,compatible,root/"scores",d,extent)
    args=["--extent",extent,"--base",tree,"--positions",positions,"--mobile",mobile]
    if step=="fits":
        run("combined_fit",*args,"--output",d)
    if step=="kernels":
        run("joint_kernel",*args,"--fits",root/"fits","--output",d)
    if step=="joint":
        c=Combined(tree,positions,mobile,with_loci=False,extent=extent)
        joint_groups.select(c,VERSION+"."+mode,anchor/"hierarchy.tsv.gz",root,d,views(root))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--catalogue",type=Path,default=DIR)
    p.add_argument("--extent",type=Path)
    p.add_argument("--mode",choices=("expanded","paftol"),default="expanded")
    p.add_argument("--root",type=Path,required=True)
    p.add_argument("--step",choices=STEPS,action="append")
    a=p.parse_args()
    for step in a.step or STEPS:
        print("running",step,flush=True)
        produce(step,a.mode,a.root,a.catalogue,a.extent)
