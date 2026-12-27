"""Paths and orientation checks for the joint, split-conditioned estimate.

Folding away the ten source exteriors before reattaching them as one side is
intentional. Artificial resolutions within D never touch an F neighbourhood.
"""
from hashlib import sha256
from pathlib import Path
import sys

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
from replay_regraft import read,STARTS,PIVOT,GENES,check_file,ensure
from topology_search import Topology,adjacency
from root_votes import project,reduced,masks,split,COUNT,OUTSIDE
from regraft import move
from tibo.systematics import rows

CONTROLS=(*STARTS,"search","internal")


def latest(archive,kind="full",finished=True):
    ensure(kind in ("full","half0","half1"),"unknown reference set")
    parent=archive/"crown"/kind
    stages=sorted(int(p.name[4:]) for p in parent.glob("step*") if p.is_dir())
    ensure(stages and stages==list(range(1,len(stages)+1)),"nonsequential joint optimization")
    home=parent/("step"+str(len(stages)))
    meta=read(home/"summary.json")
    ensure(meta["studies"]==kind and meta["round"]==len(stages) and meta["boundary"]==COUNT,
           "wrong optimization target")
    if finished:
        ensure(not meta["missing_neighbours"] and (home/"scores.tsv").is_file(),"incomplete fit")
    return home


def variants(folder):
    n=int(read(folder/"summary.json")["ties"])
    ensure(n==1+len(list(folder.glob("alternative-*.nwk"))),"missing explicit tied solution")
    yield "solution",folder/"solution.nwk"
    for j in range(1,n):
        yield f"alternative-{j}",folder/f"alternative-{j}.nwk"


def survey(folder,tree):
    meta=read(folder/"summary.json")
    ensure(meta["input"]==check_file(tree) and meta["genes_sha256"]==check_file(GENES),"root analysis input drift")
    ref=project(tree)
    ensure(sha256(ref.encode()).hexdigest()==meta["reference_sha256"],"root edge numbering changed")
    roots=meta["root"]
    ensure(set(roots)<=set(reduced(ref)) and len(roots)>0,"invalid best root")
    return ref,roots


def attach(ref,edge,n=COUNT,q=OUTSIDE):
    """Use the exterior ladder for auditing F's internal edges only."""
    ensure(q>=1 and ref.anchor==n+1 and edge in reduced(ref),"invalid projection")
    wanted=split(ref,edge,masks(ref))
    moved=move(ref,n+1,edge)
    ensure(split(moved,1,masks(moved))==wanted,"root differs after attachment")
    tree=moved.newick()
    suffix=f",x{n+1});"
    ensure(tree.endswith(suffix),"wrong writing pivot")
    ladder=f"x{n+1}"
    for tip in range(n+2,n+q+1):
        ladder=f"({ladder},x{tip})"
    result=Topology(adjacency(tree[:-len(suffix)]+","+ladder+");"),n+1)
    ensure(result.n==n+q,"lost exterior")
    return result


def control_trees(archive):
    from replay_inference import topology
    for start in CONTROLS:
        source=archive/start/"solution.nwk"
        ref,roots=survey(archive/"rooting"/start,source)
        for j in roots:
            yield start if len(roots)==1 else f"{start}@{j}",attach(ref,j)
    for label,tree in variants(latest(archive)):
        if label!="solution":
            yield label,topology(tree)


def within(mask,side,full):
    """Does the root split break this oriented clade? A stem is harmless."""
    other=full^side
    return (side!=mask and side&mask==side) or (other!=mask and other&mask==other)


def directions(archive):
    from score_inferred import flowering
    from replay_inference import topology
    folder=latest(archive)
    full=(1<<COUNT)-1
    focal=flowering(topology(folder/"solution.nwk"),series=11)[1]
    total=0
    hits={m:[] for m in focal}
    for label,path in variants(folder):
        dest=archive/"rooting"/label
        t,roots=survey(dest,path)
        ensure(1 in roots,"the fitted root is not maximal for its induced topology")
        values=masks(t)
        possible={}
        for r in rows(dest/"positions.tsv"):
            edge=int(r["root"])
            arm=split(t,edge,values)
            ensure(arm.bit_count()==int(r["tip_count"]) and
                   sum(1<<(int(i)-1) for i in r["terminals"].split(","))==arm,"root membership differs")
            possible[edge]=arm
        ensure(set(roots)<=possible.keys() and possible.keys()<=set(reduced(t)),"invalid root list")
        total+=len(possible)
        known=set(values.values())
        for m,failed in hits.items():
            if m not in known:
                failed.append(label+"@absent")
                continue
            for j,side in possible.items():
                if within(m,side,full):
                    failed.append(f"{label}@{j}")
    for mask,(name,edge,arms) in focal.items():
        yield dict(node=name,total=total,stable=int(not hits[mask]),excluded_by=",".join(hits[mask]))
