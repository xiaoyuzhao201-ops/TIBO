"""Reassess the two historic rosters, using the same printed terminal IDs.

Use the intersection of both historical sets of noncompeting controls.
For two collisions repeat the scan replacing only their two target tips.
This does not contribute to any tree fit or identity match.
"""
import argparse
from collections import Counter, defaultdict
from itertools import groupby
from math import comb
from pathlib import Path
from tempfile import TemporaryDirectory
import sys
import subprocess

HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE),str(HERE.parent)]
from transfer_tips import emit_inputs, counts, check_binary, METHODS, PRIMARY, path
from tibo.systematics import rows, DATA, ensure, check_file, dump, tsv
from tibo.systematics.extent import _write
from tibo.systematics.discordant import reduction
from tibo.systematics.registrations import registered_inputs, normalized, origin, DIR, match


def reassess(folder):
    base=registered_inputs()
    old,literal=base[1],base[3]
    trees,keys,*_=normalized(base,"expanded",folder)
    a,b=keys["kew4"],keys["nuclear"]
    initial=set(match(old["kew4"],old["nuclear"],True).items())
    exact=set(match(a,b,True).items())
    old_contrast=list(rows(DATA/"transfer/contrast.tsv"))
    common={(r["kew"],r["nuclear"]) for r in old_contrast if r["kind"]=="control"}
    historical={(r["kew"],r["nuclear"]) for r in old_contrast if r["kind"]=="name_only"}
    ensure(len(common)==7392 and common<=initial and not (historical&initial) and
           len(initial)==7401 and len(historical)==1716,"unexpected historic control roster")
    control=common&exact
    gained=exact-initial
    lost=initial-exact
    left,right=map(set,zip(*(control|gained)))
    old_l,old_r=map(set,zip(*(initial-common)))
    def status(pair):
        k,z=pair
        if pair in exact:
            if pair in initial:
                return "control"
            return origin("kew4","nuclear",k,z,old,literal)
        if pair in lost:
            return "lost"
        if a[k]&b[z]:
            return "shared_subset"
        if k in left or z in right:
            return "new_competition"
        if k in old_l or z in old_r:
            return "legacy_competition"
        return "no_common_key"
    def describe(pair):
        k,z=pair
        return dict(kew=k,nuclear=z,k=trees["kew4"].position[k]+1,z=trees["nuclear"].position[z]+1,
                    historical=int(pair in historical),kind=status(pair),shared=",".join(sorted(a[k]&b[z])))
    before=[]
    for r in old_contrast:
        row=describe((r["kew"],r["nuclear"]))
        ensure(row["k"]==int(r["k"]) and row["z"]==int(r["z"]),"numeric crosswalk changed")
        before.append(dict(pair=int(r["pair"]),**row))
    others={q for q in historical-exact if q[0] not in left and q[1] not in right}
    people=[dict(pair=i,**describe(q)) for i,q in enumerate(
            sorted(control)+sorted(gained)+sorted(lost)+sorted(others),1)]
    ensure(len(control)==7391 and len(gained)==723 and len(lost)==1 and len(others)==1056,
           "mismatched control populations")
    substitutions={}
    for k,z in lost:
        u,=[s for s,v in a.items() if s!=k and v&b[z]]
        substitutions[(k,z)]=(u,z)
    for k,z in historical-exact-others:
        (u,v),=[q for q in gained if q[1]==z or q[0]==k]
        ensure(v==z and u!=k and not (a[k]&b[z]),"not a common right endpoint")
        substitutions[(u,v)]=(k,z)
    ensure(len(substitutions)==2,"need two nominated substitutions")
    second=list(people[:len(control)])
    cases=[]
    for r in people:
        new=substitutions.get((r["kew"],r["nuclear"]))
        if new is None:
            continue
        other=dict(pair=len(second)+1,**describe(new))
        other["kind"]="alternate"
        second.append(other)
        cases.append(dict(id=r["nuclear"],kew=r["kew"],alternate=new[0],first=r["pair"],second=other["pair"]))
    for members in (people,second):
        for field in ("kew","nuclear"):
            ensure(len({r[field] for r in members})==len(members),"pair assigned twice")
        ensure(all((r["pair"]<=len(control))==(r["kind"]=="control") for r in members),"control ordering")
    return before,people,second,cases


def aggregate(people,observations):
    """Reconstruct old rounded locus means within half a final decimal place."""
    from fractions import Fraction
    counts=defaultdict(Counter)
    for p,r in zip(people,observations,strict=True):
        ensure(p["pair"]==int(r["pair"]),"misaligned paired summary")
        for category in (p["kind"],"ALL_NAMES" if p["historical"] else "ALL_OTHER"):
            d=counts[category]
            d["pairs"]+=1
            for field in ("loci","informative","opportunities","same","conflict","unresolved"):
                d[field]+=int(r[field])
            if r["mean"]:
                d["covered"]+=1
                d["numerator"]+=int(r["loci"])*Fraction(r["mean"])
                d["sum"]+=Fraction(r["mean"])
    for label,d in sorted(counts.items()):
        def ratio(a,b):
            return f"{a/b:.9f}" if b else ""
        n=d["opportunities"]
        ensure(n==d["same"]+d["conflict"]+d["unresolved"],"quartet marginal mismatch")
        yield dict(kind=label,pairs=d["pairs"],covered=d["covered"],loci=d["loci"],opportunities=n,
                   same=d["same"],different=d["conflict"],unresolved=d["unresolved"],
                   pooled=ratio(d["same"],n),resolved=ratio(d["same"],d["same"]+d["conflict"]),
                   occurrence_mean=ratio(d["numerator"],d["loci"]),target_mean=ratio(d["sum"],d["covered"]))


def scan(exe,tmp,panel,people,targets):
    source=tmp/"source"
    raw=tmp/"counts"
    emit_inputs(panel,people,source)
    with source.open("rb") as f, raw.open("wb") as out:
        subprocess.run([exe],stdin=f,stdout=out,check=True)
    stats,checks,_,report=counts(raw,panel,people,False)
    selected={}
    ids={str(r) for r in targets}
    with raw.open(encoding="ascii") as stream:
        for line in stream:
            gene,i,*v=line.rstrip().split("\t")
            if i in ids:
                selected[gene,int(i)]=list(map(int,v))
    return stats,checks,report,selected,check_file(source)


def run(panel,rows1,rows2,cases,tmp,exe,out):
    print(panel,"first",flush=True)
    stats,x,report,a,first=scan(exe,tmp,panel,rows1,[r["first"] for r in cases])
    print(panel,"second",flush=True)
    _,y,_,b,second=scan(exe,tmp,panel,rows2,[r["second"] for r in cases])
    fields=("locus","controls","agreement","conflict","unresolved")
    ensure(all(all(l[k]==r[k] for k in fields) for l,r in zip(x,y,strict=True)),"changed background")
    _write(out/(panel+"-totals.tsv.gz"),tsv(stats))
    _write(out/(panel+"-markers.tsv.gz"),tsv(x))
    checks=[]
    details=[]
    for case in cases:
        lines=[]
        for row in x:
            gene,m=row["locus"],row["controls"]
            scores=a.get((gene,case["first"])),b.get((gene,case["second"]))
            observed=all(scores)
            entry=dict(id=case["id"],locus=gene,references=m,
                       status=("missing" if not observed else "insufficient" if m<3 else "observed"))
            for label,values in zip(("linked","named"),scores):
                ensure(not values or (values[0]==m and sum(values[1:])==comb(m,3)),"invalid common triples")
                entry[label+"_seen"]=int(bool(values))
                for k,n in zip(("same","conflict","unresolved"),values[1:] if values else ("","","")):
                    entry[label+"_"+k]=n
            lines.append(entry)
        checks.append(dict(id=case["id"],panel=panel,**reduction(lines)))
        details.extend(lines)
    _write(out/(panel+"-cases.tsv.gz"),tsv(details))
    info=dict(panel=panel,first=first,second=second,left=check_file(PRIMARY/"topologies.tsv.gz"),
              right=check_file(path(panel)/"topologies.tsv.gz"),results=report)
    (out/(panel+".json")).write_text(dump(info))
    return checks,stats


def produce(folder,out):
    out.mkdir(parents=True)
    old,first,second,cases=reassess(folder)
    for name,records in (("original",old),("registry",first),("alternate",second),("substitutions",cases)):
        _write(out/(name+".tsv.gz"),tsv(records))
    summary=[]
    checks=[]
    with TemporaryDirectory() as d:
        tmp=Path(d)
        exe=tmp/"agreement"
        check_binary(exe)
        for panel in METHODS:
            metrics,table=run(panel,first,second,cases,tmp,exe,out)
            checks.extend(metrics)
            original=rows(DATA/"transfer/contrast"/panel/"observations.tsv")
            for version,roster,statistics in [("original",old,original),("intersection",first,table)]:
                summary.extend(dict(roster=version,panel=panel,**r) for r in aggregate(roster,statistics))
            print(metrics,flush=True)
    (out/"summary.tsv").write_text(tsv(summary))
    (out/"cases.tsv").write_text(tsv(checks))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--catalogue",type=Path,default=DIR)
    p.add_argument("--output",type=Path)
    p.add_argument("--verify",type=Path,default=DIR/"comparison")
    a=p.parse_args()
    with TemporaryDirectory() as d:
        dest=a.output or Path(d)/"check"
        produce(a.catalogue,dest)
        if not a.output:
            digest=lambda path:{x.name:check_file(x) for x in path.iterdir()}
            ensure(digest(dest)==digest(a.verify),"registration contrast changed")
            print("verified")
