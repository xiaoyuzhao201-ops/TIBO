"""G49. Cross the processing alternatives with synchronized single-marker deletions."""

import argparse
import gzip
from collections import defaultdict,Counter
from hashlib import sha256
from pathlib import Path

from .benchmark import deliver
from .boundary_input import Design, LAYERS
from .boundary_logic import Framework,requirements
from .crossed_counts import HOME,VERSION
from .crossed_scores import SCORES,TREATMENTS
from .early_decisions import source
from .marker_logic import check_arithmetic,scenarios
from .marker_results import RESULTS as G47,TARGETS,describe
from .placement_dp import bits
from .sensitivity_counts import REPLACE
from .sensitivity_read import reconstruct
from .sensitivity_results import block_source,lines
from .systematics import dump,ensure,rows,tsv

RESULTS=HOME/"results"
REFERENCE=HOME/"independent"


def changed(markers):
    indices={m:i for i,m in enumerate(markers)}
    cells=defaultdict(list)
    seen=set()
    for r in rows(source(SCORES,"blocks.tsv.gz")):
        t,l=r["treatment"],r["layer"]
        i=indices[r["panel"],int(r["position"]),r["locus"]]
        k=r["node"],r["block"]
        x,y=int(r["before"]),int(r["after"])
        ensure(i and t in TREATMENTS and l in LAYERS and (t,l,i,k) not in seen,"ambiguous intervention")
        ensure(x!=y and all(0<=z<16 and z&3==(z&3)&(z>>2) for z in (x,y)),"invalid direction mask")
        seen.add((t,l,i,k))
        cells[t,l].append((i,*k,x,y))
    return cells


def edits(base,items):
    for i,n,b,x,y in items:
        ensure(x==sum(v<<k for k,v in enumerate(base[n,b])),"different zero-removal mask")
        if (x^y)&3:
            yield i,n,b,x&3,y&3


def verify_base(out):
    for k,v in out.items():
        file=k if k.endswith(".tsv") else k+".tsv.gz"
        old=source(G47,file)
        if k=="solutions":
            legacy=list(rows(old))
            compare=lambda r:tuple(str(v) for key,v in r.items() if key!="variables_sha256")
            ensure(list(map(compare,v))==list(map(compare,legacy)),"different G47 totals or membership")
        else:
            raw=gzip.decompress(old.read_bytes()) if old.suffix==".gz" else old.read_bytes()
            ensure(raw==tsv(v).encode(),"different G47 evidence "+k)


def intersect(out,markers):
    """Count conditional identities separately from feasibility of an entire hard layer."""
    universe=(1<<len(markers))-1
    hard=defaultdict(int)
    groups=defaultdict(list)
    for r in out["runs"]:
        t,l=r["treatment"],r["layer"]
        if r["hard_feasible"]:
            hard[t,l]|=1<<r["case"]
    for r in out["endpoints"]:
        groups[r["treatment"],r["layer"],r["node"]].append(r)
    starts={(r["layer"],r["node"]):r for r in out["persistence"]
          if r["treatment"]=="g40" and r["panel"]=="any" and r["original"]}
    for layer in LAYERS:
        diagnostic_all=all(hard[t,layer]==universe for t in TREATMENTS)
        totals=Counter()
        for (l,n),v in starts.items():
            if l!=layer: continue
            both=v["invariant"] and v["g41_stable"]
            summary=Counter()
            for t in TREATMENTS:
                valid=hard[t,l] if l=="strict" else universe
                seen=0
                for p in groups[t,l,n]:
                    mask=int(p["mask"],16)
                    ensure(not mask&seen,"overlapping cohorts")
                    seen|=mask
                    unchanged=p["unique"] and p["low"]==v["original"]
                    if unchanged: continue
                    kind="changed" if p["unique"] else "lost"
                    summary[kind]+=mask.bit_count()
                    summary["admissible_"+kind]+=(valid&mask).bit_count()
                    if both:
                        ensure(t!="g40" and not mask&1,"failed a separate intervention")
                        for i in bits(mask):
                            panel,position,locus=markers[i]
                            out["interaction"].append(dict(layer=l,node=n,original=v["original"],
                                  treatment=t,case=i,panel=panel,position=position,locus=locus,
                                  hard_feasible=int(bool(mask&hard[t,l]&(1<<i))),result=kind,
                                  low=p["low"],high=p["high"],ways=p["ways"]))
                ensure(seen==universe,"missing endpoint cohort")
            invariant=int(not (summary["lost"] or summary["changed"]))
            within=int(not (summary["admissible_lost"] or summary["admissible_changed"]))
            ensure(not invariant or both,"failed positive control")
            totals.update(dict(base=1,separate=both,diagnostic=invariant,conditional=within,
                               interaction=int(both and not within)))
            out["identity"].append(dict(layer=l,node=n,original=v["original"],separate=both,
                 diagnostic_invariant=invariant,conditional_invariant=within,
                 all_hard_feasible=int(diagnostic_all),lost=summary["lost"],changed=summary["changed"],
                 admissible_lost=summary["admissible_lost"],admissible_changed=summary["admissible_changed"]))
        out["joint.tsv"].append(dict(layer=layer,conditions=len(TREATMENTS)*len(markers),
              feasible=sum(hard[t,layer].bit_count() for t in TREATMENTS),**totals))


def assemble():
    alt=check_arithmetic(SCORES,REFERENCE,REPLACE)
    original=check_arithmetic()
    markers=scenarios()
    data=changed(markers)
    d=Design()
    models={l:Framework(d,l) for l in LAYERS}
    out=defaultdict(list)
    targets={l:TARGETS.copy() for l in LAYERS}
    for t in TREATMENTS:
        matrix=requirements(block_source(t))
        baseline=reconstruct(t,"members")
        part=defaultdict(list)
        for l in LAYERS:
            describe(models[l],matrix[l],edits(matrix[l],data.pop((t,l))),markers,part,
                     baseline=lines(baseline),canonical=True,targets=targets[l])
        if t=="g40":
            verify_base(part)
            for item in part["persistence"]:
                if item["original"]:
                    targets[item["layer"]].add(item["node"])
        for k,items in part.items():
            for r in items:
                out[k].append({"treatment":t,**r})
    ensure(not data,"unused changes")
    payload=tsv(out["solutions"]).encode()
    expected=gzip.decompress((REFERENCE/"solutions.tsv.gz").read_bytes())
    if payload!=expected:
        for idx,(a,b) in enumerate(zip(payload.splitlines(),expected.splitlines(),strict=True)):
            ensure(a==b,f"different independent solution {idx}: {a!r} vs {b!r}")
        raise ValueError("different solution encoding")
    intersect(out,markers)
    stats={"version":VERSION,"original_profiles":original,"alternate_profiles":alt,
          "independent_solutions":sha256(payload).hexdigest(),"rows":{k:len(v) for k,v in out.items()}}
    return {(k if k.endswith(".tsv") else k+".tsv.gz"):tsv(v) for k,v in out.items()}|{"summary.json":dump(stats)}


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out",type=Path)
    out=parser.parse_args().out
    print(deliver(out or RESULTS,assemble(),out is None))
