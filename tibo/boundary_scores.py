"""G40. Exact full-locus and split-half decisions, without combining directions or studies."""

import argparse
import gzip
import io
import json
from collections import Counter,defaultdict
from math import lcm
from pathlib import Path
from hashlib import sha256

from .benchmark import deliver
from .boundary_counts import CELL,COUNTS,walk
from .boundary_input import FOCUS,G39,HOME,LAYERS,SOURCES,VERSION,Design
from .early_decisions import source
from .systematics import dump,ensure,rows,tsv

SCORES=HOME/"scores"
PROFILE="node panel question unit record tip n vote n0 half0 n1 half1".split()
FLAGS=("split_in","split_out","all_in","all_out")
VALID=("missing","single","mixed","A","B","C")


def classify(entries):
    """Use a single common denominator and three integer sums for each half.

    Rows are (original index, denominator, A, B, C). The unresolved remainder
    is included in the denominator. Removing the largest contribution is the
    exact worst one-locus withdrawal for each fixed direction.
    """
    scale=lcm(*(x[1] for x in entries))
    sums=[[0]*3,[0]*3]
    maxima=[[0]*3,[0]*3]
    count=[0,0]
    for i,n,a,b,c in entries:
        weight=scale//n
        j=i%2
        count[j]+=1
        total=sums[j]
        best=maxima[j]
        for k,v in enumerate((a,b,c)):
            if v:
                amount=v*weight
                total[k]+=amount
                if amount>best[k]:
                    best[k]=amount
    def decide(n,total,best):
        if n<2:
            return "single" if n else "missing"
        for k,letter in enumerate("ABC"):
            if 2*(total[k]-best[k])>scale*(n-1):
                return letter
        return "mixed"
    both=[x+y for x,y in zip(*sums,strict=True)]
    top=[max(x,y) for x,y in zip(*maxima,strict=True)]
    return (len(entries),decide(len(entries),both,top),
            count[0],decide(count[0],sums[0],maxima[0]),count[1],decide(count[1],sums[1],maxima[1]))


def measure(q,raw,size,n_loci):
    """Validate every denominator and retain the original marker ordinal even on sparse rows."""
    ensure(len(raw)==size*n_loci*CELL.size and q in ("O","I"),"cell extent")
    series=[[] for _ in range(size)]
    inside=q=="I"
    for j,(x,z,y,d,a,b,c,u) in enumerate(CELL.iter_unpack(raw)):
        n=x*z*y*d
        if (y if inside else x)>1 or n!=a+b+c+u:
            raise ValueError("wrong e multiplicity or denominator")
        if n:
            i,k=divmod(j,size)
            series[k].append((i,n,a,b,c))
    return [classify(s) for s in series]


def flags(q,vote,even,odd):
    ensure(q in ("O","I") and all(v in VALID for v in (vote,even,odd)),"unknown question or vote")
    if vote not in ("B","C"):
        return 0
    bit=1 if q=="I" else 2
    return 4*bit + (bit if vote==even==odd else 0)


def grade_key(r):
    return r["node"],r["panel"],r["question"]


def checked_ledger(local=COUNTS,independent=HOME/"independent"):
    f=source(local,"ledger.tsv.gz")
    ensure(gzip.decompress(f.read_bytes())==gzip.decompress((independent/"ledger.tsv.gz").read_bytes()),
           "independent integer ledger differs")
    data=list(rows(f))
    ledger={grade_key(r):r for r in data}
    ensure(len(data)==len(ledger),"duplicate ledger key")
    return ledger


def primary_checks():
    return {(r["panel"],r["question"],r["unit"],r["subset"]):(r["record"],int(r["tip"]),int(r["n"]),r["vote"])
            for r in rows(source(G39.parent/"results","profiles.tsv.gz"))
            if r["panel"] in SOURCES and r["window"]=="own" and r["question"] in ("O","I")}


def score_rows(directory,d):
    expected=checked_ledger()
    local=primary_checks()
    for panel in SOURCES:
        for row,samples,genes,raw in walk(directory,d,panel,expected):
            node,q=row["node"],row["question"]
            expected.pop((node,panel,q))
            grades=measure(q,raw,len(samples),len(genes))
            for (unit,(record,tip)),score in zip(samples.items(),grades,strict=True):
                if node==FOCUS:
                    for j,subset in enumerate(("all","even","odd")):
                        ensure(local.pop((panel,q,unit,subset))==(record,tip,*score[2*j:2*j+2]),"G39 direction mismatch")
                yield node,panel,q,unit,record,tip,*score
        print(panel,"all direction and coverage totals checked",flush=True)
    ensure(not expected and not local,"missing G40 ledger row or G39 profile")


def block_flags(d,votes):
    """Disjunction at block level only after testing each unit in a single panel and direction."""
    for layer in LAYERS:
        for node,c in sorted(d.claims[layer].items()):
            if not c.kept or c.status!="many":
                continue
            blocks=defaultdict(int)
            for u in c.optional:
                blocks[d.block[u]]|=votes[node,u]
            ensure(sum(map(len,c.bands))==len(blocks),"block loss")
            for b,v in sorted(blocks.items()):
                yield {"layer":layer,"node":node,"block":b,**{k:(v>>j)&1 for j,k in enumerate(FLAGS)}}


def collect(d,stream):
    """Build a compact unit-level and a block-level table, checking every key."""
    out=io.StringIO()
    out.write("\t".join(PROFILE)+"\n")
    combined=defaultdict(int)
    tally=defaultdict(Counter)
    expected=iter((node,panel,q,u,record,tip) for panel in SOURCES for node in d.candidates
                  for q in ("O","I") for u,(record,tip) in d.available(node,panel).items())
    seen=0
    for r in stream:
        ensure(r[:6]==next(expected,None),"unexpected profile identity")
        node,panel,q,u,record,tip,n,vote,n0,even,n1,odd=r
        ensure(n==n0+n1 and 0<=n<=1005 and 0<=n0<=n and
               all((a==0)==(v=="missing") and (a==1)==(v=="single") for a,v in ((n,vote),(n0,even),(n1,odd))),
               "profile missingness")
        state=flags(q,vote,even,odd)
        combined[node,u]|=state
        t=tally[panel+"/"+q]
        t[vote]+=1
        t["split"]+=int(bool(state&3))
        t["observations"]+=n
        out.write("\t".join(map(str,r))+"\n")
        seen+=1
    ensure(next(expected,None) is None and seen==319462 and len(combined)==150352,"incomplete primary grade")
    blocks=list(block_flags(d,combined))
    ensure(len(blocks)==152733,"G28 block count")
    histogram=defaultdict(Counter)
    for r in blocks:
        for strategy in ("split","all"):
            status=("free","in","out","conflict")[r[strategy+"_in"]+2*r[strategy+"_out"]]
            histogram[r["layer"]+"/"+strategy][status]+=1
    summary={"version":VERSION,"profile_rows":seen,"blocks":len(blocks),"focus_grades":972,
             "decisions":{k:dict(v) for k,v in tally.items()},
             "requirements":{k:dict(v) for k,v in histogram.items()}}
    return {"profiles.tsv.gz":out.getvalue(),"blocks":blocks,"summary.json":dump(summary)}


def read_profiles(folder=SCORES):
    for r in rows(source(folder,"profiles.tsv.gz")):
        yield tuple(int(r[k]) if k in ("tip","n","n0","n1") else r[k] for k in PROFILE)


def run(directory=None,out=None):
    d=Design()
    if directory is None:
        ensure(out is None,"integer tape required for export")
        checked_ledger()
        stream=read_profiles()
    else:
        stream=score_rows(directory,d)
    return deliver(out or SCORES,collect(d,stream),out is None)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cells",type=Path,help="grade all integer records, otherwise verify grouping from profiles")
    p.add_argument("--out",type=Path,help="write results into a new directory")
    a=p.parse_args()
    print(run(a.cells,a.out))
