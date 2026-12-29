"""G41. Replace just one of three original panels, using exact G40 grading."""

import argparse
import io
from collections import Counter,defaultdict
from pathlib import Path

from .benchmark import deliver
from .boundary_counts import walk
from .boundary_input import FOCUS,G39,QUESTIONS,SOURCES
from .boundary_scores import PROFILE,block_flags,checked_ledger,flags,measure,read_profiles
from .early_decisions import source
from .sensitivity_counts import COUNTS,HOME,REPLACE,VERSION,Alternate
from .systematics import dump,ensure,rows,tsv

SCORES=HOME/"scores"


def measurements(directory,d):
    expected=checked_ledger(COUNTS,HOME/"independent")
    local={(r["panel"],r["question"],r["unit"],r["subset"]):(r["record"],int(r["tip"]),int(r["n"]),r["vote"])
            for r in rows(source(G39.parent/"results","profiles.tsv.gz"))
            if r["panel"] in REPLACE and r["window"]=="own" and r["question"] in QUESTIONS}
    for panel in REPLACE:
        for row,samples,genes,raw in walk(directory,d,panel,expected):
            node,q=row["node"],row["question"]
            expected.pop((node,panel,q))
            grades=measure(q,raw,len(samples),len(genes))
            for (unit,(record,tip)),score in zip(samples.items(),grades,strict=True):
                if node==FOCUS:
                    for j,subset in enumerate(("all","even","odd")):
                        ensure(local.pop((panel,q,unit,subset))==(record,tip,*score[2*j:2*j+2]),"G39 control mismatch")
                yield node,panel,q,unit,record,tip,*score
        print(panel,"replacement graded",flush=True)
    ensure(not expected and not local,"incomplete replacement grading")


def merge(d,stream,*,base_profiles=None):
    primary={p:defaultdict(int) for p in SOURCES}
    reference=defaultdict(list)
    for r in (read_profiles() if base_profiles is None else base_profiles):
        node,panel,q,u,record,tip,n,v,n0,v0,n1,v1=r
        primary[panel][node,u]|=flags(q,v,v0,v1)
        reference[panel].append(r)
    table=io.StringIO()
    table.write("\t".join(PROFILE)+"\n")
    changes=io.StringIO()
    changes.write("panel\tnode\tquestion\tunit\tbefore_n\tafter_n\tbefore\tafter\tbefore_split\tafter_split\n")
    products={}
    summary={}
    stream=iter(stream)
    for panel,origin in REPLACE.items():
        combined=defaultdict(int)
        for p,votes in primary.items():
            if p!=origin:
                for k,bits in votes.items():
                    combined[k]|=bits
        transitions=defaultdict(Counter)
        for before in reference[origin]:
            r=next(stream)
            node,p,q,u,record,tip,n,v,n0,v0,n1,v1=r
            ensure((node,origin,q,u,record,tip)==before[:6] and p==panel,"different trial identity")
            ensure(n0+n1==n and 0<=n0<=n and
                   all((a==0)==(b=="missing") and (a==1)==(b=="single") for a,b in ((n,v),(n0,v0),(n1,v1))),
                   "bad replacement profile")
            table.write("\t".join(map(str,r))+"\n")
            old=flags(q,before[7],before[9],before[11])
            new=flags(q,v,v0,v1)
            combined[node,u]|=new
            t=transitions[q]
            t["profiles"]+=1
            t["coverage_changed"]+=int((before[6],before[8],before[10])!=(n,n0,n1))
            t["measured_both"]+=int(bool(n and before[6]))
            t["measured_before"]+=int(bool(before[6]))
            t["measured_after"]+=int(bool(n))
            t["changed_vote"]+=int(before[7]!=v)
            t["lost"]+=int(bool(old&3) and not new&3)
            t["added"]+=int(not old&3 and bool(new&3))
            t["switched"]+=int(bool(old&3 and new&3) and before[7]!=v)
            t["kept"]+=int(bool(old&3 and new&3) and before[7]==v)
            if r[6:]!=before[6:]:
                changes.write("\t".join(map(str,(panel,node,q,u,before[6],n,before[7],v,
                              before[7] if old&3 else "",v if new&3 else "")))+"\n")
        ensure(len(combined)==150352,"changed candidate coverage")
        summary[panel]={k:dict(v) for k,v in transitions.items()}
        products[panel+".blocks.tsv.gz"]=tsv(block_flags(d,combined))
    ensure(next(stream,None) is None,"additional profiles")
    products.update({"profiles.tsv.gz":table.getvalue(),"differences.tsv.gz":changes.getvalue(),
                     "summary.json":dump({"version":VERSION,"by_panel":summary})})
    return products


def run(directory=None,out=None):
    d=Alternate()
    if directory is None:
        ensure(out is None,"integer tape required to export")
        checked_ledger(COUNTS,HOME/"independent")
        stream=read_profiles(SCORES)
    else:
        stream=measurements(directory,d)
    return deliver(out or SCORES,merge(d,stream),out is None)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cells",type=Path,help="alternate integer tape")
    parser.add_argument("--out",type=Path,help="new directory, default verifies")
    a=parser.parse_args()
    print(run(a.cells,a.out))
