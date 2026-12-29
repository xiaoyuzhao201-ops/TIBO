"""Check the post hoc OneKP BYQM code link in G58. No run equivalence is implied."""
import argparse
import gzip
import sys
from collections import Counter
from functools import lru_cache
from hashlib import sha256
from itertools import product
from pathlib import Path

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[2]))
from study.g43.independent.check import index
from study.g58.independent.check import bridge,original,rows,release_rows,source,ensure,STUDY,K3

LABELS="ABCU"


def identity():
    people,table=original()
    ref,e=bridge()
    arms,q,t,a,by_study=people["i10-n00092"]
    ensure(by_study["onekp"]==[("tbuc985947af1fd7e8e7b8a",581)],"wrong OneKP unit")
    (sample,)=[r for r in rows(STUDY/"voucher2/incidence.tsv.gz") if r["sample"]=="1kp-BYQM"]
    ensure(sample["record"]=="tbm014287" and sample["study"]=="onekp" and sample["tip"]=="581","ambiguous code")
    (reg,)=[r for r in rows(source(STUDY/"registry/inputs","records.tsv.gz")) if r["sample"]==sample["sample"]]
    ensure(reg["record"]==sample["record"] and reg["study"]==sample["study"],"different registration")
    audit=list(rows(K3/"audit.tsv.gz"))
    (row,)=[r for r in audit if r["release"]=="3" and r["identifier"]==sample["sample"][4:]]
    ensure((row["row"],row["repository"],row["type"],row["terminal"],row["status"],row["id_multiple"])==
      ("8086","oneKP","Transcript","unique","nonrun_other","0"),"ambiguous transcript code")
    (second,)=[r for r in audit if r["release"]=="3" and r["identifier"]=="ERR4180185"]
    ensure(second["terminal"]=="unique" and second["row"]=="6175" and second["status"]=="absent","other source")
    groups={letter:{ref[j] for j,f in arms.items() if f==letter and j in ref} for letter in "LRC"}
    ensure(groups["L"]=={6174} and all(44<=j<=67 if v=="R" else 37<=j<=42 for j,v in arms.items() if j in ref and v!="L"),"arms")
    return (int(row["row"]),groups["R"],groups["C"],ref[t],int(second["row"]))


def classify(a,b,c,d,distance):
    sums=(distance(a,b)+distance(c,d),distance(a,c)+distance(b,d),distance(a,d)+distance(b,c))
    ensure(sums.count(max(sums))>=2,"not a tree metric")
    return "U" if min(sums)==max(sums) else LABELS[sums.index(min(sums))]


def trial(raw,question):
    parents,_,tips=index(raw,())
    @lru_cache(None)
    def ancestors(leaf):
        result={}
        k=tips[leaf]
        while k>=0:
            result[k]=len(result)
            k=parents[k]
        return result
    @lru_cache(None)
    def distance(a,b):
        common=ancestors(a)
        return next(i+common[k] for k,i in ancestors(b).items() if k in common)
    source,right,side,ref,other=question
    r=right&tips.keys()
    c=side&tips.keys()
    values=[Counter(),Counter()]
    transfer=Counter()
    if source in tips:
        for x,y in product(r,c):
            calls=[]
            for counts,t in zip(values,(ref,other),strict=True):
                if t in tips:
                    call=classify(t,x,source,y,distance)
                    counts[call]+=1
                    calls.append(call)
            if len(calls)==2:transfer["".join(calls)]+=1
    return [int(source in tips),len(r),len(c),int(ref in tips),int(other in tips),
      *(v[k] for v in values for k in LABELS),*(transfer[a+b] for a,b in product(LABELS,repeat=2))]


def run(trees):
    question=identity()
    head="position locus ne nr nc ns nx A B C U a b c u".split()+[a+b for a,b in product(LABELS,repeat=2)]
    lines=["\t".join(head)]
    for ordinal,gene,raw in release_rows(trees):
        values=trial(raw,question)
        lines.append("\t".join(map(str,(ordinal-1,gene,*values))))
    data=("\n".join(lines)+"\n").encode()
    ensure(data==gzip.decompress((HERE.parent/"byqm/ledger.tsv.gz").read_bytes()),"BYQM mismatch")
    print(len(lines)-1,sha256(data).hexdigest())


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--kew3-numeric",type=Path,default=STUDY/"kew3/numeric")
    run(p.parse_args().kew3_numeric)
