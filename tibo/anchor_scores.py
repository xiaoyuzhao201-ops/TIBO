"""G50. Compare withheld anchors on original and common measurable marker sets."""
import argparse
import gzip
import io
import json
import re
from collections import Counter
from hashlib import sha256
from pathlib import Path

from .anchor_trials import AnchorDesign,HOME,COUNTS,VERSION
from .benchmark import deliver
from .boundary_counts import CELL,walk
from .boundary_input import SOURCES,G27
from .boundary_scores import classify
from .early_decisions import source
from .systematics import ROOT,dump,ensure,rows

SCORES=HOME/"scores"
VIEWS=("o","i","co","ci")
FIELDS=("n","vote","n0","half0","n1","half1")
HEAD="node panel unit record tip anchor arm source loci present o_unresolved i_unresolved".split()+[
    view+"_"+v for view in VIEWS for v in FIELDS]


def sources(design):
    """Only characterize agreed source fields. Never infer distinct specimens from them."""
    catalog=json.loads(gzip.decompress((ROOT/"site/data/catalog.json.gz").read_bytes()))["rows"]
    values={r[0]:frozenset(s.strip() for s in r[10].split(",") if s.strip()) for r in catalog}
    reference={(int(r["left"]),int(r["right"])) for r in rows(source(G27,"matching.tsv.gz"))
               if r["peer"]=="nuclear" and r["policy"]=="literal_runs"}
    result={}
    for u,k in design.anchor.items():
        for study,(m,t) in design.samples[u].items():
            if study=="kew4":
                continue
            a,b=values[k],values[m]
            if not a or not b:
                status="absent"
            elif a==b:
                status="runs" if all(re.fullmatch("[DES]RR[0-9]+",x) for x in a) else "other_same"
            else:
                status="overlap" if a&b else "different"
            if study=="nuclear":
                ensure(((design.samples[u]["kew4"][1],t) in reference)==(status=="runs"),"G27 repeated source mismatch")
            result[m]=status
    return result


def subset(outer,inner,size):
    """Populate measured series only. Pair by original marker number, with no parity reindexing."""
    ensure(size>0 and len(outer)==len(inner) and not len(outer)%(CELL.size*size),"wrong paired extent")
    both=[([],[],[]) for _ in range(size)]
    unavailable=[[0,0,0] for _ in range(size)]
    for step,(o,i) in enumerate(zip(CELL.iter_unpack(outer),CELL.iter_unpack(inner),strict=True)):
        j,k=divmod(step,size)
        e,a,c,d,x,y,z,u=o
        l,r,p,s,A,B,C,U=i
        n=e*a*c*d
        m=l*r*p*s
        if not (e==p<=1 and a==l+r and c==s and x+y+z+u==n and A+B+C+U==m):
            raise ValueError("inconsistent anchor cell")
        if e:
            stats=unavailable[k]
            stats[0]+=1
            oset,iset,common=both[k]
            if n:
                oset.append((j,n,x,y,z))
                stats[1]+=int(u==n)
            if m:
                iset.append((j,m,A,B,C))
                stats[2]+=int(U==m)
            if n and m:
                common.append(j)
    for (o,i,shared),extra in zip(both,unavailable,strict=True):
        old,new=classify(o),classify(i)
        picks=set(shared)
        def restricted(series,full):
            return full if len(series)==len(picks) else classify([x for x in series if x[0] in picks])
        a,b=restricted(o,old),restricted(i,new)
        ensure(a[::2]==b[::2],"different paired sample counts")
        yield extra,(old,new,a,b)


def score(directory,d,counts=COUNTS):
    match=sources(d)
    ref={(r["node"],r["panel"],r["question"]):r for r in rows(source(counts,"ledger.tsv.gz"))}
    for panel in SOURCES:
        n=0
        for row,samples,genes,body in walk(directory,d,panel,ref):
            node,q=row["node"],row["question"]
            ref.pop((node,panel,q))
            if not samples:
                continue
            if q=="O":
                first=body
                continue
            for (unit,(record,tip)),(detail,grades) in zip(samples.items(),subset(first,body,len(samples)),strict=True):
                yield (node,panel,unit,record,tip,d.anchor[unit],d.roles[node,panel][unit],match[record],len(genes),*detail),grades
            del first
            n+=1
            if n%800==0:
                print(panel,n,node,flush=True)
        print(panel,"processed",n,flush=True)
    ensure(not ref,"missing anchor trial block")


def encode(directory,out=None,*,design=None,ledger=COUNTS,reference=SCORES):
    d=design or AnchorDesign()
    handles={p:sha256() for p in SOURCES}
    counts=Counter()
    stream=io.StringIO()
    stream.write("\t".join(HEAD)+"\n")
    for identity,grades in score(directory,d,ledger):
        panel=identity[1]
        fields=list(identity)
        for item in grades:
            handles[panel].update(("\t".join(map(str,item))+"\n").encode())
            counts[panel]+=1
            fields.extend(item)
        ensure(len(fields)==len(HEAD),"incomplete anchor row")
        stream.write("\t".join(map(str,fields))+"\n")
    hashes=[dict(panel=p,rows=counts[p],sha256=handles[p].hexdigest()) for p in SOURCES]
    ensure(all(counts[p]==4*d.panel_stats[p]["pairs"] for p in SOURCES),"lost an anchor")
    return deliver(out or reference,{"profiles.tsv.gz":stream.getvalue(),"grades":hashes,
                "summary.json":dump({"version":d.version,"by_panel":hashes})},out is None)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cells",type=Path,required=True)
    p.add_argument("--out",type=Path)
    a=p.parse_args()
    print(encode(a.cells,a.out))
