"""Recover every single-requirement explanation of a forced G40 block."""
from collections import defaultdict
from functools import lru_cache
from hashlib import sha256
from math import prod

from .boundary_counts import COUNTS,CELL,contents,indexed
from .boundary_input import SOURCES,VERSION
from .boundary_scores import flags
from .early_decisions import source
from .systematics import ensure,rows


def supports(frame,result,targets):
    """Each forced yes has an ancestor in the implication graph; each forced no has one denial."""
    ensure(result.feasible,"unavailable for infeasible conditions")
    plus=defaultdict(list)
    minus=defaultdict(list)
    f=frame.closure
    for term in sorted(result.requirements):
        k,sign=term
        if sign=="in":
            for j in f.implied[k]:
                plus[j].append(term)
        else:
            minus[k].append((term,k,"excluded"))
    for k in sorted(plus):
        if k in f.mutex:
            for j in sorted(f.mutex[k]-{k}):
                minus[j].extend((r,k,"exclusive") for r in plus[k])
    ensure(set(plus)==result.yes and set(minus)<=result.no,"missed forced requests")
    def link(x,y):
        return ",".join("/".join(frame.key[i]) for i in f.path(x,y))
    for n in sorted(targets):
        ensure(n in frame.nodes,"not an active node")
        for i in frame.indices[n]:
            if i in result.yes:
                action="in"
                causes=[(term,i,i,"implied") for term in plus[i]]
            elif i in result.no:
                action="out"
                causes=[(r,j,k,kind) for j in sorted(f.implied[i]) for r,k,kind in minus.get(j,())]
            else:
                continue
            ensure(causes,"unexplained forced block")
            seen=set()
            for term,j,k,kind in sorted(causes):
                if term in seen:
                    continue
                seen.add(term)
                sn,sb,sign=frame.literals(term)
                yield dict(node=n,block=frame.key[i][1],action=action,source_node=sn,source_block=sb,
                           source_action=sign,direct=int(term==(i,action)),kind=kind,
                           target_path=link(i,j),source_path=link(term[0],k))


def compelling(r,mode):
    ensure(mode in ("all","split","baseline"),"bad rule")
    mask=flags(r["question"],r["vote"],r["half0"],r["half1"])
    if mode=="baseline" or not mask&(3 if mode=="split" else 12):
        return ""
    return "out" if r["question"]=="O" else "in"


def cell_key(r):
    return r["node"],r["panel"],r["question"],r["unit"]


def selected_cells(directory,d,keys,panel,counts=COUNTS):
    """Authenticate whole indexed blocks before selecting columns by unit."""
    wanted={(n,q,u) for n,p,q,u in keys if p==panel}
    if not wanted:
        return
    digests={(r["node"],r["question"]):r for r in rows(source(counts,"ledger.tsv.gz")) if r["panel"]==panel}
    table={(r["node"],r["question"]):r for r in indexed(directory,panel)}
    if panel in SOURCES:
        base=panel
    else:
        from .sensitivity_counts import REPLACE
        base=REPLACE[panel]
    genes={int(r["position"]):r["locus"] for r in rows(source(COUNTS,"markers.tsv.gz")) if r["panel"]==base}
    with (directory/(panel+".bin.gz")).open("rb") as f:
        for n,q in sorted({(n,q) for n,q,u in wanted}):
            t=table[n,q]
            ensure(all(t[k]==v for k,v in digests[n,q].items()),"unverified node index")
            raw=contents(f,t)
            samples=d.available(n,panel)
            ensure(len(samples)==int(t["units"]) and len(genes)==int(t["loci"]),"unexpected sample count")
            for col,(u,(m,tip)) in enumerate(samples.items()):
                if (n,q,u) not in wanted:
                    continue
                wanted.remove((n,q,u))
                for j in range(len(genes)):
                    values=CELL.unpack_from(raw,(len(samples)*j+col)*CELL.size)
                    ensure(prod(values[:4])==sum(values[4:]),"changed vote count")
                    yield dict(node=n,panel=panel,question=q,unit=u,record=m,tip=tip,position=j,locus=genes[j],
                               **dict(zip(("x","z","y","d","A","B","C","U"),values,strict=True)))
    ensure(not wanted,"missing unit column")
