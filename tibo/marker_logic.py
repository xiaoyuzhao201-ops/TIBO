"""G47. Resolve all synchronized single-marker deletions using sets of scenarios."""

import gzip
import json
from collections import Counter,defaultdict
from hashlib import sha256

from .boundary_input import LAYERS,SOURCES
from .boundary_scores import flags,read_profiles
from .early_decisions import source
from .marker_counts import HOME,marker_order
from .marker_scores import SCORES
from .placement_dp import bits
from .systematics import ensure,rows

REFERENCE=HOME/"independent"


def scenarios():
    items=[("g40",-1,"")]+[(s,j,g) for s,v in marker_order().items() for j,g in enumerate(v)]
    ensure(len(items)==len(set(items))==1769,"ambiguous locus")
    return items


def check_arithmetic(scores=SCORES,reference=REFERENCE,panels=tuple(SOURCES)):
    """Compare every changed readout with the independently computed integer threshold."""
    table=gzip.decompress(source(scores,"changes.tsv.gz").read_bytes()).splitlines(keepends=True)
    def order(line):
        p,i,g,n,u,q,*rest=line.split(b"\t",6)
        return tuple(panels).index(p.decode()),n,q!=b"O",u,int(i)
    data=sha256(table[0])
    for row in sorted(table[1:],key=order):
        data.update(row)
    ref=json.loads((reference/"arithmetic.json").read_text())
    ensure(data.hexdigest()==ref["sha256"] and len(table)-1==sum(r["changed_rows"] for r in ref["by_panel"].values()),
           "independent marker regrading mismatch")
    return data.hexdigest()


def mask(votes):
    value=0
    for v in votes:
        value|=v
    return value


def reconstruct(d,markers):
    """Independent sparse replacement at profile level, then OR within each actual block."""
    base=defaultdict(dict)
    for n,p,q,u,m,t,number,v,count0,x,count1,y in read_profiles():
        base[n,d.block[u]][p,q,u]=flags(q,v,x,y)
    indices={s:j for j,s in enumerate(markers)}
    moves=defaultdict(dict)
    for r in rows(source(SCORES,"changes.tsv.gz")):
        n,p,q,u=(r[k] for k in ("node","panel","question","unit"))
        idx=indices[p,int(r["position"]),r["locus"]]
        b=d.block[u]
        value=flags(q,r["vote"],r["half0"],r["half1"])
        if base[n,b][p,q,u]!=value:
            updates=moves[idx,n,b]
            ensure((p,q,u) not in updates,"duplicate independent substitution")
            updates[p,q,u]=value
    expected={}
    for (idx,n,b),delta in moves.items():
        a=base[n,b]
        old=mask(a.values())
        new=mask((a|delta).values())
        if old!=new:
            for layer in LAYERS:
                c=d.claims[layer].get(n)
                if c and c.kept and d.blocks[b]<=c.optional:
                    expected[layer,idx,n,b]=old,new
    result={l:[] for l in LAYERS}
    for r in rows(source(SCORES,"blocks.tsv.gz")):
        n,l,b=r["node"],r["layer"],r["block"]
        idx=indices[r["panel"],int(r["position"]),r["locus"]]
        old,new=int(r["before"]),int(r["after"])
        ensure(expected.pop((l,idx,n,b))==(old,new),"wrong block effect")
        if (old^new)&3:
            result[l].append((idx,n,b,old&3,new&3))
    ensure(not expected,"missing changed block")
    return result


def totals(masks,size):
    counts=Counter(masks)
    vector=[counts.pop((1<<size)-1,0)]*size
    for m,c in counts.items():
        for j in bits(m):
            vector[j]+=c
    return vector


def simultaneous(closure,demands,universe):
    """Compute the deferred strategy for every intervention; full hard is identical wherever feasible."""
    ensure(all(0<m<=universe for m in demands.values()),"empty or invalid activation")
    conflicts={}
    withheld=defaultdict(int)
    for pair in closure.clash(demands):
        a,b=pair
        if overlap:=demands[a]&demands[b]:
            conflicts[pair]=overlap
            withheld[a]|=overlap
            withheld[b]|=overlap
    yes=[0]*len(closure.edges)
    no=yes.copy()
    for (i,sign),m in sorted(demands.items()):
        active=m&~withheld.get((i,sign),0)
        if sign=="in":
            yes[i]=active
        else:
            no[i]=active
    for i in reversed(range(len(yes))):
        if not yes[i]:
            continue
        for p in closure.edges[i]:
            yes[p]|=yes[i]
    for i,group in closure.mutex.items():
        if yes[i]:
            for j in group:
                if i!=j:
                    no[j]|=yes[i]
    for i,edges in enumerate(closure.edges):
        for j in edges:
            no[i]|=no[j]
        ensure(not yes[i]&no[i],"contradictory deferred scenario")
    return conflicts,withheld,yes,no


def activate(frame,original,changes,universe):
    demands={k:universe for k in frame.demands(original)["split"]}
    for idx,n,b,old,new in changes:
        i=frame.id[n,b]
        for code,act in ((1,"in"),(2,"out")):
            if (old^new)&code:
                previous=demands.get((i,act),0)
                ensure(idx>0 and bool(previous&(1<<idx))==bool(old&code),"repeated state update")
                demands[i,act]=previous^(1<<idx)
    return demands


def partition(indices,yes,no,universe):
    """Nonempty scenario cohorts sharing precisely the same three-valued member statuses."""
    groups=[universe]
    for i in indices:
        a,b=yes[i],no[i]
        if not a|b or a==universe or b==universe:
            continue
        z=universe^(a|b)
        groups=[s&u for s in groups for u in (a,b,z) if s&u]
    ensure(sum(x.bit_count() for x in groups)==universe.bit_count(),"overlap or missing scenario")
    return sorted(groups,key=lambda s:s&-s)


def statuses(frame,yes,no,size,*,canonical=False):
    """Compact deltas against the G40 deferred states. Hash the full column per deletion."""
    base=bytearray(b"?"*len(yes))
    changes=defaultdict(list)
    all_cases=(1<<size)-1
    indices=(frame.id[k] for k in frame.order) if canonical else range(len(yes))
    ensure(len(yes)==len(no)==len(frame.key),"incomplete state vector")
    for i,j in enumerate(indices):
        a,b=yes[j],no[j]
        base[i]=43 if a&1 else 45 if b&1 else 63
        for char,where in ((43,a),(45,b),(63,all_cases^(a|b))):
            if char!=base[i]:
                for j in bits(where):
                    changes[j].append((i,char))
    for j in range(size):
        column=base.copy()
        for i,char in changes[j]:
            column[i]=char
        yield sha256(column).hexdigest()
