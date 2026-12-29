"""G54. Global consistency after removing a single reference in every applicable study."""
import argparse
import gzip
from collections import Counter,defaultdict
from hashlib import sha256
from pathlib import Path

from .benchmark import deliver
from .boundary_input import Design,LAYERS
from .boundary_logic import Framework,requirements
from .boundary_results import RESULTS as BASE
from .boundary_scores import SCORES as INITIAL
from .crossed_results import RESULTS as G49
from .early_decisions import source
from .marker_logic import partition,simultaneous,statuses,totals
from .marker_results import TARGETS,endpoints
from .placement_dp import bits
from .reference_scores import HOME,SCORES,VERSION,positions
from .systematics import dump,ensure,rows,tsv

RESULTS=HOME/"results"
POLICIES={"split":("split",0),"whole":("all",2)}
FOCAL=TARGETS|{"i10-n00474","i10-n00468","i10-n36204"}


def conditions(d,values):
    edits=defaultdict(lambda:defaultdict(list))
    seen=set()
    for r in rows(source(SCORES,"blocks.tsv.gz")):
        l,anchor,n,b=(r[k] for k in ("layer","anchor","node","block"))
        old,new=int(r["before"]),int(r["after"])
        key=l,anchor,n,b
        ensure(key not in seen and anchor in d.anchor and old!=new and
            old==sum(x<<j for j,x in enumerate(values[l][n,b])),"wrong removal base")
        seen.add(key)
        for rule,(strategy,shift) in POLICIES.items():
            if ((old^new)>>shift)&3:
                edits[l,rule][anchor].append((n,b,(old>>shift)&3,(new>>shift)&3))
    return edits


def cohorts(anchors,edits):
    """Class zero also includes registered withdrawals that do not change any demand."""
    ids={}
    members=defaultdict(list)
    for anchor in anchors:
        key=tuple(sorted(edits.get(anchor,())))
        members[ids.setdefault(key,len(ids))].append(anchor)
    ensure(next(iter(ids))==() and members[0][0]=="" and sum(map(len,members.values()))==len(anchors),"missing zero case")
    return list(ids),members


def apply(frame,original,groups):
    all_bits=(1<<len(groups))-1
    direct={a:all_bits for a in original}
    for j,items in enumerate(groups):
        for n,b,a,c in items:
            i=frame.id[n,b]
            for mask,sign in ((1,"in"),(2,"out")):
                if (a^c)&mask:
                    initial=direct.get((i,sign),0)
                    ensure(bool(initial&(1<<j))==bool(a&mask),"repeated intervention")
                    direct[i,sign]=initial^(1<<j)
    return direct


def group_hash(items):
    return sha256("".join(k+"\t"+v+"\n" for k,v in sorted(items.items())).encode()).hexdigest()


def describe(frame,base,rule,edits,anchors,reference,out):
    l=frame.layer
    strategy,_=POLICIES[rule]
    keys={"layer":l,"policy":rule}
    cohorts_,members=cohorts(anchors,edits)
    size=len(cohorts_)
    uniform=(1<<size)-1
    active=apply(frame,frame.demands(base)[strategy],cohorts_)
    clashes,withheld,yes,no=simultaneous(frame.closure,active,uniform)
    raw,conf,skip,inc,exc=(totals(v,size) for v in (active.values(),clashes.values(),withheld.values(),yes,no))
    hard=sum(1<<i for i,c in enumerate(conf) if not c)
    for (a,b),s in sorted(clashes.items()):
        x,y=sorted((frame.literals(a),frame.literals(b)))
        out["conflicts"].append(dict(**keys,node=x[0],block=x[1],action=x[2],other_node=y[0],other_block=y[1],other_action=y[2],mask=format(s,"x")))
    for i,(a,b) in enumerate(zip(yes,no,strict=True)):
        if a not in (0,uniform) or b not in (0,uniform):
            n,k=frame.key[i]
            out["variables"].append(dict(**keys,node=n,block=k,forced_in=format(a,"x"),forced_out=format(b,"x")))
    frozen={r["node"]:r for r in rows(source(BASE,"members.tsv.gz"))
            if (r["layer"],r["policy"])==(l,strategy+"_deferred")}
    added=[{} for _ in cohorts_]
    limits=Counter()
    def number(mask):
        return sum(len(members[j]) for j in bits(mask))-int(bool(mask&1))
    for n,c in sorted(frame.nodes.items()):
        r=frozen.pop(n)
        if c.ways==1:
            ensure(r["low"]==r["high"],"changed fixed group")
            continue
        options=partition(frame.indices[n],yes,no,uniform)
        states=[]
        for s in options:
            v=endpoints(frame,yes,no,n,s)
            if s&1:
                ensure(not states and all(r[k]==str(v[k]) for k in ("low","high","min_units","max_units")),"mismatched G40")
            if v["unique"]:
                for j in bits(s):added[j][n]=v["low"]
            states.append((s,v))
            if len(options)>1 or n in FOCAL or v["unique"]:
                out["endpoints"].append(dict(**keys,node=n,**v,cases=number(s),mask=format(s,"x")))
        main=states[0][1]
        identity=main["low"] if main["unique"] else ""
        lost=changed=gained=0
        for s,v in states:
            if identity and not v["unique"]:lost|=s
            if identity and v["unique"] and v["low"]!=identity:changed|=s
            if not identity and v["unique"]:gained|=s
        if not (identity or gained or n in FOCAL): continue
        keep=int(bool(identity) and not (lost|changed))
        eligible=hard if hard&1 else uniform
        stable=int(bool(identity) and not (eligible&(lost|changed)))
        joint=(l,n) in reference and rule=="split"
        if joint: ensure(identity==reference[l,n],"G49 baseline mismatch")
        limits.update(dict(base_new=int(bool(identity)),diagnostic=keep,conditional=stable,prior=int(joint),
                           both=int(joint and stable),lost_any=int(bool(lost)),changed_any=int(bool(changed)),
                           gained_any=int(bool(gained))))
        out["identity"].append(dict(**keys,node=n,original=identity,g49=int(joint) if rule=="split" else "",
            stable=keep,conditional=stable,lost=number(lost),changed=number(changed),gained=number(gained),
            loss_mask=format(lost,"x"),change_mask=format(changed,"x"),gain_mask=format(gained,"x")))
    ensure(not frozen,"missing original group")
    exchange={}
    for i,sig in enumerate(statuses(frame,yes,no,size,canonical=True)):
        data=dict(requests=raw[i],conflicts=conf[i],deferred=skip[i],forced_in=inc[i],forced_out=exc[i],
            open=len(yes)-inc[i]-exc[i],newly_unique=len(added[i]),variables_sha256=sig,new_sha256=group_hash(added[i]))
        out["cohorts"].append(dict(**keys,index=i,withdrawals=len(members[i])-int(i==0),altered_blocks=len(cohorts_[i]),
                            hard_feasible=int(not conf[i]),lost=len(added[0].keys()-added[i].keys()),
                            changed=sum(added[i][n]!=added[0][n] for n in added[0].keys()&added[i].keys()),
                            gained=len(added[i].keys()-added[0].keys()),**data))
        for a in members[i]:
            exchange[a]=i,data
    for a in anchors:
        i,data=exchange[a]
        out["index"].append(dict(**keys,anchor=a,index=i))
        out["solutions"].append(dict(**keys,anchor=a,**data))
    out["summary.tsv"].append(dict(**keys,withdrawals=len(anchors)-1,cohorts=size,hard_base=int(bool(hard&1)),
        hard_feasible=number(hard),min_conflicts=min(conf),max_conflicts=max(conf),min_new=min(map(len,added)),
        max_new=max(map(len,added)),**limits))
    print(out["summary.tsv"][-1],flush=True)


def compute(*,check=True):
    d=Design()
    base=requirements(source(INITIAL,"blocks.tsv.gz"))
    edits=conditions(d,base)
    previous={(r["layer"],r["node"]):r["original"] for r in rows(source(G49,"identity.tsv.gz"))
              if int(r["conditional_invariant"])}
    anchors=positions(d)
    out=defaultdict(list)
    for layer in LAYERS:
        frame=Framework(d,layer)
        for rule in POLICIES:
            describe(frame,base[layer],rule,edits[layer,rule],anchors,previous,out)
    data=tsv(out["solutions"]).encode()
    if check:ensure(data==gzip.decompress((HOME/"independent/solutions.tsv.gz").read_bytes()),"independent reference solutions differ")
    meta={"version":VERSION,"anchors":len(anchors)-1,"solutions_sha256":sha256(data).hexdigest(),"rows":{k:len(v) for k,v in out.items()}}
    return {(k if k.endswith(".tsv") else k+".tsv.gz"):tsv(v) for k,v in out.items()}|{"summary.json":dump(meta)}


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out",type=Path)
    a=parser.parse_args()
    print(deliver(a.out or RESULTS,compute(),a.out is None))
