"""Audit common-edge claims directly with concrete trees and simultaneous truth tables.

This script does not call the production envelope, co-insertion or sensitivity
routines. Each bit indexes a different subset of assumed supplemental groups.
"""
from bisect import bisect_left
from collections import Counter,defaultdict
import argparse,json,random,sys
from pathlib import Path
HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE),str(HERE.parent)]
from tibo.systematics import DATA,rows,ensure
from tibo.systematics.tree import Index
from tibo.systematics.insertion import unpack


def inputs(home,series):
    d=home/"extensions"/series
    for item in json.loads((d/"summary.json").read_text())["representatives"]:
        label=item["label"]
        path=(home/("inference" if series=="g10" else "regraft")/"scores/candidate.tsv.gz"
              if label=="solution" else home/"positions"/series/label/"anchor.tsv.gz")
        yield label,Index(rows(path)),d/(label+"-choices.tsv.gz"),home/"compatible"/series/(label+"-profiles.tsv.gz")


def original(mode,a,b):
    for ra,rb in zip(rows(a),rows(b),strict=True):
        ensure(ra["unit"]==rb["unit"],"projection roster changed")
        if mode=="wide":
            x=unpack(ra["hull"])
        else:
            x=unpack(rb["compatible"])
            if mode=="guarded":
                for k in rb:
                    if k.startswith("drop_"):
                        x.update(unpack(rb[k]))
        yield ra["unit"],x


def trials(eligible,families,rng,random_count):
    # Empty and full, singleton assertions and omissions, entire components,
    # omissions of each component including every nested group, mixed subsets.
    all_g=frozenset(eligible)
    items=[all_g,frozenset()]
    groups=sorted(all_g)
    parent={k:max((a for a in groups if families[k]<=families[a]),key=lambda a:len(families[a]))
            for k in groups}
    major=set(parent.values())
    for k in groups:
        items.extend([frozenset({k}),all_g-{k}])
    for k in sorted(major):
        group=frozenset(x for x,v in parent.items() if v==k)
        items.extend([group,all_g-group])
    for _ in range(random_count):
        items.append(frozenset(k for k in groups if rng.getrandbits(1)))
    states=dict.fromkeys(items)
    table={s:i for i,s in enumerate(states)}
    all_bits=(1<<len(states))-1
    enabled={k:sum(1<<i for s,i in table.items() if k in s) for k in groups}
    return all_g,major,table,all_bits,enabled,parent


def position_masks(domains,eligible,families,enabled,full):
    """For every unit, partition scenarios by its actual allowed position set."""
    masks={}
    for u,seq in domains.items():
        rest=full
        parts=[]
        for group in sorted((k for k in eligible if u in families[k]),key=lambda k:-len(families[k])):
            subset=enabled[group]&rest
            rest^=subset
            choices=set.intersection(*(domains[x] for x in families[group]))
            ensure(choices,"no possible shared insertion")
            parts.append((subset,sorted(choices)))
        parts.append((rest,sorted(seq)))
        masks[u]=parts
    return masks


def flags(seq,start,end,inside):
    if inside:
        return start<=seq[0] and seq[-1]<end
    i=bisect_left(seq,start)
    return i==len(seq) or seq[i]>=end


def permitted(parts,start,end,inside):
    return sum(mask for mask,seq in parts if flags(seq,start,end,inside))


def clauses(terms,enabled,full):
    outcome=full
    for names in terms.values():
        match=0
        for name in names:
            match|=enabled[name]
        outcome&=match
    return outcome


def branch(tree,anchor):
    k=tree.mrca(anchor)
    ensure(tree.n(k)==len(anchor),"projection does not occur in another fit")
    return k


def concrete(t,result,overlay,anchors,mask,assign,eligible):
    """Record clades at every subdivision after an actual insertion of whole components."""
    at=defaultdict(list)
    for g,units,position in assign:
        at[t.pre[position-1]].append((g,units))
    realized=set()
    below={}
    for v in reversed(t.pre):
        rec=t.records[v]
        x=mask[anchors[rec["sample"]]] if rec["sample"] else sum(below.pop(c) for c in t.children[v])
        realized.add(x)
        for g,units in at[v]:
            if g in eligible:
                for k in overlay:
                    if k<=units:
                        realized.add(sum(mask[u] for u in k))
            x+=sum(mask[u] for u in units)
            realized.add(x)
        below[v]=x
    ensure(below[t.root]==(1<<len(mask))-1,"incomplete concrete insertion")
    for k in result.pre:
        if result.children[k]:
            ensure(sum(mask[u] for u in result.descendants(k)) in realized,"missing concrete group "+k)


def check(home,series,mode,num,draws):
    rng=random.Random(665290)
    d=home/"bundled"/series/mode
    t=Index(rows(home/"screened"/series/"hierarchy.tsv.gz"))
    units=list(rows(home/"extent"/"units.tsv.gz"))
    anchors={r["kew4"]:r["sample"] for r in units if r["kew4"]}
    reverse={u:x for x,u in anchors.items()}
    labels={r["sample"]:1<<i for i,r in enumerate(units)}
    result=Index(rows(d/"hierarchy.tsv.gz"))
    ensure(result.leaf.keys()==labels.keys(),"wrong roster")
    families={k:frozenset(t.descendants(k)) for k in t.pre if t.children[k] and
              all(x not in reverse for x in t.descendants(k))}
    keep=set(families)
    active=[]
    for label,tree,a,b in inputs(home,series):
        domains=dict(original(mode,a,b))
        edges={k:set.intersection(*(domains[u] for u in g)) for k,g in families.items()}
        keep.intersection_update(k for k,x in edges.items() if x)
        active.append((label,tree,domains,edges))
    ensure(keep=={k for k in result.pre if result.children[k] and
            all(x not in reverse for x in result.descendants(k))},"incorrect feasible group selection")
    eligible,major,states,full,enabled,parent=trials(keep,families,rng,num)
    pure=[families[k] for k in sorted(eligible)]
    old={r["id"] for r in rows(d/"baseline.tsv.gz") if r["decision"]!="peer_crossing"}
    goals={k:set(result.descendants(k)) for k in result.pre if result.children[k] and k not in old|eligible}
    certificates={r["id"]:r for r in rows(d/"dependence.tsv.gz")}
    ensure(goals.keys()==certificates.keys(),"incomplete dependence list")
    all_hits=dict.fromkeys(goals,full)
    total=0
    for label,tree,domains,edges in active:
        saved={r["id"]:r for r in rows(d/(label+"-groups.tsv.gz"))}
        ensure(saved.keys()==edges.keys() and all(unpack(saved[k]["positions"])==v and
              saved[k]["largest"]==parent.get(k,"") for k,v in edges.items()),"corrupt domain overlap")
        choices={r["unit"]:unpack(r["positions"]) for r in rows(d/(label+"-units.tsv.gz"))}
        picked={u:k for k in sorted(major) for u in families[k]}
        ensure(domains.keys()==choices.keys() and all(choices[u]==(edges[picked[u]] if u in picked else x)
               for u,x in domains.items()),"incorrect shared domain")
        for i in range(draws):
            def pick(seq):
                return min(seq) if i==0 else max(seq) if i==1 else rng.choice(sorted(seq))
            moves=[(k,families[k],pick(edges[k])) for k in sorted(major)]
            moves.extend((u,{u},pick(domains[u])) for u in domains if u not in picked)
            rng.shuffle(moves)
            concrete(tree,result,pure,anchors,labels,moves,eligible)
        positions={k:i for i,k in enumerate(tree.pre,1)}
        assignment=position_masks(domains,eligible,families,enabled,full)
        for k,g in goals.items():
            v=branch(tree,[reverse[x] for x in g if x in reverse])
            end=positions[v]+2*tree.n(v)-1
            proof=json.loads(certificates[k]["conditions"])[label]
            oks=0
            for side in ("D","I"):
                start=positions[v]+int(side=="D")
                hit=full
                for u,parts in assignment.items():
                    hit&=permitted(parts,start,end,u in g)
                    if not hit:
                        break
                ensure(bool(hit)==(side in proof) and (not hit or clauses(proof[side],enabled,full)==hit),
                       "incorrect placement condition for "+k)
                oks|=hit
            all_hits[k]&=oks
            total+=len(states)
    for k,hit in all_hits.items():
        c=certificates[k]
        ensure(hit&1 and not hit&2,"not a conditional group")
        essential={a for a in eligible if not hit>>states[eligible-{a}]&1}
        necessary={a for a in major if not hit>>states[frozenset(k for k in eligible if parent[k]!=a)]&1}
        ensure(sorted(necessary)==list(filter(None,c["necessary"].split(","))) and
               sorted(essential)==list(filter(None,c["essential"].split(","))),"incorrect omission impact")
        sets=[set(x) for x in json.loads(c["components"])]
        ensure(int(c["minimum"])==min(map(len,sets)),"incorrect minimum")
        for s,i in states.items():
            if s<=major:
                ensure(any(x<=s for x in sets)==bool((hit>>i)&1),"incorrect sufficient sets")
    print(series,mode,len(eligible),"pure",len(major),"components",len(goals),"additional",len(states),
          "scenarios",total,"comparisons",draws*len(active),"witness trees",flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("series",choices=("10","11"))
    p.add_argument("--data",type=Path,default=DATA)
    p.add_argument("--random",type=int,default=100)
    p.add_argument("--draws",type=int,default=3)
    a=p.parse_args()
    for mode in ("wide","guarded","compatible"):
        check(a.data,"g"+a.series,mode,a.random,a.draws)
