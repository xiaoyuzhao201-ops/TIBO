"""Independent support enumeration, range sweep and exact-membership audit for G15."""
from collections import Counter,defaultdict
from itertools import product,combinations
import argparse,json,sys
from pathlib import Path
BASE=Path(__file__).resolve().parent
sys.path[:0]=[str(BASE),str(BASE.parent)]
from audit_extensions import (Tree,projection,registry,require,DATA,STUDIES,PANELS,rows,parse,
                              keyed,digest,sweep,basis,previous)


def possible(choice):
    edges=set().union(*choice)
    support={e:frozenset(i for i,s in enumerate(choice) if e in s) for e in edges}
    values=set(support.values())
    return frozenset(e for e,ids in support.items() if not any(ids<x for x in values))


def priority(choice):
    covered=set()
    edges=set().union(*choice)
    for weights in product((1,len(choice)+1),repeat=len(choice)):
        scores={e:sum(w for w,s in zip(weights,choice) if e in s) for e in edges}
        best=max(scores.values())
        covered.update(e for e in edges if scores[e]==best)
    return covered


def small():
    from tibo.systematics.compatibility import combine
    count=pairs=0
    def domain(size):
        return [frozenset(g) for n in range(1,size+1) for g in combinations(range(size),n)]
    for width,depth in ((5,3),(3,4)):
        for n in range(1,depth+1):
            for options in product(domain(width),repeat=n):
                direct=possible(options)
                fitted,choices,inconsistent=combine([[x] for x in options])
                require(direct==fitted==priority(options) and choices==Counter({direct:1}) and
                        inconsistent==int(not frozenset.intersection(*options)),options)
                count+=1
    pools=[[q] for q in domain(3)]+list(combinations(domain(3),2))
    for options in product(pools,repeat=3):
        direct=Counter(possible(g) for g in product(*options))
        result,groups,n=combine(options)
        impossible=sum(not frozenset.intersection(*g) for g in product(*options))
        require(n==impossible and groups==direct and result==set().union(*direct),options)
        pairs+=1
    print("enumerated",count,"one set per study and",pairs,"multi-treatment configurations",flush=True)


def read_options(tree,units,folder):
    options=defaultdict(lambda:defaultdict(set))
    for study,panels in PANELS.items():
        shared={r["kew4"] for r in units.values() if r[study] and r["kew4"]}
        inverse,_=projection(tree,shared,folder,study)
        for panel in panels:
            table=keyed(folder/f"{panel}.tsv","unit")
            require(table.keys()=={u for u,r in units.items() if r[study] and not r["kew4"]},panel)
            for u,r in table.items():
                require(r["sample"]==units[u][study] and r["panel"]==panel,"wrong material")
                for x in [r[k] for k in ("optima","normalized","even","odd")]+[
                        term.split("=")[1] for term in r["omissions"].split(";") if term]:
                    hits=parse(x)
                    group=frozenset().union(*(inverse[v] for v in hits))
                    require(bool(group),"cannot use empty ballot")
                    options[u][study].add(group)
    return options


def audit_domains(tree,units,folder,profiles,old):
    options=read_options(tree,units,folder)
    table=keyed(profiles,"unit")
    hull=keyed(old,"unit")
    require(options.keys()==table.keys()==hull.keys(),"missing profile")
    out=defaultdict(list)
    total=Counter()
    for u in sorted(options):
        t=options[u]
        r=table[u]
        labels=sorted(t,key=lambda s:(s=="nuclear",s))
        require(r["studies"].split(",")==labels,u)
        for s in PANELS:
            family=[frozenset(parse(p)) for p in r["options_"+s].split(";") if p]
            require(len(family)==len(t.get(s,())) and set(family)==t.get(s,set()),(u,s))
        outcomes=Counter()
        bad=0
        omit={s:set() for s in PANELS}
        for choice in product(*(t[s] for s in labels)):
            best=possible(choice)
            outcomes[best]+=1
            if not set.intersection(*(set(g) for g in choice)):
                bad+=1
            for s in PANELS:
                remaining=[g for name,g in zip(labels,choice) if name!=s]
                omit[s].update(possible(remaining) if remaining and s in labels else best)
        recorded=Counter()
        for part in r["results"].split(";"):
            w,x=part.split("=")
            require(int(w)>0,"empty outcome")
            recorded[frozenset(parse(x))]+=int(w)
        chosen=set().union(*outcomes)
        union=set().union(*(value for optionset in t.values() for value in optionset))
        require(recorded==outcomes and parse(r["compatible"])==chosen and
                len(outcomes)==len(r["results"].split(";"))==int(r["distinct"]) and
                int(r["profiles"])==sum(outcomes.values()) and int(r["inconsistent"])==bad and
                len(chosen)==int(r["compatible_n"]) and union==parse(hull[u]["hull"]) and
                len(union)==int(r["original_n"]) and chosen<=union,("result",u))
        out["compatible"].append(chosen)
        for s in PANELS:
            require(omit[s]==parse(r["drop_"+s]),(u,s))
            out["drop_"+s].append(omit[s])
        n=sum(outcomes.values())
        total.update(profiles=n,inconsistent=bad,narrower=int(chosen<union),positions=len(chosen),
                     original=len(union),fixed=int(len(chosen)==1),conflict_units=int(bad>0),
                     never_joint=int(n==bad))
        total["maximum"]=max(total["maximum"],n)
    return out,total
# Iterate every optimum independently. Join by the actual member set alone.
def groups(folder,mode,tree,keys,domain,bounds,roster,queries):
    retained={}
    for node,tag,indices in sweep(tree,keys,domain,None,bounds=bounds):
        leaves=tree.samples[tree.first[node]:tree.last[node]]
        members=frozenset([roster[t][0] for t in leaves]+[queries[i] for i in indices])
        require(members not in retained and len(members)>1,("duplicate",node))
        retained[members]=(node,keys[node],len(leaves),tag)
    return retained


def audit_groups(table,trials,peers,units,old,base):
    reference=keyed(table,"id")
    keep={}
    shared=set.intersection(*(set(t) for t in trials))
    for group in shared:
        materials=[m for u in group for m in units[u]["materials"].split(",")]
        uid="tbg"+digest(materials)
        tags=",".join(branches[group][3] for branches in trials)
        node,anchor,n,_=trials[0][group]
        row=dict(id=uid,anchor=node,anchor_id=anchor,anchors=n,additions=len(group)-n,units=len(group),
                 occurrences=len(materials),endpoint=tags,previous=int(uid in old))
        crossed=False
        for study,reference_tree in peers.items():
            tips=[units[u][study] for u in group if units[u][study]]
            state,count,lca,mixed=reference_tree.projected(tips)
            row.update({study:state,study+"_tips":count,study+"_mrca":lca,study+"_crossing":mixed})
            crossed|=state=="crossing" and study!="kew4"
        row["decision"]="root" if len(group)==len(units) else "peer_crossing" if crossed else "retained"
        require({k:str(v) for k,v in row.items()}==reference.pop(uid),("decision",uid))
        if not crossed:
            keep[uid]=group
    require(not reference and any(len(g)==len(units) for g in keep.values()),"unexpected decisions")
    require(all(keep[uid]==base[uid] for uid in base.keys()&keep.keys()),"membership changed")
    return keep


def members(tree,units):
    require(tree.leaf.keys()==units.keys(),"wrong roster")
    return {node:frozenset(tree.samples[tree.first[node]:tree.last[node]]) for node in tree.order if node not in tree.tip}


def real(series,source,positions,ext,folder):
    units,roster=registry()
    queries=sorted(u for u,r in units.items() if not r["kew4"])
    primary=members(Tree(ext/"hierarchy.tsv.gz"),units)
    summary=json.loads((folder/"summary.json").read_text())
    trials=defaultdict(list)
    labels=[fit["label"] for fit in summary["fits"]]
    require(labels[0]=="solution" and len(set(labels))==len(labels) and
            {p.name for p in folder.glob("*-profiles.tsv.gz")}=={l+"-profiles.tsv.gz" for l in labels},
            "fit labels")
    keys_by_set={}
    for index,fit in enumerate(summary["fits"]):
        label=fit["label"]
        loc=positions/label if index else positions
        tree=Tree(loc/"anchor.tsv.gz" if index else source/"scores/candidate.tsv.gz")
        domains,total=audit_domains(tree,units,loc,folder/f"{label}-profiles.tsv.gz",ext/f"{label}-choices.tsv.gz")
        require(all(fit[k]==v for k,v in total.items()),("summary",total))
        if not index:
            keys=basis(tree,source/"hierarchy.tsv.gz",roster["kew4"])
            keys_by_set={frozenset(tree.samples[tree.first[v]:tree.last[v]]):k for v,k in keys.items()}
        else:
            keys={}
            for v in tree.order:
                ids=frozenset(tree.samples[tree.first[v]:tree.last[v]])
                if ids in keys_by_set:
                    keys[v]=keys_by_set[ids]
            require(len(keys)==len(keys_by_set),"incomplete tie comparison")
        for mode,options in domains.items():
            check=(folder/f"{label}-bounds.tsv.gz" if mode=="compatible" else None)
            trials[mode].append(groups(folder,mode,tree,keys,options,check,roster["kew4"],queries))
        print(label,"profiles and bounds",dict(total),flush=True)
    peers={s:Tree(DATA/("kew4" if s=="kew4" else "genetic")/(s+".tsv.gz")) for s in STUDIES}
    old=previous(units)
    kept=[]
    for mode,variants in trials.items():
        mapping=audit_groups(folder/f"{mode}-decisions.tsv.gz",variants,peers,units,old,primary)
        if mode=="compatible":
            require(primary.keys()<=mapping.keys() and members(Tree(folder/"hierarchy.tsv.gz"),units)==mapping,
                    "baseline or hierarchy changed")
        kept.append(set(mapping))
        require(summary["modes"][mode]["retained"]==len(mapping)-1,"retained count")
        print(mode,"retained",len(mapping)-1,flush=True)
    common=set.intersection(*kept)
    require(len(common-primary.keys())==summary["new_in_all"] and len(common)-1==summary["in_all_scenarios"],
            "sensitivity totals")
    print("all checks passed",series,flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("series",nargs="?",type=int,choices=[10,11])
    p.add_argument("--also-small",action="store_true")
    for k in ("archive","positions","extensions","folder"):
        p.add_argument("--"+k,type=Path)
    a=p.parse_args()
    if a.also_small or not a.series:
        small()
    if a.series:
        name="g"+str(a.series)
        real(a.series,a.archive or DATA/("inference" if a.series==10 else "regraft"),
             a.positions or DATA/"positions"/name,a.extensions or DATA/"extensions"/name,
             a.folder or DATA/"compatible"/name)
