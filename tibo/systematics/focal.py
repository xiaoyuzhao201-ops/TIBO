"""Matched Alismatales. Only compare a partition after checking membership in every source."""
from collections import Counter
from itertools import combinations
from . import ensure, tsv, dump
from .compare import matched, alismatales, consensus
from .reuse import tokens
from .tree import Index


def align(c,studies,mode):
    by_tree={}
    for s in studies:
        if mode=="strict":
            links=matched(c.samples[s],"strict")
        else:
            # Require one and the same single run as the entire run field here.
            links={key:next(iter(t)) for key,r in c.samples[s].items() if len(t:=tokens(r))==1}
            cnt=Counter(links.values())
            links={k:v for k,v in links.items() if cnt[v]==1}
        by_tree[s]={k:v for k,v in links.items() if c.samples[s][k]["ref_order"]=="Alismatales"}
    shared=set.intersection(*(set(v.values()) for v in by_tree.values()))
    selected={s:{k:v for k,v in links.items() if v in shared} for s,links in by_tree.items()}
    parts={}
    for s,binding in selected.items():
        ensure(len(binding)==len(shared),"ambiguous focal tip")
        for sid,w in binding.items():
            f=c.samples[s][sid]["ref_family"]
            group={"Araceae":"A","Tofieldiaceae":"T"}.get(f,"C")
            ensure(parts.setdefault(w,group)==group,"partition changed between studies")
    return selected,parts


def focal_products(c):
    scopes=[("three",("kew4","nuclear","plastid"),"strict"),
            ("four",("kew4","nuclear","plastid","chen"),"strict"),
            ("runs",("kew4","nuclear","chen"),"runs"),
            ("pair",("kew4","nuclear"),"runs")]
    jackknife=[]
    results={}
    for tag,studies,mode in scopes:
        select,groups=align(c,studies,mode)
        codes=sorted(groups)
        inverse={s:{v:k for k,v in select[s].items()} for s in studies}
        names={k:c.names.by_id[k]["taxon_name"] if mode=="strict" else k for k in codes}
        out=[]
        for k in codes:
            r=dict(key=k,group=groups[k])
            for s in studies:
                t=inverse[s][k]
                r[s]=t
                r[s+"_name"]=c.samples[s][t]["scientific_name"]
            out.append(r)
        yield f"focus/{tag}-samples.tsv",tsv(out)
        splits={s:c.trees[s].projected_splits(select[s]) for s in studies}
        common=set.intersection(*(set(x) for x in splits.values()))
        combined=Index(consensus({k:[] for k in common},{k:[] for k in common},codes,names))
        yield f"focus/{tag}-consensus.nwk",combined.newick(tip_labels=names)
        summary=dict(mode=mode,counts=dict(Counter(groups.values())),common=len(common),
                     clusters={s:len(splits[s]) for s in studies},
                     pair_shared={s+"-"+t:len(splits[s].keys()&splits[t].keys()) for s,t in combinations(studies,2)})
        sensitivity=Counter()
        for exclude in [None,*codes]:
            row=dict(scope=tag,omitted=exclude or "",label=names.get(exclude,""),omitted_group=groups.get(exclude,""),
                     **{s:"" for s in ("kew4","nuclear","plastid","chen")})
            for s in studies:
                subset={k:v for k,v in select[s].items() if v!=exclude}
                row[s]=alismatales(c.trees[s],c.samples[s],subset)["resolution"]
            answer=" / ".join(row[s] for s in studies)
            if exclude is None:
                summary.update(studies=list(studies),full=answer)
            else:
                sensitivity[answer]+=1
            jackknife.append(row)
        results[tag]=dict(**summary,leave_one_out=dict(sensitivity))
    yield "focus/deletions.tsv",tsv(jackknife)
    yield "focus/summary.json",dump(results)
