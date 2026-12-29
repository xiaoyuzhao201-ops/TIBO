"""G56. Restrict all maximal independent sets of the union to each input panel."""
import argparse
import sys
from collections import Counter,defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product
from math import prod
from pathlib import Path

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[2]))
from study.g40.constraints.audit import Universe,baseline,requests
from study.g40.constraints.history import LAYERS,check,read
from study.g41.constraints.audit import FOCUS,PANELS
from study.g52.independent.check import branches,outermost,pattern_count,powerset,outside
from tibo.choice_positions import read44


def maximal(vertices,edges):
    """Bron–Kerbosch with a pivot on the graph of mutually admissible choices."""
    others={v:set(vertices)-{v} for v in vertices}
    for a,b in edges:
        check(a!=b,"self conflict")
        if a in others and b in others:
            others[a].discard(b)
            others[b].discard(a)
    def walk(got,pending,rejected):
        if not pending and not rejected:
            yield got
            return
        pivot=max(pending|rejected,key=lambda k:(len(pending&others[k]),k))
        for v in sorted(pending-others[pivot]):
            yield from walk(got|{v},pending&others[v],rejected&others[v])
            pending.remove(v)
            rejected.add(v)
    return walk(frozenset(),set(vertices),set())


def restrictions(sets,edges,plans):
    """Each individually maximal selection determines a maximal union if compatible.

    A retained vertex in any panel must be retained in EVERY panel containing
    it, since otherwise that panel would admit one more vertex. This is a
    filter on union solutions, not an assumption about shared data sources.
    """
    active=frozenset().union(*sets)
    for keep in maximal(active,edges):
        missing=active-keep
        drops=[s&missing for s in sets]
        if all(d in opts for d,opts in zip(drops,plans,strict=True)):
            yield tuple(opts[d] for d,opts in zip(drops,plans,strict=True)),missing


def decode(field):
    return frozenset(tuple(x.split("/")) for x in field.split(",") if x)


def intersect(domains):
    common=domains[0].keys()
    check(all(m.keys()==common for m in domains),"incomparable domains")
    return {b:frozenset.intersection(*(m[b] for m in domains)) for b in common}


def layout_count(domains):
    return prod(map(len,intersect(domains).values()))


def closed(whole,state):
    vertex=sha256()
    members=sha256()
    frame=whole.frame
    free=required=forbidden=unique=0
    for k in sorted(frame.targets):
        lo,hi=state.lower[k],state.upper[k]
        name=whole.members(k,lo)[0]
        last=name if lo==hi else whole.members(k,hi)[0]
        members.update(f"{k}\t{name}\t{last}\n".encode())
        unique+=int(lo==hi)
        for b in sorted(frame.choices[k]):
            vertex.update(f"{k}\t{b}\t{int(b in hi)}\t{int(b not in lo)}\n".encode())
            required+=int(b in lo)
            forbidden+=int(b not in hi)
            free+=int(b in hi-lo)
    return dict(retained=len(state.active),unique=unique,forced_in=required,forced_out=forbidden,open=free,
                variables_sha256=vertex.hexdigest(),members_sha256=members.hexdigest())


def match(row,**expected):
    for k,val in expected.items():
        check(row[k]==str(val),(k,row[k],val))


def index(rows,*keys):
    result={}
    for row in rows:
        key=tuple(row[k] for k in keys)
        check(key not in result,("duplicate",key))
        result[key]=row
    return result


def run(folder):
    u=Universe(HERE.parents[1])
    plans=list(read44("plans.tsv.gz"))
    coordinates=list(read44("locations.tsv.gz"))
    files={"subsets.tsv":"mask","joint.tsv":"plans","prior.tsv":"","support.tsv.gz":"mask panel plan",
           "unique.tsv.gz":"plans node","delta.tsv.gz":"plans node block","roots.tsv":"id",
           "pairs.tsv.gz":"first plan_a second plan_b"}
    lookup={name.split(".")[0]:index(read(folder/name),"layer",*cols.split()) for name,cols in files.items()}
    for layer in LAYERS:
        whole,_=baseline(u,layer)
        frame=whole.frame
        paths=branches(frame)
        order={k:[frozenset(s) for _,s in frame.targets[k].bands if s] for k in paths if k!=FOCUS}
        order={k:s for k,s in order.items() if len(s)>1}
        allreq={}
        for panel in PANELS:
            file=u.study/("g40/scores/blocks.tsv.gz" if panel=="g40" else "g41/scores/"+panel+".blocks.tsv.gz")
            allreq[panel]=requests(file,layer,frame,{})["split"]
        demands=set.union(*allreq.values())
        edges=set(frame.solve(demands).conflicts)
        vertices=frozenset().union(*edges)
        restricted={p:vertices&v for p,v in allreq.items()}
        catalog={p:{} for p in PANELS}
        hosts=defaultdict(dict)
        domain={}
        maxset={}
        for r in plans:
            if r["layer"]!=layer:continue
            name=r["panel"],r["plan"]
            drop=decode(r["dropped"])
            check(drop not in catalog[name[0]] and name not in domain,"duplicate G44 plan")
            catalog[name[0]][drop]=name[1]
            domain[name]=r["domain"]
        for r in coordinates:
            if r["layer"]==layer and r["scope"]=="split":
                hosts[r["panel"],r["domain"]][r["block"]]=frozenset(r["locations"].split(","))
        prior=set()
        drops={}
        for p,s in restricted.items():
            exact={s-used for used in maximal(s,edges)}
            check(exact==catalog[p].keys(),"incomplete plan catalog")
            min_drop=min(map(len,exact))
            maxset[p]={j for d,j in catalog[p].items() if len(d)==min_drop}
            prior.update(allreq[p]-frozenset().union(*(e for e in edges if set(e)<=s)))
            for d,j in catalog[p].items(): drops[p,j]=d
        previous=frame.solve(prior)
        check(not previous.conflicts,"inconsistent joint prior")
        match(lookup["prior"].pop((layer,)),**closed(whole,previous))
        former=outermost(frame,paths,previous)
        total_distinct=set()
        domain_counts={}
        for p,q in combinations(PANELS,2):
            for i,j in product(catalog[p].values(),catalog[q].values()):
                row=lookup["pairs"].pop((layer,p,i,q,j))
                use_p=restricted[p]-drops[p,i]
                use_q=restricted[q]-drops[q,j]
                agreement=(use_p&restricted[q])==(use_q&restricted[p])
                compatible=not any(a in (use_p|use_q) and b in (use_p|use_q) for a,b in edges)
                k=(p,domain[p,i]),(q,domain[q,j])
                if k not in domain_counts:
                    domain_counts[k]=layout_count([hosts[n] for n in k])
                match(row,both_maximum=int(i in maxset[p] and j in maxset[q]),consistent=int(agreement),
                      compatible=int(compatible),placements=domain_counts[k])
                if not compatible:
                    a,b=(tuple(row[t].split("/")) for t in ("left","right"))
                    check(a in use_p|use_q and b in use_p|use_q and tuple(sorted((a,b))) in edges,"bad pair witness")
        for mask in range(1,1<<len(PANELS)):
            selected=tuple(p for i,p in enumerate(PANELS) if (mask>>i)&1)
            sets=[restricted[p] for p in selected]
            active=frozenset().union(*sets)
            involved={e for e in edges if set(e)<=active}
            cross={e for e in involved if not any(set(e)<=s for s in sets)}
            # If a pair has a common panel, agreement itself forbids taking
            # both endpoints. This is checked for this dataset only.
            check(not cross,"agreement alone insufficient, count separately")
            options=list(restrictions(sets,involved,[catalog[p] for p in selected]))
            entries={names:missing for names,missing in options}
            check(len(entries)==len(options),"ambiguous union")
            best={names for names in entries if all(j in maxset[p] for p,j in zip(selected,names,strict=True))}
            frequency=[Counter(domain[p,j] for j in catalog[p].values()) for p in selected]
            local=0
            for ds in product(*frequency):
                if layout_count([hosts[p,d] for p,d in zip(selected,ds,strict=True)]):
                    local+=prod(freq[d] for freq,d in zip(frequency,ds,strict=True))
            match(lookup["subsets"].pop((layer,str(mask))),panels=",".join(selected),
                  total=prod(len(catalog[p]) for p in selected),consistent=len(entries),
                  compatible=len(entries),local=local,maximum=len(best),conflicts=len(involved),cross_only=len(cross))
            for i,p in enumerate(selected):
                counts=Counter(names[i] for names in entries)
                for j in catalog[p].values():
                    match(lookup["support"].pop((layer,str(mask),p,j)),compatible=counts[j],
                          maximum=int(j in maxset[p]),domain=domain[p,j])
            if selected!=PANELS:continue
            for names,missing in sorted(entries.items()):
                key=",".join(names)
                row=lookup["joint"].pop((layer,key))
                result=frame.solve(demands-missing)
                check(not result.conflicts and previous.active<=result.active,"non-extending union")
                check(decode(row["dropped"])==missing,"different omissions")
                ext=frame.targets[FOCUS]
                check(result.lower[FOCUS]==ext.low,"root lost original minimum")
                choices=outermost(frame,paths,result)
                check(choices==intersect([hosts[p,domain[p,j]] for p,j in zip(selected,names,strict=True)]),"wrong common positions")
                total=pattern_count(paths,choices,order)
                check(total==prod(map(len,choices.values())),"dependent product")
                total_distinct.add(tuple(sorted(choices.items())))
                free=result.upper[FOCUS]-ext.low
                check(free==previous.upper[FOCUS]-ext.low,"root sets changed")
                for g in powerset(free):outside(frame,result,g)
                match(row,maximum=int(names in best),roots=1<<len(free),placements=total,**closed(whole,result))
                for k in frame.order:
                    lo,hi=result.lower[k],result.upper[k]
                    if lo==hi:
                        label,units,records=whole.members(k,lo)
                        match(lookup["unique"].pop((layer,key,k)),id=label,units=len(units),records=records,
                           prior=int(previous.lower[k]==previous.upper[k]),locked=int(frame.targets[k].ways==1))
                    for sign,change in (("in",lo-previous.lower[k]),("out",previous.upper[k]-hi)):
                        for b in change:match(lookup["delta"].pop((layer,key,k,b)),action=sign)
        counts=[dict(d) for d in total_distinct]
        check(all(layout_count([s,t])==0 for s,t in combinations(counts,2)),"overlap")
        size=sum(layout_count([d]) for d in counts)
        baseline_count=pattern_count(paths,former,order)
        for group in powerset(previous.upper[FOCUS]-frame.targets[FOCUS].low):
            name=whole.members(FOCUS,frame.targets[FOCUS].low|group)[0]
            match(lookup["roots"].pop((layer,name)),tuples=len(entries),domains=len(counts),prior=baseline_count,
                placements=size,lost=baseline_count-size,fraction=Fraction(size,baseline_count),overlap=0)
        print(layer,"edges",len(edges),"tuples",len(entries),"domains",len(counts),"union",size,flush=True)
    check(not any(lookup.values()),{k:len(v) for k,v in lookup.items()})


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--results",type=Path,default=HERE.parent/"results")
    run(cli.parse_args().results)
