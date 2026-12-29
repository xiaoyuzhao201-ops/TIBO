"""G52. Check the root fibres by a direct block-path census from the G40 independent model."""
import argparse
import sys
from collections import Counter,defaultdict
from itertools import combinations
from math import prod
from pathlib import Path

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[2]))
from study.g40.constraints.audit import Universe,baseline,requests
from study.g40.constraints.history import LAYERS,check,read,verified
from study.g40.constraints.solver import admissible
from study.g41.constraints.audit import FOCUS,PANELS


def powerset(objects):
    options=tuple(sorted(objects))
    for n in range(len(options)+1):
        yield from map(frozenset,combinations(options,n))


def branches(model):
    result={}
    for node in model.order:
        if node==FOCUS: result[node]=frozenset([node])
        elif model.parent[node] in result: result[node]=result[model.parent[node]]|{node}
    # The subtree and the graph above the root can be glued along any
    # assignment to the root. Verify the actual separator, not only degrees.
    fixed=model.targets[FOCUS].low
    check(all(model.targets[k].high<=fixed for k in result if k!=FOCUS),"variable crosses root")
    return result


def outermost(model,paths,state):
    options={}
    for b in model.targets[FOCUS].low:
        have={n for n in paths if b in state.lower[n]}
        can={n for n in paths if b in state.upper[n]}
        loc=frozenset(n for n,branch in paths.items() if have<=branch<=can)
        check(loc and set.union(*(set(paths[k]) for k in loc))==can,"path loss")
        options[b]=loc
    return options


def pattern_count(paths,choices,ordered):
    """Project each block onto ordered vertices and multiply sparse histograms.

    A product retains the subset in each target, not merely how many blocks
    were selected. A local check enforces the G28 order on each such subset.
    """
    focus=tuple(sorted(ordered))
    touch=set().union(*(set().union(*bands) for bands in ordered.values()))
    empty=tuple(frozenset() for _ in focus)
    table=Counter({empty:1})
    for b in sorted(touch):
        options=Counter(tuple(frozenset([b]) if n in paths[leaf] else frozenset() for n in focus) for leaf in choices[b])
        new=Counter()
        for key,c in table.items():
            for delta,k in options.items(): new[tuple(x|y for x,y in zip(key,delta,strict=True))]+=c*k
        table=new
    def passes(bands,m):
        for earlier,later in zip(bands,bands[1:]):
            if later&m and not earlier<=m:return False
        return True
    valid=sum(c for key,c in table.items() if all(passes(ordered[n],s) for n,s in zip(focus,key,strict=True)))
    other=prod(len(ls) for b,ls in choices.items() if b not in touch)
    check(sum(table.values())*other==prod(map(len,choices.values())),"pattern multiplication")
    return valid*other


def outside(model,state,additions):
    """Close up one ancestral chain. The minimal exterior is the propagated part."""
    need=state.lower[FOCUS]|additions
    marked=set()
    current=FOCUS
    while model.parent[current] is not None:
        current=model.parent[current]
        want=set(state.lower[current])|need
        prior=set()
        for _,band in model.targets[current].bands:
            if not want.isdisjoint(band): want.update(prior)
            prior.update(band)
        check(want<=state.upper[current] and admissible(model.targets[current],want),"no upper continuation")
        marked.update(current+"/"+b for b in want-state.lower[current])
        need=want
    return marked


def validate(folder):
    study=HERE.parents[1]
    u=Universe(study)
    names=["roots","cases","owners","projections","baseline","intersection","root_options"]
    verified(folder,*(k+".tsv.gz" for k in names))
    def rows(name):return read(folder/(name+".tsv.gz"))
    def fields(text):return set(text.split(",")) if text else set()
    root_info={}
    local={}
    panel_root={}
    cross={}
    counts=Counter()
    variable_roots={}
    for layer in LAYERS:
        whole,_=baseline(u,layer)
        frame=whole.frame
        paths=branches(frame)
        root=frame.targets[FOCUS]
        variable_roots[layer]=set(frame.choices[FOCUS])
        check(sum(bool(x) for _,x in root.bands)==1,"nontrivial root order")
        low_id,base,n=whole.members(FOCUS,root.low)
        check((low_id,len(base),n)==("tbg9001cf3c9c7a34b7321b",362,576),"changed G29 members")
        empty=frame.solve(())
        possible=outermost(frame,paths,empty)
        constraints={k:[frozenset(s) for _,s in frame.targets[k].bands if s] for k in paths if k!=FOCUS}
        ordered={k:v for k,v in constraints.items() if len(v)>1}
        unrestricted=prod(map(len,possible.values()))
        valid=pattern_count(paths,possible,ordered)
        full=1<<len(frame.choices[FOCUS])
        original,=[r for r in rows("baseline") if r["layer"]==layer]
        check(tuple(int(original[f]) for f in ("variables","root_blocks","root_sets","uncoupled","placements","all_layouts"))==(
                sum(len(frame.choices[k]) for k in paths if k!=FOCUS),len(root.high-root.low),full,unrestricted,valid,valid*full),"original slot count")
        policy="split_deferred" if layer=="working" else "split"
        admitted={}
        roots={}
        for p in PANELS:
            file=study/("g40/scores/blocks.tsv.gz" if p=="g40" else "g41/scores/"+p+".blocks.tsv.gz")
            requested=requests(file,layer,frame,{})["split"]
            hard=frame.solve(requested)
            check(bool(hard.conflicts)==(layer=="working"),"unexpected hard status")
            admitted[p]=requested-set().union(*hard.conflicts)
            state=frame.solve(admitted[p]) if hard.conflicts else hard
            check(state.lower[FOCUS]==root.low,"different root minimum")
            free=state.upper[FOCUS]-root.low
            options=outermost(frame,paths,state)
            layouts=prod(map(len,options.values()))
            check(pattern_count(paths,options,ordered)==layouts,"stage ordering reduces projected product")
            roots[p]={}
            for group in powerset(free):
                group_id,units,num=whole.members(FOCUS,root.low|group)
                key=layer,policy,group_id
                data=group,units-base,frozenset(x for k in units-base for x in u.records[k]),len(units),num
                check(root_info.setdefault(key,data)==data and group_id not in roots[p],"root identity collision")
                roots[p][group_id]=group
                region=layer,policy,p,group_id
                panel_root[region]=layouts,outside(frame,state,group)
                local[region]=options,group
            print(layer,p,len(roots[p]),flush=True)
        for panels in (*combinations(PANELS,2),PANELS):
            demands=set().union(*(admitted[p] for p in panels))
            shared=frame.solve(demands)
            check(not shared.conflicts and shared.lower[FOCUS]==root.low,"no full common assignment")
            exact_ids=set.intersection(*(set(roots[p]) for p in panels))
            allowed=shared.upper[FOCUS]-root.low
            check(len(exact_ids)==1<<len(allowed),"missing common root")
            for group_id in exact_ids:
                selected=[local[layer,policy,p,group_id] for p in panels]
                blocks=set.intersection(*(set(opts) for opts,g in selected))
                check(blocks==root.low and all(g==selected[0][1] and g<=allowed for opts,g in selected),"unmatched exterior")
                choices={b:frozenset.intersection(*(opts[b] for opts,g in selected)) for b in blocks}
                total=prod(map(len,choices.values()))
                check(total>0,"empty projected intersection")
                cross[layer,policy,",".join(panels),group_id]=total
    seen=set()
    for r in rows("baseline"):
        check(r["layer"] not in seen,"duplicate layer")
        seen.add(r["layer"])
    check(seen==set(LAYERS),"missing layer")
    for r in rows("root_options"):
        variable_roots[r["layer"]].remove(r["block"])
        check(r["owners"]==FOCUS and fields(r["units"])==set(u.blocks[r["block"]]),"mobile outside block")
        counts["root_options"]+=1
    check(not any(variable_roots.values()),"unaccounted root block")
    def key(r):return tuple(r[k] for k in ("layer","policy","panel","id"))
    for r in rows("roots"):
        k=r["layer"],r["policy"],r["id"]
        a,b,c,m,n=root_info.pop(k)
        check((a,b,c,m,n)==(fields(r["extra_blocks"]),fields(r["extra_units"]),fields(r["extra_records"]),int(r["units"]),int(r["records"])),"added members")
        ps=[p for p in PANELS if (k[0],k[1],p,k[2]) in local]
        check(",".join(ps)==r["panels"] and len(ps)==int(r["count"]),"panels by group")
        counts["roots"]+=1
    seen=set()
    for r in rows("owners"):
        k=key(r)
        options,added=local[k]
        b=r["block"]
        owners={FOCUS} if b in added else options[b]
        check((k,b) not in seen and fields(r["units"])==set(u.blocks[b]) and fields(r["owners"])==owners and
              int(r["n"])==len(owners) and int(r["core"])==int(b not in added),"different options")
        seen.add((k,b))
        counts["owners"]+=1
    check(len(seen)==sum(len(v)+len(added) for v,added in local.values()),"missing owner")
    for r in rows("cases"):
        n,extra=panel_root.pop(key(r))
        check(n==int(r["placements"]) and len(extra)==int(r["external_added"]) and fields(r["outside_in"])==extra,"case mismatch")
        counts["cases"]+=1
    for r in rows("projections"):
        choices,added=local.pop(key(r))
        n=prod(map(len,choices.values()))
        check(tuple(int(r[k]) for k in "placements projected extensions original lost shared added".split())==(n,n,1,n,0,n,0) and not r["changed"],"non-bijective")
        counts["projections"]+=1
    for r in rows("intersection"):
        n=cross.pop((r["layer"],r["policy"],r["panels"],r["id"]))
        check(tuple(int(r[k]) for k in "placements projected prior missing common_external".split())==(n,n,n,0,1),"joint restriction")
        counts["intersection"]+=1
    check(not (root_info or panel_root or local or cross),"missing rows")
    return counts


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--results",type=Path,default=HERE.parent/"results")
    print(validate(p.parse_args().results))
