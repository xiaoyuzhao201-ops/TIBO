"""Full domains for each non-anchor unit, linked by immutable register IDs."""
from collections import defaultdict,Counter
from . import DATA,check_file,rows,ensure
from .panels import PANELS,path
from ..validate import read

ROSTER=DATA/"extent/roster.tsv.gz"
UNITS=DATA/"extent/units.tsv.gz"
PRIMARY=("z24","onekp","chen")
TESTS=("optima","normalized","even","odd","union")
SETS=("optima","normalized","even","odd","union","intersection","normalized_bound")


def unpack(text,maximum=None):
    """Parse a non-overlapping, increasing sequence of 1-based integer ranges."""
    result=set()
    last=0
    for part in text.split(",") if text else ():
        a,sep,b=part.partition("-")
        i=int(a)
        j=int(b) if sep else i
        ensure(last<i<=j and (maximum is None or j<=maximum),"invalid or overlapping position range")
        result.update(range(i,j+1))
        last=j
    return result


def packed(seq):
    ranges=[]
    for i in sorted(seq):
        ensure(i>=1,"edge positions start at one")
        if ranges and i==ranges[-1][1]+1:
            ranges[-1][1]=i
        else:
            ranges.append([i,i])
    return ",".join(str(i) if i==j else f"{i}-{j}" for i,j in ranges)


def register(extent=None):
    base=extent or UNITS.parent
    units={r["sample"]:r for r in rows(base/"units.tsv.gz")}
    records={r["record"]:r for r in rows(base/"roster.tsv.gz")}
    n_units=22729
    if extent:
        from .compare import signature
        n_units=read(base/"summary.json")["units"]
        ensure(all(k=="tbu"+signature(r["materials"].split(",")) for k,r in units.items()),
               "unit composition changed")
        ensure(sum(r["materials"].count(",")+1 for r in units.values())==len(records),
               "duplicate record membership")
    expected={m:u for u,r in units.items() for m in r["materials"].split(",")}
    ensure(len(units)==n_units and len(records)==30770 and expected=={m:r["unit"] for m,r in records.items()},
           "material register changed")
    for r in records.values():
        ensure(units[r["unit"]][r["genealogy"].removeprefix("gen.")]==r["sample"],"inconsistent unit ID")
    return units,records


def diagnostics(r,genes,edges,*,ballot=None):
    sets={field:unpack(r[field],len(edges)) for field in SETS}
    origin=sets["optima"]
    ensure(all(s<=edges.keys() for s in sets.values()) and all(sets[k] for k in TESTS[:4]) and
           sets["normalized"]<=sets["normalized_bound"],"invalid best or normalized positions")
    valid=int(r["valid"])
    varied={}
    if r["omissions"]:
        for item in r["omissions"].split(";"):
            gene,_,x=item.partition("=")
            options=unpack(x,len(edges))
            ensure(gene in genes and gene not in varied and options and options<=edges.keys() and options!=origin,
                   "invalid leave-one-locus choices")
            varied[gene]=options
    ensure(0<=int(r["varying"])<=valid<=int(r["present"])<=len(genes) and
           int(r["changed"])==len(varied)<=valid and
           int(r["disjoint"])==sum(v.isdisjoint(origin) for v in varied.values()),"wrong observation counts")
    deletion=[*varied.values()]+([origin] if valid>len(varied) else [])
    ensure(sets["union"]==set().union(*deletion) and
           sets["intersection"]==(set.intersection(*deletion) if deletion else set()),"wrong deletion envelope")
    result={}
    for field,small in sets.items():
        expanded=set().union(*(edges[k] for k in small))
        ensure(len(small)==int(r[field+"_edges"]) and len(expanded)==int(r[field+"_positions"]),
               "wrong inverse image size")
        result[field]=expanded
    if ballot is not None:
        ballot.update(frozenset(result[k]) for k in TESTS[:-1])
        ballot.update(frozenset().union(*(edges[k] for k in opts)) for opts in varied.values())
    return result


def choices(folder,t,base_digest,units,records,roster_path=ROSTER):
    """Coordinates are 1-based preorder positions, including the stem of the anchor crown."""
    ntips=set(t.leaf)
    ensure(ntips=={r["kew4"] for r in units.values() if r["kew4"]},"unexpected anchor leaf roster")
    queries={u:v for u,v in sorted(units.items()) if not v["kew4"]}
    by=defaultdict(dict)
    expected={key:set(r["materials"].split(",")) for key,r in queries.items()}
    for ref in ("chen","onekp","nuclear"):
        edges=defaultdict(set)
        for i,(node,r) in enumerate(zip(t.pre,rows(folder/(ref+"-positions.tsv.gz")),strict=True),1):
            ensure(r["node"]==node,"edge map is not in tree order")
            edges[int(r["edge"])].add(i)
        branches=list(rows(folder/(ref+"-tree.tsv")))
        ensure(len(edges)==len(branches) and set(edges)==set(range(1,len(edges)+1)),"uncovered projected arc")
        for i,r in enumerate(branches,1):
            ensure(int(r["edge"])==i and any(t.pre[j-1]==r["node"] for j in edges[i]),"lost projected root")
        reg=folder/(ref+"-registry.tsv")
        roster=list(rows(reg))
        extra={r["record"] for r in roster if r["query"]}
        for r in roster:
            x=records[r["record"]]
            ensure(x["sample"]==r["sample"] and x["genealogy"]=="gen."+ref and x["unit"]==r["unit"] and
                   units[x["unit"]]["kew4"]==r["anchor"] and bool(r["anchor"])!=bool(r["query"]),
                   "wrong identity or anchor match")
        total=0
        for panel,(_,study,n,ext,nloci) in PANELS.items():
            if study!=ref:
                continue
            total+=1
            info=read(folder/(panel+".json"))
            ensure(info["input"]==check_file(path(panel)/"topologies.tsv.gz") and
                   info["reference_tree"]==base_digest and info["materials"]==check_file(roster_path) and
                   info["membership"]==check_file(reg) and info["positions"]==len(t.pre) and
                   info["projected"]==len(edges)==2*info["shared"]-1 and info["queries"]==len(extra)
                   and len(roster)==n and info["panel"]==panel,"mismatched panel inputs")
            genes={r["locus"] for r in rows(path(panel)/"manifest.tsv")}
            ensure(len(genes)==nloci,"wrong treatment length")
            seen=set()
            for r in rows(folder/(panel+".tsv")):
                unit=r["unit"]
                key=r["record"]
                ensure(key in extra and key in expected[unit] and key not in seen and r["panel"]==panel and
                       r["sample"]==queries[unit][ref] and panel not in by[unit],"invalid supplementary terminal")
                seen.add(key)
                by[unit][panel]=diagnostics(r,genes,edges)
            ensure(seen==extra,"missing insertion row")
        ensure(total==dict(chen=2,onekp=2,nuclear=4)[ref],"missing treatment")
    ensure(queries.keys()==by.keys(),"incomplete unit coverage")
    for unit,row in queries.items():
        sources=by.pop(unit)
        all_panels=[k for k,(_,ref,*_) in PANELS.items() if row[ref]]
        main=[k for k in PRIMARY if k in all_panels]
        ensure(main and set(all_panels)==sources.keys() and len(main)==len(expected[unit]),"missing comparison")
        bests=[sources[k]["optima"] for k in main]
        expanded=[sources[k][field] for k in all_panels for field in TESTS]
        intersections=[sources[k][field] for k in all_panels for field in (*TESTS[:-1],"intersection")]
        hull=set.union(*expanded)
        primary=set.union(*bests)
        shared=set.intersection(*bests)
        core=set.intersection(*intersections)
        all_fits=set.union(*(sources[k]["optima"] for k in all_panels))
        ensure(core<=shared<=primary<=all_fits<=hull,"invalid combination of placement domains")
        yield unit,main,all_panels,dict(primary=primary,shared=shared,all_fits=all_fits,core=core,hull=hull)


def describe(unit,main,panels,sets,tree):
    only=tree.pre[next(iter(sets["hull"]))-1] if len(sets["hull"])==1 else ""
    row=dict(unit=unit,studies=",".join(main),panels=",".join(panels),fixed_position=only)
    for k,v in sets.items():
        row[k+"_n"]=len(v)
        row[k]=packed(v)
    return row


def coverage(table):
    return dict(units=len(table),observations=sum(r["studies"].count(",")+1 for r in table),
        primary_unique=sum(r["primary_n"]==1 for r in table),
        disagree_primary=sum(r["shared_n"]==0 for r in table),
        common_to_all=sum(r["core_n"]>0 for r in table),
        unique_common_to_all=sum(r["core_n"]==1 for r in table),
        fixed=sum(r["hull_n"]==1 for r in table),
        widen_processing=sum(r["all_fits_n"]>r["primary_n"] for r in table),
        widen_perturbations=sum(r["hull_n"]>r["all_fits_n"] for r in table),
        total_positions=sum(r["hull_n"] for r in table),largest_range=max(r["hull_n"] for r in table))


def collapse(t,anchors):
    """Every original insertion position has exactly one restricted position.

    Arc above a region containing no observed anchor: climb to the first
    ancestor with an observed anchor. If a node has only one marked child
    its arc and the child's arc are indistinguishable on restriction.
    """
    projected={}
    for v in reversed(t.pre):
        children=t.children[v]
        if not children:
            if t.records[v]["sample"] in anchors:
                projected[v]=v
        else:
            ensure(len(children)==2,"expected a binary fitted tree")
            active=[projected[x] for x in children if x in projected]
            if active:
                projected[v]=v if len(active)==2 else active[0]
    keys=[v for v in t.pre if projected.get(v)==v]
    number={k:j for j,k in enumerate(keys,1)}
    ensure(len(keys)==2*len(anchors)-1,"lost anchoring materials")
    upper={}
    order={}
    for v in t.pre:
        p=t.parent[v]
        if v in number:
            upper[v]=number[v]
            sample=t.records[v]["sample"]
            if sample:
                order[sample]=len(order)+1
        else:
            upper[v]=upper.get(p,0)
            if v not in projected:
                projected[v]=projected[p]
    ensure(set(order)==anchors,"lost anchor terminals")
    image={v:number[projected[v]] for v in t.pre}
    projected_rows=[dict(edge=number[k],parent=upper.get(t.parent[k],0),tip=order.get(t.records[k]["sample"],0),
                         node=k,sample=t.records[k]["sample"]) for k in keys]
    ensure(sum(r["parent"]==0 for r in projected_rows)==1,"collapsed reference root")
    return order,projected_rows,image
