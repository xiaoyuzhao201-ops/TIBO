"""Rebuild the conditional transition sets from linked matrices and observed profile constraints."""
from collections import defaultdict,Counter
from itertools import combinations,product
from .fieldwork import COLUMNS,SCOPES
from .joint import frontiers,classes
from .marine import FORMS,Histories,kinds,binary_regimes
from .locus_science import checked_paths
from .systematics import check_file,rows
from .systematics.common import Profile,strict,mapped
from .systematics.tree import Index
from .systematics.joint_review import CASES,OLD,TRIALS
from .validate import require,read


def records(path):
    result=defaultdict(list)
    for r in rows(path):
        result[r["study"]].append(dict(id=r["id"],parent=r["parent"],sample=r["unit"]))
    return {k:Index(v) for k,v in result.items()}


def check_tree(t,ref):
    shared={v:v for v in ref.tips}
    require(t.leaf.keys()==shared.keys() and t.projected_splits(shared).keys()==ref.projected_splits(shared).keys(),
            "conditional restriction drift")


def decode(roster,material,origins,study):
    """Independent life-form crosswalk. A disagreement remains uncoded."""
    for field,scope in product(("author_form",*COLUMNS),SCOPES):
        assigned=defaultdict(dict)
        for m,source in origins.items():
            if study and source!=study:
                continue
            r=material[m]
            if "screened" in scope and r["possible_issues"] or "direct" in scope and r["material_direct"]!="1":
                continue
            v=r[field]
            if field=="author_form":
                if v not in FORMS:
                    continue
                state=FORMS.index(v)
            else:
                if not v:
                    continue
                state=int(v)
                require(state in (0,1),"invalid binary coding")
            assigned[roster[m]][m]=state
        for unit,obs in sorted(assigned.items()):
            values=[obs[k] for k in sorted(obs)]
            state=str(values[0]) if len(set(values))==1 else ""
            require(state or field=="author_form","conflicting binary coding")
            yield dict(field=field,scope=scope,unit=unit,state=state,records=",".join(sorted(obs)),
                       values=",".join(map(str,values)))


def pairs(seq):
    return " ".join(f"{i}/{j}" for i,j in seq)


def states(seq):
    return ",".join(map(str,seq))


def key(**items):
    return tuple(sorted((f,str(x)) for f,x in items.items()))


def binary(spec,witness,codes):
    scores=set()
    regimes=set()
    for field,scope in product(COLUMNS,SCOPES):
        data=codes[field,scope]
        results=frontiers(spec,data)
        example=frontiers(witness,data) if witness else None
        for root in (0,1,None):
            trial=dict(field=field,scope=scope,units=len(spec.leaves),coded=len(data),
                       positive=sum(data.values()),root=root if root is not None else "free",profiles=len(results))
            for kind,lo,hi,options in binary_regimes(results,root):
                for roots,counts in options:
                    regimes.add(key(**trial,kind=kind,lower=lo,upper=hi,roots=states(roots),pairs=pairs(counts)))
            for gain,loss in ((1,1),(1,2),(2,1)):
                solutions=classes(results,root,gain,loss)
                known=classes(example,root,gain,loss) if example else []
                require(set(known)<=set(solutions),"binary witness not displayed")
                for score,roots,counts in solutions:
                    scores.add(key(**trial,minimum=score,gain=gain,loss=loss,roots=states(roots),pairs=pairs(counts),
                                   on_witness=int((score,roots,counts) in known) if known else ""))
    return scores,regimes


def four(spec,witness,codes):
    result=set()
    solver=Histories(spec)
    other=Histories(witness) if witness else None
    for scope,ordered in product(SCOPES,(False,True)):
        data=codes["author_form",scope]
        signatures=solver.solve(data,ordered)
        witness_set=other.solve(data,ordered) if other else None
        for root in (None,0,1):
            known=kinds(witness_set,root) if other else []
            options=kinds(signatures,root)
            require(set(known)<=set(options),"four-state witness not displayed")
            for j,trial in enumerate(options,1):
                score,by_root=trial
                for state,paths in by_root:
                    for a,b,c,d in paths:
                        result.add(key(scope=scope,units=len(spec.leaves),coded=len(data),costs="ordered" if ordered else "equal",
                            start="free" if root is None else FORMS[root],profiles=len(signatures),spectrum=j,minimum=score,
                            root=FORMS[state],from_terrestrial=a,from_emergent=b,from_submersed=c,entries=a+b+c,exits=d,
                            on_witness=int(trial in known) if known else ""))
    return result


def certified(trial,profile,states0,files):
    """Check both directions of the single-gain argument without using gain costs."""
    label=trial["key"]
    pos={x for x,s in states0.items() if s==1}
    neg=states0.keys()-pos
    require(len(pos)==trial["positive"] and len(states0)==trial["coded"],"wrong observation count")
    chosen=set()
    apart=set()
    for v in rows(files["certificate"]):
        if v["trial"]!=label:
            continue
        t=profile.trees[v["tree"]]
        a,b,c=(v[s] for s in "abc")
        require(len({a,b,c})==3 and a in neg and b in pos and t.mrca((a,b))!=t.mrca((a,b,c)),
                "invalid separation triple")
        if v["kind"]=="inside":
            require(c in pos and a not in chosen,"invalid enclosure")
            chosen.add(a)
        else:
            require(v["kind"]=="separated" and c in neg and frozenset([a,c]) not in apart,"invalid loss separation")
            apart.add(frozenset([a,c]))
    n=len(chosen)
    require(n==trial["singleEntryExits"] and apart==set(map(frozenset,combinations(chosen,2))),"unproven pair separation")
    kernel,_,_=strict(profile,Index(profile.build()))
    top=kernel.mrca(pos)
    require(top!=kernel.root,"no incoming edge for a single entry")
    covered=set()
    arms=set()
    for r in rows(files["offshoots"]):
        if r["trial"]!=label:
            continue
        edge=r["branch"]
        members=set(kernel.descendants(edge))
        observed=members&neg
        require(r["mrca"]==top and sorted(members)==r["members"].split(",") and members.isdisjoint(pos) and
                not pos.isdisjoint(kernel.descendants(kernel.parent[edge])) and covered.isdisjoint(members)
                and sorted(observed)==r["negative"].split(",") and len(observed)==int(r["negative_count"])
                and members&chosen=={r["selected"]},"invalid protected offshoot")
        covered.update(members)
        arms.add(edge)
    require(len(arms)==n and covered&neg==set(kernel.descendants(top))&neg,"incomplete one-entry construction")
    record,=[r for r in rows(files["single"]) if r["trial"]==label]
    require(int(record["positive"])==len(pos) and int(record["negative"])==len(neg)
            and record["positive_mrca"]==top and record["lower"]==record["kernel_upper"]==record["example"]==str(n),
            "single-entry bound inconsistent")


def verify_case(v,base,origin,witness,roster,material,origins,study,attachments):
    p=checked_paths(v,base)
    source=records(p["profile"])
    require(source.keys()==origin.keys(),"wrong set of projected studies")
    for s,t in source.items():
        check_tree(t,origin[s])
    profile=Profile(source)
    if witness:
        profile.verify(witness)
    summary=read(p["summary"])
    require(summary["trial"]==v["key"] and summary["scope"]==v["kind"] and
            v["size"]==summary["units"]==len(profile.leaves),"wrong internal history trial")
    codes=defaultdict(dict)
    for actual,reference in zip(rows(p["coding"]),decode(roster,material,origins,study),strict=True):
        require(reference==actual and reference["unit"] in profile.leaves,"incorrect coding crosswalk")
        if reference["state"]:
            codes[actual["field"],actual["scope"]][actual["unit"]]=int(actual["state"])
    certified(v,profile,codes["marine","all"],attachments)
    example=Profile({"witness":witness}) if witness else None
    counts,regimes=binary(profile,example,codes)
    for name,expected in (("binary",counts),("ratios",regimes),("four",four(profile,example,codes))):
        require(Counter(key(**r) for r in rows(p[name]))==Counter(expected),"wrong "+name+" transition set")
    if "masked" in p:
        mask=list(rows(p["masked"]))
        data=codes["marine","all"]
        require({r["unit"]:int(r["state"]) for r in mask}==data and len(mask)==len(data)
                and sum(int(r["changed"]) for r in mask)==summary["sensitive"],"wrong coding deletion inventory")


def checked(obj,base,field="file",digest="digest"):
    path=(base/obj[field]).resolve()
    require(path.is_relative_to(base) and path.is_file() and check_file(path)==obj[digest],"changed transition source")
    return path


def audit(s,idx,cache,base,small):
    files=checked_paths(s,base)
    claim=idx[s["extent"]]
    group=s["group"]
    units=set(cache[claim["consensus"]][0].descendants(group))
    reg=checked(claim,base,"registryFile","registryDigest")
    models={idx[k]["genealogy"]:{x["sample"]:x for x in rows(checked(idx[k],base))} for k in s["matrices"]}
    origins={}
    roster={}
    material={}
    sample={}
    control="gen.chen"
    for r in rows(reg):
        gene,u,m=r["genealogy"],r["unit"],r["record"]
        if u not in units or gene not in models:
            continue
        material[m]=models[gene].pop(r["sample"])
        roster[m]=u
        origins[m]=gene
        if gene==control:
            sample[r["sample"]]=u
    require(not any(models.values()) and len(set(sample.values()))==len(sample),"incomplete life-form matrices")
    templates=defaultdict(lambda:defaultdict(list))
    for r in rows(checked(idx[s["control"]],base)):
        if r["mode"] in OLD:
            templates[r["mode"]][r["genealogy"]].append(r)
    for v in s["trials"]:
        name=v["key"]
        if name in CASES:
            src,witness=small[name][group]
        elif name in OLD:
            src={k:Index(items) for k,items in templates[name].items()}
            witness=None
        else:
            witness=mapped(cache[control][0],sample)
            src={"chen":witness}
        verify_case(v,base,src,witness,roster,material,origins,control if name=="chen" else None,files)
