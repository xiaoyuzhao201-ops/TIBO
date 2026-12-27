"""Partial identification across arbitrary positive study weights. See note 120."""
from collections import Counter,defaultdict
from itertools import combinations,product
from math import prod
from . import ensure,rows
from .insertion import packed,unpack
from .panels import PANELS


STUDIES=("chen","onekp","nuclear")
MODES=("compatible",*("drop_"+x for x in STUDIES))


def maximal(options):
    """Return inclusion-maximal feasible sets of studies with their witness positions."""
    ensure(options and all(options),"no placement options")
    retained={}
    for size in range(len(options),0,-1):
        for subset in combinations(range(len(options)),size):
            key=sum(1<<i for i in subset)
            if any(key&k==key for k in retained):
                continue
            hit=frozenset.intersection(*(frozenset(options[i]) for i in subset))
            if hit:
                retained[key]=hit
    return retained


def combine(families):
    """Take the union of all nondominated choices in every treatment profile."""
    ensure(families and all(families),"missing treatment")
    groups=Counter()
    inconsistent=0
    full=(1<<len(families))-1
    for options in product(*families):
        pieces=maximal(options)
        all_edges=frozenset().union(*pieces.values())
        ensure(len(all_edges)==sum(len(v) for v in pieces.values()),"nonmaximal intersection")
        groups[all_edges]+=1
        inconsistent+=int(full not in pieces)
    ensure(sum(groups.values())==prod(map(len,families)),"incomplete profile analysis")
    return frozenset().union(*groups),groups,inconsistent


def patterns(tree,world,registry,positions):
    """Read the one-to-many projected-edge restriction and the exact changes for every deletion."""
    by=defaultdict(lambda:defaultdict(set))
    for study in STUDIES:
        image=defaultdict(set)
        for i,(k,r) in enumerate(zip(tree.pre,rows(positions/(study+"-positions.tsv.gz")),strict=True),1):
            ensure(k==r["node"],"position order mismatch")
            image[int(r["edge"])].add(i)
        for key,(_,ref,*_) in PANELS.items():
            if ref!=study:
                continue
            for r in rows(positions/(key+".tsv")):
                unit=r["unit"]
                ensure(world.sample_map[ref][unit]==r["sample"] and r["panel"]==key,"wrong observation key")
                cases={r[x] for x in ("optima","normalized","even","odd")}
                changes=[part.partition("=")[2] for part in r["omissions"].split(";") if part]
                ensure(len(changes)==int(r["changed"]),"unaccounted leave-one result")
                for expr in cases|set(changes):
                    cells=unpack(expr,len(image))
                    ensure(cells and cells<=image.keys(),"missing projected position")
                    by[unit][study].add(frozenset().union(*(image[i] for i in cells)))
    ensure(by.keys()==set(world.queries),"wrong supplemental roster")
    for unit,previous in zip(world.queries,registry,strict=True):
        studies=by[unit]
        labels=[s for s in STUDIES if unit in world.sample_map[s]]
        ensure(previous["unit"]==unit and set(labels)==studies.keys(),"missing comparison")
        yield profile(unit,studies,unpack(previous["hull"],len(tree.pre)),STUDIES)


def profile(unit,studies,old,order):
    labels=[s for s in order if s in studies]
    ensure(len(labels)==len(studies),"source coverage")
    family=[sorted(studies[s],key=lambda x:sorted(x)) for s in labels]
    domain,outputs,conflicts=combine(family)
    ensure(domain and domain<=old==frozenset().union(*(v for g in family for v in g)),
           "envelope incompatible with original")
    if len(labels)==1:
        ensure(domain==old,"single source changed")
    controls={}
    for name in order:
        others=[allowed for source,allowed in zip(labels,family) if source!=name]
        controls["drop_"+name]=(combine(others)[0] if name in labels and others else domain)
    description={"unit":unit,"studies":",".join(labels),"original_n":len(old),"compatible_n":len(domain),
                 "profiles":sum(outputs.values()),"inconsistent":conflicts,"distinct":len(outputs),
                 "compatible":packed(domain)}
    for name in order:
        description["options_"+name]=";".join(packed(x) for x in sorted(studies.get(name,()),key=lambda x:sorted(x)))
    description["results"]=";".join(f"{n}={packed(x)}" for x,n in sorted(outputs.items(),key=lambda item:sorted(item[0])))
    return dict(**description,**{k:packed(v) for k,v in controls.items()}),dict(compatible=domain,**controls)
