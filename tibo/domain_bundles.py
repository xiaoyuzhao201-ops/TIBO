"""TEL certificates for edge sharing of independently screened supplemental clades."""
from collections import defaultdict
from .domain_science import path_ok,short,boundary_table,compare
from .locus_science import checked_paths
from .systematics import DATA,rows
from .systematics.tree import Index
from .systematics.extensions import anchor_map
from .systematics.bundles import (REGIMES,groups,options,intersections,pin,certificates,placements,
                                 conditions,dependence)
from .validate import require,read

ROLES={"wide":"bundled","guarded":"guarded","compatible":"combined"}


def declaration(o,idx,outputs,labels):
    require(all(k in o for k in ("coinsertions","conditioned","compatible",*ROLES.values())),
            "co-insertion requires screened groups, full sensitivity analysis and three results")
    original=idx[o["consensus"]]
    proof=o["coinsertions"]
    resources=[proof]
    for mode,role in ROLES.items():
        record=o[role]
        result=idx[record]
        branch=proof[mode]
        require(record not in outputs and record not in o["inputs"] and
                {o["consensus"],o["conditioned"],o["compatible"]}<=set(result.get("uses",())) and
                result["scope"]=="derived" and result["nodeCount"]>=original["nodeCount"] and
                all(original[k]==result[k] for k in ("sampleFile","sampleDigest","sampleCount")),
                "co-insertion must refine the same register exactly once")
        require([t["key"] for t in branch["trials"]]==labels,"co-insertion trial incomplete")
        resources.extend([branch,*branch["trials"]])
        outputs.add(record)
    require(all(path_ok(v["file"]) for r in resources for v in r["files"].values()),"unsafe placement path")


def match(path,records):
    for row,expected in zip(rows(path),records,strict=True):
        require(row=={k:str(x) for k,x in expected.items()},"different co-insertion certificate in "+path.name)


def experiment(o,world,base,mode,families,tree,prior,held):
    branch=o["coinsertions"][mode]
    resource=checked_paths(branch,base)
    common=set(families)
    staged=[]
    modes=["compatible",*("drop_"+short(r["study"]) for r in o["agreement"]["withdrawals"])]
    for variant,test,item in zip(o["variants"],o["agreement"]["trials"],branch["trials"],strict=True):
        paths=checked_paths(variant,base)
        profiles=checked_paths(test,base)["profiles"]
        proof=checked_paths(item,base)
        t=Index(rows(paths["tree"]))
        old=list(options(mode,world.queries,rows(paths["choices"]),rows(profiles),len(t.pre),modes))
        edges=intersections(families,old)
        common.intersection_update(k for k,v in edges.items() if v)
        staged.append((item["key"],paths["tree"],proof,old,edges))
    baseline=prior if prior is not None else []
    joint=[]
    for label,path,proof,old,edges in staged:
        t=Index(rows(path))
        keys=anchor_map(t,world.labels)
        assigned,owner,new=pin(families,common,edges,old)
        match(proof["groups"],certificates(families,edges,assigned))
        match(proof["units"],placements(world.queries,old,owner,new))
        if prior is None:
            baseline.append(boundary_table(t,keys,world,old,False))
        joint.append(boundary_table(t,keys,world,new,False))
    prep=compare(o,world,baseline,resource["baseline"],check_tree=False)
    results=compare(o,world,joint,resource["decisions"],tree=tree,other=common)
    require(held<=prep<=results and not results.intersection(common),"loss of prior groups in co-insertion")
    for k in common:
        group={world.queries[i] for i in families[k]}
        record=tree.records[k]
        require(set(tree.descendants(k))==group and record["endpoint"]=="P" and not record["anchor"] and
                record["units"]==str(len(group)) and record["occurrences"]==str(len(world.members(group))),
                "co-insertion changes a pure group")
    targets={}
    ids={q:i for i,q in enumerate(world.queries)}
    anchors={source:key for key,(source,_) in joint[0].items()}
    for k in results-prep:
        additions=sum(1<<ids[q] for q in tree.descendants(k) if q in ids)
        targets[k]=(anchors[tree.records[k]["anchor"]],additions)
    terms=defaultdict(dict)
    for (label,path,_,_,edges),before,after in zip(staged,baseline,joint,strict=True):
        t=Index(rows(path))
        for k,clauses in conditions(t,world.queries,families,edges,assigned,
                    {key:pair for key,(_,pair) in before.items()},
                    {key:pair for key,(_,pair) in after.items()},
                    {key:v for key,(v,_) in after.items()},targets):
            terms[k][label]=clauses
    match(resource["dependence"],dependence(terms))
    return {**dict.fromkeys(results,"anchored"),**dict.fromkeys(prep,"baseline"),**dict.fromkeys(common,"pure")}


def verify(o,world,base,cache,held,wide,compatible):
    families=groups(cache[o["conditioned"]][0],world.queries)
    priors=dict(wide=wide,guarded=None,compatible=compatible)
    result={mode:experiment(o,world,base,mode,families,cache[o[role]][0],priors[mode],held)
            for mode,role in ROLES.items()}
    resource=checked_paths(o["coinsertions"],base)
    match(resource["comparison"],(dict(id=k,screened=int(k in families),
           **{m:r.get(k,"absent") for m,r in result.items()}) for k in sorted(set(families).union(*result.values()))))


def declare(doc,name,genealogy,source,evidence,ev):
    from .inference_science import resource
    d=DATA/"bundled"/name
    info=read(d/"summary.json")
    o=doc["extensions"][-1]
    obs="ev.bundled"+name[1:]
    evidence(doc,obs,source,"data/bundled/"+name+" · tools/bundled_groups.py · tools/check_bundles.py",
           ("在每套骨架上检验既有纯补入组能否共边。分开记录共边和来源撤回的影响。",
            "Test common-edge feasibility on each backbone. Distinguish consequences of co-insertion and ballot withdrawal."),
           extraction="programmatic")
    proof=dict(criterion="common_edge_in_every_optimum",withdrawals="independent_union",
               files=dict(comparison=resource(d/"comparison.tsv.gz")))
    labels=dict(wide=("宽范围","Hull"),guarded=("各单位独立撤回来源","Independent source withdrawal"),
                compatible=("研究间相容","Maximal study support"))
    for mode,role in ROLES.items():
        folder=d/mode
        choices=info["modes"][mode]
        feature="gen."+role+name[1:]
        zh,en=labels[mode]
        count=choices["possible"]
        genealogy(feature,folder,(name.upper()+" "+zh+"共边组",en+" and co-insertion on "+name.upper()),
            [o["consensus"],o["conditioned"],o["compatible"]],[obs,ev],
            (f"假定 {count:,} 个纯补入组共同成立，最外层组共边接入。只保证给定条件下可同时实现。",
             f"Assume {count:,} supplemental clades. Each outermost clade is inserted on a common edge. Conditional only."))
        proof[mode]=dict(trials=[dict(key=v["label"],files={k:resource(folder/(v["label"]+"-"+k+".tsv.gz"))
            for k in ("groups","units")}) for v in choices["fits"]],
            files={k:resource(folder/(k+".tsv.gz")) for k in ("baseline","decisions","dependence")})
        o[role]=feature
    o["coinsertions"]=proof
    o["evidence"].append(obs)
