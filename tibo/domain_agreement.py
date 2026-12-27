"""Checks for maximal support across studies. This view can never replace universal claims."""
from .domain_science import path_ok,short,boundary_table,compare
from .locus_science import checked_paths
from .systematics import DATA,rows
from .systematics.compatibility import profile
from .validate import require,read


def declaration(o,idx,outputs,labels):
    proof=o["agreement"]
    record=o["compatible"]
    result=idx[record]
    original=idx[o["consensus"]]
    sources=[r["study"] for r in proof["withdrawals"]]
    require(record not in outputs and record not in o["inputs"]
            and result["scope"]=="derived" and o["consensus"] in result.get("uses",())
            and all(result[k]==original[k] for k in ("sampleFile","sampleCount","sampleDigest"))
            and result["nodeCount"]>=original["nodeCount"] and "artifacts" in o["files"],
            "agreement result must refine the universal tree over the same material register")
    require([t["key"] for t in proof["trials"]]==labels and
            set(sources)==set(o["inputs"])-{o["reference"]} and
            len(set(map(short,sources)))==len(sources),
            "incomplete agreement analysis or ambiguous study identifiers")
    for r in [proof,*proof["withdrawals"],*proof["trials"]]:
        require(all(path_ok(f["file"]) for f in r["files"].values()),"unsafe agreement resource")


def audit(o,world,base,tree,keys,cases,ballots,tested):
    proof=o["agreement"]
    order=[short(f["study"]) for f in proof["withdrawals"]]
    files=checked_paths(proof["trials"][len(tested["compatible"])],base)
    options={"compatible":[],**{"drop_"+k:[] for k in order}}
    require(ballots.keys()==set(world.queries),"missing treatment ballot")
    for u,hull,r in zip(world.queries,cases,rows(files["profiles"]),strict=True):
        expected,positions=profile(u,ballots.pop(u),hull,order)
        require(r=={k:str(v) for k,v in expected.items()},"incomplete or incorrect treatment profile")
        for key,values in options.items():
            values.append(positions[key])
    for name,values in options.items():
        proof_rows=rows(files["bounds"]) if name=="compatible" else None
        tested[name].append(boundary_table(tree,keys,world,values,False,proof_rows))


def verify(o,world,base,tested,held,tree):
    proof=o["agreement"]
    files=checked_paths(proof,base)
    tables={"compatible":files["decisions"]}
    for scenario in proof["withdrawals"]:
        tables["drop_"+short(scenario["study"])]=checked_paths(scenario,base)["decisions"]
    common=None
    results={}
    for mode,data in tables.items():
        selected=compare(o,world,tested[mode],data,check_tree=mode=="compatible",tree=tree)
        if mode=="compatible":
            require(held<=selected and all(set(tree.descendants(k))==set(world.world.descendants(k))
                    for k in held),"a universal group changed")
        common=selected if common is None else common&selected
        results[mode]={r["id"]:r["decision"] for r in rows(data)}
    ids=set.union(*(set(d) for d in results.values()))
    for k,r in zip(sorted(ids),rows(files["stability"]),strict=True):
        expected=dict(id=k,strict=str(int(k in held)),all_modes=str(int(k in common)),
                      **{mode:table.get(k,"absent") for mode,table in results.items()})
        require(r==expected,"incorrect sensitivity to source withdrawal")


def declare(doc,name,genealogy,source,evidence,ev):
    from .inference_science import resource
    from .systematics.compatibility import STUDIES
    d=DATA/"compatible"/name
    info=read(d/"summary.json")
    o=doc["extensions"][-1]
    alt="gen.compatible"+name[1:]
    obs="ev.compatible"+name[1:]
    evidence(doc,obs,source,"data/compatible/"+name+" · tools/compatible_groups.py · tools/check_compatibility.py",
        (f"保留每种处理中各研究支持集合不被严格支配的位置。比基线多 {info['additional']:,} 组，"
         f"其中 {info['new_in_all']:,} 组也出现在每种撤去单一补位来源的检验中。",
         f"Keep nondominated support profiles under every treatment combination. "
         f"{info['additional']:,} groups beyond the envelope, {info['new_in_all']:,} of them also "
         "seen after each single-study ballot withdrawal."),extraction="programmatic")
    genealogy(alt,d,(f"{name.upper()} 研究间相容位置下的分组",
        f"Maximal-support placements on {name.upper()}"),[o["consensus"]],[obs,ev],
        ("收窄允许范围后的条件结果。未判断研究优劣，不能代替原宽范围树。",
         "Conditional on a more restrictive placement set. No ranking of studies. Keep the original tree."))
    o["compatible"]=alt
    o["evidence"].append(obs)
    o["agreement"]=dict(criterion="maximal_support_per_profile",sensitivity="omit_one_if_other_observed",
        trials=[dict(key=f["label"],files={k:resource(d/(f["label"]+"-"+k+".tsv.gz")) for k in ("profiles","bounds")})
                for f in info["fits"]],
        withdrawals=[dict(study="gen."+s,files=dict(decisions=resource(d/("drop_"+s+"-decisions.tsv.gz"))))
                     for s in STUDIES],
        files=dict(decisions=resource(d/"compatible-decisions.tsv.gz"),stability=resource(d/"sensitivity.tsv.gz")))
