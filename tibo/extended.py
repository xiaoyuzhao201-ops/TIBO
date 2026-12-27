"""TEL 0.2–0.8 constraints independent of serialized object order."""
from collections import defaultdict
from math import fsum, isclose
from pathlib import PurePosixPath
from .validate import require, dag
from .graph import Tree
from .ancestry import posterior, sankoff, tree_inputs, origins

SUBJECTS="nodes taxa organisms populations lineages"
TARGETS={
    "events":{"organisms":"organisms","lineage":"lineages","source":"sources"},
    "organisms":{"taxon":"taxa","references":"references"},
    "populations":{"taxon":"taxa","members":"organisms"},
    "observations":{"trait":"traits","material":"organisms populations"},
    "states":{"trait":"traits","subject":SUBJECTS,"observations":"observations","reconstruction":"reconstructions"},
    "homologies":{"from":"references","to":"references"},
    "lineages":{"taxa":"taxa","node":"nodes","genealogy":"genealogies"},
    "genealogies":{"uses":"genealogies","restrictionOf":"genealogies"},
    "ensembles":{"reference":"genealogies","contractionOf":"ensembles","recountOf":"ensembles","inducedFrom":"ensembles","selectedFrom":"ensembles"},
    "inferences":{"ensemble":"ensembles","screened":"genealogies","comparisons":"genealogies"},
    "extensions":{"reference":"genealogies","inputs":"genealogies","focal":"genealogies","anchor":"genealogies",
                  "consensus":"genealogies","conditioned":"genealogies","compatible":"genealogies","bundled":"genealogies","guarded":"genealogies",
                  "combined":"genealogies","fit":"inferences",
                  "panels":"ensembles","primary":"ensembles"},
    "assemblies":{"domains":"extensions","reference":"genealogies","panels":"ensembles","consensus":"genealogies"},
    "spectra":{"assembly":"assemblies","extent":"extents","control":"reconstructions","matrices":"matrices","traits":"traits"},
    "extents":{"reference":"genealogies","inputs":"genealogies","focal":"genealogies","consensus":"genealogies"},
    "structures":{"references":"references","observations":"observations","nestedIn":"structures","events":"events"},
    "temporal":{"subject":"nodes lineages events placements states"},
    "projections":{"event":"events","lineage":"lineages"},
    "metrics":{"ensemble":"ensembles","target":"trees nodes events placements observations changes relations states structures "
                        "hypotheses projections lineages reticulations reconstructions temporal"},
    "matrices":{"genealogy":"genealogies","sourceMatrix":"matrices","traits":"traits"},
    "reconstructions":{"tree":"trees","matrix":"matrices","matrices":"matrices","extent":"extents","trait":"traits","observations":"observations"},
    "hypotheses":{"targets":"events placements trees nodes reticulations structures projections states "
                            "genealogies lineages observations relations reconstructions",
                  "alternatives":"hypotheses","contrary":"evidence"}
}


def run_model(doc, model, base=None):
    """Execute an explicitly specified, conditional finite-state analysis."""
    idx = {r["id"]:r for name in ("traits","observations","reconstructions") for r in doc[name]}
    require(model in {r["id"] for r in doc["reconstructions"]},"unknown model")
    m=idx[model]
    if m["method"]=="joint_binary":
        from . import ROOT
        from .research import linked
        from .joint_resources import Joint
        root=base or ROOT
        return Joint(m,doc,*linked(doc,root),root).compute(m)
    if "matrix" in m:
        from . import ROOT
        from .research import linked
        from .fieldwork import execute
        _,tables=linked(doc,base or ROOT)
        return execute(m,tables[m["matrix"]])
    trait=idx[m["trait"]]
    tree=Tree(doc,m["tree"])
    children,root=tree_inputs(doc,m["tree"])
    domain=set(trait["domain"])
    states=m["states"]
    code=m["code"]
    require(set(code)<=domain and all(set(s)<=set(states) for s in code.values()),"model coding outside domain")
    for missing in trait.get("missing",[]):
        require(missing not in code or set(code[missing])==set(states),"missing observation given a state")
    observed={}
    for oid in m["observations"]:
        o=idx[oid]
        require(o["trait"]==m["trait"] and o["taxon"] in tree.tips and o["value"] in code,
                "incompatible model observation")
        require("material" not in o,"a single material cannot be promoted to a species-wide measurement")
        tip=tree.tips[o["taxon"]]
        values=code[o["value"]]
        require(set(observed.setdefault(tip,values))==set(values),"conflicting tip encodings")
    if m["method"]=="sankoff":
        require("costs" in m and not {"prior","transitions"} & m.keys(),"cost model specification")
        if "root" in m:
            require(root not in observed,"root observation and root constraint coincide")
            observed[root]=m["root"]
        result=sankoff(children,root,observed,states,m["costs"])
        result["origins"]={str(s):origins(result,s) for s in states}
    else:
        require({"prior","transitions"}<=m.keys() and not {"costs","root"} & m.keys(),"probability model specification")
        result=posterior(children,root,observed,states,m["prior"],m["transitions"])
    return {"model":model,"method":m["method"],"states":states,"root":root,
            "observed_tips":sorted(k for k in observed if k!=root),**result}


def unit_sum(seq):
    return isclose(fsum(seq),1,rel_tol=0,abs_tol=1e-10)


def state_check(state,domain=None):
    kind=state["type"]
    if kind=="interval":
        require(state["min"]<=state["max"],"state interval order")
    if kind=="distribution":
        require(unit_sum(state["weights"].values()),"state weights")
    if domain is not None:
        values=([state["value"]] if kind=="literal" else state["weights"] if kind=="distribution"
                else state["values"] if kind=="candidates" else [])
        require(set(values)<=domain and kind not in ("interval","partial"),"state outside finite domain")


def check(doc,idx,kinds,trees):
    for pop in doc["populations"]:
        require(all(idx[o]["taxon"]==pop["taxon"] for o in pop.get("members",())),"mixed population taxa")
    for trait in doc["traits"]:
        require(set(trait.get("missing",()))<=set(trait["domain"]),"unknown missing-value code")
    for obs in doc["observations"]:
        trait=idx[obs["trait"]]
        require(obs["value"] in trait["domain"],"observation outside trait domain")
        if "sampled" in obs:
            raw=obs["sampled"]
            values=raw["fractions"]
            require("material" in obs and unit_sum(values.values()) and
                    set(values)<=set(trait["domain"])-set(trait.get("missing",())) and
                    values.get(obs["value"],-1)==max(values.values()),"invalid observed proportions")
            if raw["precision"]=="exact":
                require(all(abs(x*raw["count"]-round(x*raw["count"]))<1e-9 for x in values.values()),
                        "exact proportions incompatible with total")
        if "material" in obs:
            require(idx[obs["material"]]["taxon"]==obs["taxon"],"material/taxon disagreement")
    from .evidence_table import declarations
    declarations(doc,idx)
    for e in doc["events"]:
        if "organisms" in e:
            require({idx[x]["taxon"] for x in e["organisms"]}==set(e["taxa"]),"event material scope")
            require(all(idx[o].get("material") in e["organisms"] for o in e.get("observations",())),
                    "event evidence outside named material")
            require(not any(p["event"]==e["id"] for p in doc["placements"]+doc["projections"]),
                    "an individual occurrence cannot be placed on a taxon branch")
    for m in doc["homologies"]:
        a,b=idx[m["from"]],idx[m["to"]]
        require(a["length"] is not None and b["length"] is not None,"unresolved homology reference")
        require(a["id"]!=b["id"] and a["alphabet"]==b["alphabet"],"incompatible references")
        require(m["sourceStart"]<m["sourceEnd"]<=a["length"] and m["targetStart"]<m["targetEnd"]<=b["length"],
                "homology outside reference")
        if m["mode"]=="exact":
            require(m["sourceEnd"]-m["sourceStart"]==m["targetEnd"]-m["targetStart"],"unequal exact spans")
    for s in doc["structures"]:
        for k in ("stateBefore","stateAfter"):
            state_check(s[k])
        if s["meaning"]=="observed":
            require(s["direction"]!="polarized","an observed contrast is not a polarized occurrence")
        if "reportedPoint" in s:
            p=s["reportedPoint"]
            bound=idx[p["reference"]]["length"]
            require(p["reference"] in s["references"] and (bound is None or p["position"]<=bound)
                    and (p["origin"]!="one" or p["position"]>=1),"reported point inconsistent")
        if s["kind"]=="substitution":
            require(s["size"]["unit"]=="bp" and
                    all(s[k]["type"]!="literal" or len(s[k]["value"])==s["size"]["value"]
                        for k in ("stateBefore","stateAfter")),"reported substitution width")
        for j in s.get("junctions",()):
            require(("minimum" in j)==("maximum" in j) and j.get("minimum",0)<=j.get("maximum",0),
                    "incomplete junction")
        require(all(idx[k]["knowledge"]!="A" for k in s.get("events",())),"partial evidence alone cannot define A")
        if s["meaning"]=="inferred" and s.get("events"):
            require(any(idx[x]["stance"]=="support" for x in s["evidence"]), "unsupported inferred structure")
            for eid in s["events"]:
                event=idx[eid]
                require(event["knowledge"]=="B","inferred structures require B events")
                observations=[idx[x] for x in s.get("observations",())]
                if observations:
                    require(any(o["taxon"] in event["taxa"] and
                                ("organisms" not in event or o.get("material") in event["organisms"])
                                for o in observations), "structure observations outside event scope")
        if "nestedIn" in s:
            require(set(s["references"]) & set(idx[s["nestedIn"]]["references"]),"nesting outside reference")
    dag(((s["id"],s["nestedIn"]) for s in doc["structures"] if "nestedIn" in s),"nesting")
    dag(((g["id"],p) for g in doc["genealogies"] for p in g.get("uses",())),"genealogy derivation")
    from .locus_science import check_declarations
    check_declarations(doc,idx,kinds)
    if doc.get("inferences"):
        from .inference_science import check_fits
        check_fits(doc,idx)
    if doc.get("assemblies") or doc.get("spectra"):
        from .assembly_science import declarations as check_joint_searches
        check_joint_searches(doc,idx)
    if doc.get("extensions"):
        from .domain_science import declarations
        declarations(doc,idx)
    for obj in doc.get("extents",()):
        from .extent_science import check_declaration
        check_declaration(obj,idx)
    for g in doc["genealogies"]+doc["matrices"]:
        require(g["sampleCount"]>=2,"invalid external table count")
        if "treeFile" in g:
            require(g["sampleCount"]<g["nodeCount"]<=2*g["sampleCount"]-1,"genealogy counts")
            require(("timeFile" in g)==("timeDigest" in g),"missing time digest")
            if g.get("format")=="disjoint-blocks-1":
                n,b=g["sampleCount"],g["blockCount"]
                require(n+b<=g["nodeCount"]<=2*n-b,"invalid forest dimensions")
                if "restrictionOf" in g:
                    orig=idx[g["restrictionOf"]]
                    require(orig.get("format")==g["format"] and orig["id"] in g.get("uses",()) and
                            orig["blockCount"]>=b and orig["sampleCount"]>=n,"invalid forest origin")
        else:
            require(g["sampleCount"]<=idx[g["genealogy"]]["sampleCount"],"oversized character matrix")
            if "sourceMatrix" in g:
                source=idx[g["sourceMatrix"]]
                target=idx[g["genealogy"]]
                require(source["format"]=="habitat-tsv-1" and source["sampleCount"]==g["sampleCount"],
                        "aligned matrix needs the original complete study matrix")
                require(target["scope"]=="derived" and g["file"]==target["sampleFile"]
                    and g["digest"]==target["sampleDigest"],"aligned matrix requires the target occurrence register")
                used=set()
                todo=list(target.get("uses",()))
                while todo:
                    y=todo.pop()
                    if y not in used:
                        used.add(y)
                        todo.extend(idx[y].get("uses",()))
                require(source["genealogy"] in used,"source tree is not a declared input")
        for key in ("treeFile","sampleFile","timeFile","file"):
            if key in g:
                path=PurePosixPath(g[key])
                require(not path.is_absolute() and ".." not in path.parts and ":" not in g[key] and
                        "\\" not in g[key],"unsafe resource path")
    for line in doc["lineages"]:
        require(("anchor" in line)==("genealogy" in line) and not ("node" in line and "anchor" in line),
                "ambiguous lineage anchor")
        if "node" in line and "taxa" in line:
            node=line["node"]
            require(set(line["taxa"])<=trees[idx[node]["tree"]].below[node], "lineage taxa outside node")
        parents=line.get("parents",[])
        weights=[p["weight"] for p in parents if "weight" in p]
        require(len({p["lineage"] for p in parents})==len(parents),"repeated parent")
        if weights:
            require(len(weights)==len(parents) and unit_sum(weights),"lineage weights")
    dag(((p["lineage"],l["id"]) for l in doc["lineages"] for p in l.get("parents",())),"ancestry")
    for p in doc["projections"]:
        require(idx[p["lineage"]].get("anchor"),"projection needs a genealogy anchor")
        require(len({m["sample"] for m in p.get("matches",())})==len(p.get("matches",())),"duplicate projection sample")
        if any(m["identity"]=="same_label" for m in p.get("matches",())):
            require(p["status"] in ("candidate","unresolved","conflict"),"name-only projection overclaim")
        if p["status"]=="compatible":
            require(p.get("matches") and all(m["identity"]=="verified" for m in p["matches"]),
                    "compatible projection requires verified material")
            require(any(idx[e]["stance"]=="support" for e in p["evidence"]), "unsupported projection")
            taxa=idx[p["lineage"]].get("taxa")
            require(not taxa or set(taxa)&set(idx[p["event"]]["taxa"]), "disjoint projection scope")
    for h in doc["hypotheses"]:
        require(h["id"] not in h.get("alternatives",()),"self alternative")
        require(all(idx[x]["stance"] in ("challenge","inconclusive") for x in h.get("contrary",())),
                "unexpected counterevidence stance")
    for age in doc["temporal"]:
        kind=age["kind"]
        if "calibration" in age:
            require(kind=="fossil" and len(age["calibration"]["samples"])==2 and
                    idx[age["subject"]].get("anchor"),"fossil mapping requires an anchored lineage")
        present=set(age)&{"younger","older","points"}
        if kind=="distribution":
            require(present=={"points"} and unit_sum(p["probability"] for p in age["points"]) and
                    len({p["age"] for p in age["points"]})==len(age["points"]),"time weights")
        else:
            expected={"bounded":{"younger","older"},"minimum":{"younger"},"maximum":{"older"}}
            require(bool(present) and "points" not in present and
                    (kind=="fossil" or present==expected[kind]) and
                    age.get("younger",0)<=age.get("older",float("inf")),"time bound semantics")
    results={}
    for m in doc["reconstructions"]:
        if m["method"]=="categorical_sankoff":
            from .categorical import declaration
            declaration(m,idx)
            continue
        if "matrix" in m or m["method"]=="joint_binary":
            if "matrix" in m:
                require(idx[m["matrix"]]["format"]!="tip-states-1","habitat model on a categorical table")
            if m["method"]=="joint_binary":
                from .joint_resources import declaration
                declaration(m,idx)
            require(len(m["states"])==2 and set(m["states"])<=set(idx[m["trait"]]["domain"])
                  and set(m.get("root",[]))<=set(m["states"]),"matrix model codes")
            if m["method"]=="symmetric_ctmc":
                require(unit_sum(m["prior"]) and
                        "timeFile" in idx[idx[m["matrix"]]["genealogy"]],"dated model needs prior and calibrated tree")
            else:
                require(len(m["costs"])==2 and all(len(row)==2 and row[i]==0 and row[1-i]>0
                     and all(type(x) is int for x in row) for i,row in enumerate(m["costs"])),"binary transition costs")
        else:
            results[m["id"]]=run_model(doc,m["id"])
    for k in doc["states"]:
        trait=idx[k["trait"]]
        value=k["value"]
        kind=value["type"]
        state_check(value,set(trait["domain"])-set(trait.get("missing",())))
        require((kind=="unknown")== (k["status"]=="unknown"),"unknown state is not observed absence")
        require(("reconstruction" in k)==(k["status"]=="reconstructed"),"reconstruction provenance")
        for oid in k.get("observations",[]):
            o=idx[oid]
            require(o["trait"]==k["trait"],"trait mismatch")
            if k["status"] in ("observed","unknown"):
                require(k["subject"]==o.get("material",o["taxon"]),"observation scope mismatch")
        if k["status"]=="observed":
            if kind=="distribution":
                require(len(k.get("observations",[]))==1 and
                        idx[k["observations"][0]].get("sampled",{}).get("fractions")==value["weights"],
                        "frequency statement must match its material observation")
            else:
                require(k.get("observations") and kind=="literal" and
                        all(idx[o]["value"]==value["value"] and "sampled" not in idx[o]
                            for o in k["observations"]),"missing or contrary observation")
        if k["status"]=="reconstructed":
            require(k["reconstruction"] in results,"use linked node outputs directly for a matrix model")
            res=results[k["reconstruction"]]
            require(k["subject"] in res["nodes"] and idx[k["reconstruction"]]["trait"]==k["trait"],
                    "wrong reconstruction subject")
            pred=res["nodes"][k["subject"]]
            if res["method"]=="sankoff":
                require(kind=="candidates" and set(pred)==set(value["values"]),"reconstruction state drift")
            else:
                require(kind=="distribution" and set(value["weights"])==set(res["states"]) and
                        all(isclose(value["weights"][v],pred[i],rel_tol=1e-9,abs_tol=1e-12)
                            for i,v in enumerate(res["states"])),"posterior drift")
