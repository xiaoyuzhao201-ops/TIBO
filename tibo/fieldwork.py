"""Auditable recodings of published characters on *published*, rooted topologies.

Missing tips stay in the graph. No unobserved phenotype is recorded as a negative.
"""
from collections import Counter, defaultdict
from itertools import product
from pathlib import Path
from . import ROOT
from .ancestry import sankoff, origins, _order
from .validate import require
from .systematics import rows, check_file, DATA

SCOPES=("all","screened","direct","direct_screened")
COLUMNS=("marine","marine_broad","submerged")
SOURCES={"chen":"chen","nuclear":"zuntini","kew4":"kew4"}


def spectrum(result, focal):
    """Exact generating polynomial over optimal node assignments, keeping gains and losses coupled."""
    root,=result["nodes"].keys()-result["edges"].keys()
    children=defaultdict(list)
    for child,edge in result["edges"].items():
        children[edge["parent"]].append(child)
    ways={}
    for x in reversed(_order(children,root,())):
        for a in result["nodes"][x]:
            subtotal=Counter({(0,0):1})
            for y in children[x]:
                terms=Counter()
                for s,b in result["edges"][y]["pairs"]:
                    if s==a:
                        for (g,l),n in ways[y,b].items():
                            terms[g+int(a!=focal==b),l+int(a==focal!=b)]+=n
                merged=Counter()
                for (g1,l1),a1 in subtotal.items():
                    for (g2,l2),a2 in terms.items():
                        merged[g1+g2,l1+l2]+=a1*a2
                subtotal=merged
            ways[x,a]=subtotal
        for y in children[x]:
            for b in result["nodes"][y]:
                del ways[y,b]
    counts=sum((ways[root,a] for a in result["nodes"][root]),Counter())
    require(sum(counts.values())==result["count"],"optimal histories lost")
    return [dict(gains=a,losses=b,histories=n) for (a,b),n in sorted(counts.items())]


class Matrix:
    def __init__(self,tree,metadata,root,records):
        self.root=root
        self.ages={}
        require(root in tree.records,"matrix root absent")
        self.children={}
        todo=[root]
        while todo:
            key=todo.pop()
            self.children[key]=tree.children[key]
            todo.extend(tree.children[key])
        self.records={}
        self.names={}
        for r in records:
            sample=r["sample"]
            require(sample in metadata and sample not in self.records and
                    r["scientific_name"]==metadata[sample]["scientific_name"],"matrix identifier mismatch")
            require(r["material_direct"] in ("0","1") and all(r[f] in ("0","1","") for f in COLUMNS),
                    "invalid binary coding")
            if any(r[f] for f in COLUMNS):
                require(r["source"] and r["locator"] and r["match"]!="unknown","uncited character")
            require((r["match"] in ("shared_run","author_sample"))==(r["material_direct"]=="1"),
                    "indirect annotation presented as a material match")
            if r["match"]=="shared_run":
                require(r["shared_run"] and r["shared_run"]==metadata[sample].get("accession")
                        and r["chen_sample"],"material accession mismatch")
            if r["match"]=="author_sample":
                require(sample==r["chen_sample"] and not r["shared_run"],"author identifier mismatch")
            if r["match"]=="unknown":
                require(not r["shared_run"] and not r["chen_sample"] and not r["author_form"],
                        "unknown observation linked to an author sample")
            require(not r["marine"]=="1" or r["marine_broad"]=="1","narrow state outside broad definition")
            self.records[sample]=r
            self.names[sample]=tree.leaf[sample]
        require(set(tree.descendants(root))==self.records.keys(),"matrix does not cover the chosen subtree")

    def coding(self,field,scope,states):
        require(scope in SCOPES and field in COLUMNS and len(states)==2,"unsupported matrix policy")
        result={}
        for s,r in self.records.items():
            if not r[field] or ("screened" in scope and r["possible_issues"]):
                continue
            if "direct" in scope and r["material_direct"]!="1":
                continue
            result[self.names[s]]=states[int(r[field])]
        require(result,"empty coding")
        return result

    def infer(self,field="marine",scope="all",states=("other","marine"),costs=((0,1),(1,0)),root=None):
        observed=self.coding(field,scope,states)
        data=dict(observed)
        if root is not None:
            data[self.root]=root
        result=sankoff(self.children,self.root,data,states,costs)
        result["spectrum"]=spectrum(result,states[1])
        events=origins(result,states[1])
        require((events["minimum"],events["maximum"])==
                (result["spectrum"][0]["gains"],result["spectrum"][-1]["gains"]),"origin bounds mismatch")
        result["origins"]={states[1]:events}
        return dict(method="sankoff",states=list(states),field=field,scope=scope,root=self.root,
                    observed_tips=sorted(observed),positive=sum(v==states[1] for v in observed.values()),
                    unknown=len(self.records)-len(observed),**result)


def load_matrix(spec,cache,base=ROOT):
    root=Path(base).resolve()
    path=(root/spec["file"]).resolve()
    require(path.is_relative_to(root) and path.is_file(),"missing linked character table")
    require(check_file(path)==spec["digest"],"character digest mismatch")
    matrix=Matrix(*cache[spec["genealogy"]],spec["anchor"],rows(path))
    require(spec["sampleCount"]==len(matrix.records),"matrix count")
    return matrix


def align_matrix(spec,original,original_spec,cache,base=ROOT):
    """Strict relabeling only. Match the explicit source column to the entire original material list."""
    root=Path(base).resolve()
    path=(root/spec["file"]).resolve()
    require(path.is_relative_to(root) and path.is_file() and check_file(path)==spec["digest"],
            "aligned matrix register mismatch")
    target,metadata=cache[spec["genealogy"]]
    _,source=cache[original_spec["genealogy"]]
    mapping={k:r.get("source","") for k,r in metadata.items()}
    require(len(mapping)==len(source) and set(mapping.values())==source.keys(),"non-bijective sample register")
    require(all(source[x]["scientific_name"]==metadata[k]["scientific_name"] for k,x in mapping.items()),
            "sample name discrepancy in occurrence register")
    m=Matrix(target,{k:source[x] for k,x in mapping.items()},spec["anchor"],
             (dict(original.records[x],sample=k,source_sample=x) for k,x in mapping.items() if x in original.records))
    require(len(m.records)==spec["sampleCount"],"aligned matrix size")
    return m


def execute(model,matrix):
    if model["method"]=="categorical_sankoff":
        return matrix.infer(model)
    if model["method"]=="binary_refinements":
        from .refinement import execute as resolution
        return resolution(model,matrix)
    if model["method"]=="symmetric_ctmc":
        from .clock_model import execute as clock_fit
        return clock_fit(model,matrix,matrix.ages)
    res=matrix.infer(field=model["field"],scope=model["scope"],states=model["states"],
                     costs=model["costs"],root=model.get("root"))
    return dict(model=model["id"],matrix=model["matrix"],**res)


def experiments(matrices):
    for key,matrix in matrices.items():
        for field,scope,start,(gain,loss) in product(COLUMNS,SCOPES,(0,None,1),((1,1),(2,1),(1,2))):
            result=matrix.infer(field,scope,[0,1],[[0,gain],[loss,0]],start)
            spectrum_text=" ".join(f"{r['gains']}/{r['losses']}x{r['histories']}" for r in result["spectrum"])
            yield dict(matrix=key,field=field,scope=scope,root="free" if start is None else start,
                       gain=gain,loss=loss,positive=result["positive"],coded=len(result["observed_tips"]),
                       unknown=result["unknown"],minimum_cost=result["cost"],optima=result["count"],
                       gains_min=result["origins"][1]["minimum"],gains_max=result["origins"][1]["maximum"],
                       gains_losses_count=spectrum_text)


def override_topology(matrix,groups,h):
    """Sensitivity experiment. Hold the three sampled subtrees fixed, change their joining edge only."""
    require(h in ("H0","H1","H2","star"),"unknown three-way arrangement")
    pieces={p:groups[p]["mrca"] for p in "ATC"}
    require(all(groups[p]["exact"] for p in ("ATC","A","T","C")) and
            groups["ATC"]["mrca"]==matrix.root,"the study does not have the required three subtrees")
    children={}
    todo=list(pieces.values())
    while todo:
        k=todo.pop()
        require(k not in children,"overlapping partition")
        children[k]=matrix.children[k]
        todo.extend(children[k])
    require({x for x,kids in children.items() if not kids}==set(matrix.names.values()),
            "partition omits a sampled tip")
    if h=="star":
        children[matrix.root]=list(pieces.values())
    else:
        pair={"H0":"AC","H1":"AT","H2":"TC"}[h]
        other,=set("ATC")-set(pair)
        children[matrix.root]=[pieces[other],"model."+h]
        children["model."+h]=[pieces[p] for p in pair]
    return children


def alternatives(matrices,c):
    """Root state zero. Costs are perturbations, not rates or posterior probabilities."""
    for key,m in matrices.items():
        study=key.split(".")[-1]
        groups=c.triples[study]["groups"]
        for h in ("H0","H1","H2","star"):
            children=override_topology(m,groups,h)
            for field,scope,(gain,loss) in product(COLUMNS,SCOPES,((1,1),(2,1),(1,2))):
                obs=m.coding(field,scope,[0,1])
                res=sankoff(children,m.root,{**obs,m.root:0},[0,1],[[0,gain],[loss,0]])
                counts=spectrum(res,1)
                yield dict(matrix=key,field=field,scope=scope,gain=gain,loss=loss,
                    topology=h,source_topology=c.triples[study]["resolution"],cost=res["cost"],
                    gains_losses_count=" ".join(f"{r['gains']}/{r['losses']}x{r['histories']}" for r in counts))


def influence(matrices):
    """Leave one recorded binary label unknown, without deleting the sampled branch."""
    for key,m in matrices.items():
        obs=m.coding("marine","all",[0,1])
        for sample,n in m.names.items():
            if n not in obs:
                continue
            labels=obs.copy()
            was=labels.pop(n)
            counts=spectrum(sankoff(m.children,m.root,{**labels,m.root:0},[0,1]),1)
            yield dict(matrix=key,sample=sample,name=m.records[sample]["scientific_name"],value=was,
                       gains_min=counts[0]["gains"],gains_max=counts[-1]["gains"],
                       gains_losses_count=" ".join(f"{r['gains']}/{r['losses']}x{r['histories']}" for r in counts))


def four_states(m):
    """Chen's four mutually exclusive categories. Alternatives are explicit cost hypotheses."""
    states=["Terrestrial","Emergent","Submersed","Marine"]
    require(set(r["author_form"] for r in m.records.values())==set(states),"incomplete author coding")
    outputs={}
    for root,screened,ordered in product((None,"Terrestrial","Emergent"),(False,True),(False,True)):
        data={m.names[s]:r["author_form"] for s,r in m.records.items() if not screened or not r["possible_issues"]}
        n=len(data)
        if root is not None:
            data[m.root]=root
        costs=[[abs(i-j) if ordered else int(i!=j) for j in range(4)] for i in range(4)]
        fit=sankoff(m.children,m.root,data,states,costs)
        key=".".join([root or "free","screened" if screened else "all","ordered" if ordered else "equal"])
        outputs[key]=dict(ordered=ordered,root=root,screened=screened,states=states,costs=costs,coded=n,
             spectrum=spectrum(fit,"Marine"),**fit)
    return outputs
