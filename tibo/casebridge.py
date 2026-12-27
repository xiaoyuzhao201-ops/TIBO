"""Test taxon-scoped case placements on other sampling designs. This never types a tip."""
from collections import Counter,defaultdict
from .graph import Tree
from .systematics import ensure,tsv
from .systematics.compare import matched


def mappings(c,doc):
    result={}
    names=[r for r in doc["taxa"] if r["rank"]=="species"]
    for source,meta in c.samples.items():
        for policy in ("strict","printed"):
            match=matched(meta,policy)
            by_code={v:k for k,v in match.items()}
            keys={}
            for t in names:
                if policy=="strict":
                    link=c.names.binding(t["latin"])
                    if link["match"]!="accepted":
                        continue
                    keys[t["id"]]=link["accepted_id"]
                else:
                    keys[t["id"]]=t["latin"]
            counts=Counter(keys.values())
            result[source,policy]={t:by_code[k] for t,k in keys.items() if counts[k]==1 and k in by_code}
    return result


def location(target,links,group):
    """Compare on the shared leaf set only. Do not compress indistinguishable positions to MRCA."""
    members=set(links)&set(group)
    ids={links[k] for k in members}
    if not ids:
        return "unsampled",[]
    if len(members)==len(links):
        return "no_context",[]
    if len(members)==1 and len(group)>1:
        return "singleton_remnant",[]
    root=target.mrca(ids)
    observed=set(links.values())
    extra=(set(target.descendants(root)) & observed) - ids
    if extra:
        for child in target.children[root]:
            below=set(target.descendants(child))&observed
            if below&ids and below-ids:
                return "crossing",[]
        return "unresolved",[]
    path=[]
    for node in reversed(target.path(root)):
        if set(target.descendants(node))&observed!=ids:
            break
        path.append(node)
    ensure(path,"empty projected position")
    if len(path)>1:
        return "ambiguous_chain",path
    return ("terminal_label" if len(ids)==1 else "single_position"),path


def projections(doc,c):
    links=mappings(c,doc)
    trees={r["id"]:Tree(doc,r["id"]) for r in doc["trees"]}
    events={e["id"]:set(e["taxa"]) for e in doc["events"]}
    target_trees={**c.trees,"tibo":c.tibo,"genetic":c.genetic.tree,"core":c.core.tree,"ena":c.ena.tree,"synthesis":c.synthesis.tree,"balanced":c.balanced.tree,"locus":c.locus.tree,
                  "inferred":c.inferred.tree,"candidate":c.inferred.raw}
    for study,target in target_trees.items():
        source=study if study in c.samples else c.anchor
        for p in doc["placements"]:
            tree=trees[p["tree"]]
            for node in p["nodes"]:
                group=tree.below[node]
                scope=events[p["event"]]
                for policy in ("strict","printed"):
                    paired={t:k for t,k in links[source,policy].items() if t in tree.tips}
                    status,candidates=location(target,paired,group) if tree.scope=="species" else ("scope_mismatch",[])
                    witness=[paired[k] for k in sorted(set(paired)&group)]
                    yield dict(study=study,policy=policy,event=p["event"],placement=p["id"],source_node=node,
                        source_mode=p["mode"],status=status,source_group=len(group),
                        matched_group=len(witness),source_scope=len(scope),matched_scope=len(scope&paired.keys()),
                        context=len(paired)-len(witness),missing_scope=",".join(sorted(scope-paired.keys())),
                        outside_claim=",".join(sorted(group-scope)),witness=",".join(witness),
                        positions=",".join(candidates),tip_counts=",".join(str(target.n(k)) for k in candidates),
                        source_evidence=",".join(p["evidence"]),inheritance="unknown")


def publication(doc,c):
    mapped=mappings(c,doc)
    yield "case-links.tsv",tsv(dict(study=k[0],policy=k[1],taxon=taxon,sample=sample,
        label=c.samples[k[0]][sample]["scientific_name"],identity="label_only")
        for k,d in mapped.items() for taxon,sample in sorted(d.items()))
    yield "case-positions.tsv",tsv(projections(doc,c))


def state_table(model,result):
    """States refer to the original tree, even when shown next to a contracted tree."""
    from .validate import canonical
    if "matrix" not in model:
        return
    counts=Counter(result["observed_tips"])
    children=defaultdict(list)
    for child,r in result["edges"].items():
        children[r["parent"]].append(child)
    order=[result["root"]]
    for k in order:
        order.extend(children[k])
    ensure(len(order)==len(result["nodes"]),"missing model node")
    for k in reversed(order):
        counts[k]+=sum(counts[child] for child in children[k])
    for k in order:
        edge=result["edges"].get(k)
        yield dict(matrix=model["matrix"],model=model["id"],method=model["method"],node=k,
            parent=edge["parent"] if edge else "",coded_below=counts[k],
            use="coded" if k in result["observed_tips"] else ("constrained_root" if k==result["root"]
                and (model.get("root") or 0 in model.get("prior",[])) else
                ("inference" if counts[k] else "extrapolation")),
            node_values=canonical(result["nodes"][k]),source_edge=canonical(edge))
