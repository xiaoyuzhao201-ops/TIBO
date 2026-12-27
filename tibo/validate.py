"""Parse once, validate shape, typed references, scientific invariants and DAGs."""
from graphlib import TopologicalSorter, CycleError
import json
import math
from urllib.parse import urlparse

from jsonschema import Draft202012Validator, validators
from .graph import Tree
from . import MODERN
from .change_model import validate_change
from .schema import COLLECTIONS, SCHEMA


def require(condition, why):
    if not condition:
        raise ValueError(why)


def unique(items):
    d = {}
    for k, v in items:
        require(k not in d, f"duplicate JSON member {k}")
        d[k] = v
    return d


def loads(text):
    return json.loads(text, object_pairs_hook=unique,
                      parse_constant=lambda s: require(False, f"invalid constant {s}"))


def canonical(obj):
    return json.dumps(obj, ensure_ascii=False, separators=(",", ":"), sort_keys=True, allow_nan=False)


def read(path):
    return loads(path.read_text(encoding="utf-8"))


def parse(path):
    return validate(read(path))


# Also used to materialise the SQL reference graph. No links inferred from prose.
def links(kind, obj, version=None):
    specs = {
        "sources": {"dependsOn": "sources"}, "evidence": {"source": "sources"},
        "taxa": {"family": "taxa"}, "nodes": {"tree": "trees", "parent": "nodes", "taxon": "taxa"},
        "observations": {"taxon": "taxa"}, "changes": {"reference": "references"},
        "events": {"taxa": "taxa", "observations": "observations", "changes": "changes"},
        "reticulations": {"tree":"trees", "donor":"nodes", "recipient":"nodes"},
        "placements": {"tree": "trees", "event": "events", "nodes": "nodes"},
        "relations": {"from": "events", "to": "events"},
        "metrics": {"target": "nodes events placements relations observations changes trees"},
    }
    if version in MODERN:
        from .extended import TARGETS
        from .study_schema import KINDS, TARGETS as STUDY_TARGETS, references
        if kind in KINDS:
            specs[kind]=dict(STUDY_TARGETS.get(kind,{}))
            yield from references(kind,obj)
        specs.setdefault(kind,{}).update(TARGETS.get(kind,{}))
        if kind=="changes":
            if "destination" in obj:
                yield "destination.reference",obj["destination"]["reference"],"references"
            for i,s in enumerate(obj.get("segments",())):
                yield f"segments.{i}.reference",s["reference"],"references"
        if kind=="lineages":
            for i,parent in enumerate(obj.get("parents",())):
                yield f"parents.{i}",parent["lineage"],"lineages"
                for e in parent["evidence"]:
                    yield f"parents.{i}.evidence",e,"evidence"
        if kind=="structures" and "reportedPoint" in obj:
            yield "reportedPoint",obj["reportedPoint"]["reference"],"references"
    for name, targets in {"evidence": "evidence", **specs.get(kind, {})}.items():
        value = obj.get(name)
        if value is not None:
            for dst in value if isinstance(value, list) else [value]:
                yield name, dst, targets
    for t in obj.get("times", []):
        for dst in t["evidence"]:
            yield "timeEvidence", dst, "evidence"


def dag(edges, label):
    graph = TopologicalSorter()
    for a, b in edges:
        graph.add(b, a)
    try:
        tuple(graph.static_order())
    except CycleError as e:
        raise ValueError(f"{label} cycle {e.args[1]}") from e


def ordering(events, relations):
    """Collapse equal-time classes before taking the strict partial order."""
    rep={k:k for k in events}
    def leader(x):
        while x!=rep[x]:
            rep[x]=rep[rep[x]]
            x=rep[x]
        return x
    for a,b,kind in relations:
        if kind=="simultaneous":
            p,q=leader(a),leader(b)
            rep[max(p,q)]=min(p,q)
    pred={}
    for a,b,kind in relations:
        if kind=="precedes":
            x,y=leader(a),leader(b)
            require(x!=y,"contrary temporal relations")
            pred.setdefault(y,set()).add(x)
    earlier={}
    try:
        for b in TopologicalSorter(pred).static_order():
            direct=pred.get(b,set())
            earlier[b]=direct.union(*(earlier[p] for p in direct))
    except CycleError as err:
        raise ValueError("precedes cycle across simultaneous groups") from err
    for a,b,kind in relations:
        if kind=="unordered":
            x,y=leader(a),leader(b)
            require(x!=y and x not in earlier.get(y,()) and y not in earlier.get(x,()),
                    f"{a}: contrary temporal relations")
    return {k:leader(k) for k in rep},earlier


def check_directions(relations, rep, earlier):
    """Guard explicit order, including its transitive consequences. Never infer dates."""
    for a, b, kind in relations:
        if kind == "causes":
            first, second = rep[a], rep[b]
        elif kind in {"inherits", "secondary", "relaxation", "reverses"}:
            first, second = rep[b], rep[a]
        else:
            continue
        require(second not in earlier.get(first, ()),
                f"{a} {kind} {b}: relation conflicts with explicit time order")


def check_tree_times(tree):
    """An undated intervening branch must not erase an ancestral age bound."""
    latest = {}
    for key in tree.order:
        node = tree.nodes[key]
        upper = latest.get(node["parent"], {})
        if "times" in node:
            upper = upper.copy()
            for t in node["times"]:
                model, value = t["model"], t["estimate"]
                require(model not in upper or upper[model] >= value,
                        f"{key}: older than parent or dated ancestor in same model")
                upper[model] = value
        latest[key] = upper


def unique_items(validator, enabled, value, schema):
    # JSON Schema compares unhashable objects pairwise. A distinct string ID
    # on each object is a sufficient certificate of unequal JSON objects.
    if enabled and isinstance(value,list) and len(value)>1:
        if all(isinstance(x,dict) and isinstance(x.get("id"),str) for x in value):
            if len({x["id"] for x in value}) == len(value):
                return
    yield from Draft202012Validator.VALIDATORS["uniqueItems"](validator,enabled,value,schema)


_VALIDATOR = validators.extend(Draft202012Validator,{"uniqueItems":unique_items})(SCHEMA)


def validate(doc):
    problem = next(_VALIDATOR.iter_errors(doc), None)
    if problem:
        raise ValueError(f"{problem.json_path}: {problem.message[:280]}")
    canonical(doc).encode("utf-8")  # also reject overflowed exponents and lone surrogates
    idx, kinds = {}, {}
    real = doc["dataset"] == "literature"
    for kind in COLLECTIONS:
        for obj in doc.get(kind, ()):
            k = obj["id"]
            require(k not in idx, f"duplicate identifier {k}")
            idx[k], kinds[k] = obj, kind
    for k, obj in idx.items():
        for field, dst, targets in links(kinds[k], obj, doc["tel"]):
            require(kinds.get(dst) in targets.split(), f"{k}.{field}: bad reference {dst}")
        times = obj.get("times", [])
        require(len({t["model"] for t in times}) == len(times), f"{k}: duplicate time model")
        for t in times:
            require(len({"younger", "older", "interval"} & t.keys()) in (0, 3),
                    f"{k}: incomplete age interval")
            if doc["tel"] == "0.1.1":
                require(t.get("interval") != "CI90","CI90 needs TEL 0.1.2")
            if "interval" in t:
                require(t["younger"] <= t["estimate"] <= t["older"], f"{k}: reversed interval")
    for p in doc["sources"]:
        url = urlparse(p["url"])
        require(((url.scheme == "https" and url.hostname and not url.username) or
                 (doc["tel"] in MODERN and p["url"].startswith("urn:tibo:") and p["url"]==p["locator"]
                  and p.get("dependsOn"))) if real
                else p["url"].startswith("urn:synthetic:"), f"{p['id']}: source URL")
    dag(((s["id"], a) for s in doc["sources"] for a in s.get("dependsOn", [])), "derivation")
    for line in doc["evidence"]:
        for field, sentinel in [("basis", "synthetic"), ("review", "synthetic"), ("extraction", "fixture")]:
            require((line[field] != sentinel) == real, "mixed synthetic and literature evidence")
    for a in doc["taxa"]:
        if "family" in a:
            require(idx[a["family"]]["rank"] == "family" and a["rank"] == "species",
                    f"{a['id']}: invalid family")
    trees = {t["id"]: Tree(doc, t["id"]) for t in doc["trees"]}
    for tree in trees.values():
        check_tree_times(tree)
    for n in doc["nodes"]:
        k = n["id"]
        if "taxon" in n:
            scope=idx[n["tree"]]["scope"]
            require(scope=="clade" or idx[n["taxon"]]["rank"]==scope,f"{k}: incompatible tree scope")
        if n.get("extra"):
            require(not trees[n["tree"]].children[k], f"{k}: supplemental flag must be terminal")
    for ref in doc["references"]:
        require(not real or ref["alphabet"] != "abstract", "abstract data in real corpus")
    for c in doc["changes"]:
        if doc["tel"] in MODERN:
            refs=[c,*c.get("segments",[])]
            if "destination" in c:
                refs.append(c["destination"])
            require(all(idx[v["reference"]]["length"] is not None for v in refs),
                    "a change needs a resolved reference length")
            validate_change(c,idx)
            continue
        k, lo, hi = c["id"], c["start"], c["end"]
        require(lo <= hi <= idx[c["reference"]]["length"], f"{k}: coordinates")
        for state in [c["before"], c["after"]]:
            if state["type"] == "interval":
                require(state["min"] <= state["max"], f"{k}: interval")
            if state["type"] == "distribution":
                require(math.isclose(sum(state["weights"].values()), 1, abs_tol=1e-10, rel_tol=0),
                        f"{k}: weights")
        if c["before"]["type"] == "literal":
            require(len(c["before"]["value"]) == hi - lo, f"{k}: span")
        if c["kind"] == "insertion":
            require(lo == hi, f"{k}: insertion span")
        if c["kind"] in ("substitution", "deletion"):
            require(hi > lo, f"{k}: empty span")
        if c["after"]["type"] == "literal":
            end = c["after"]["value"]
            if c["kind"] == "deletion":
                require(end == "", f"{k}: deletion result")
            if c["kind"] == "substitution":
                require(len(end) == hi - lo, f"{k}: substitution length")
            if c["kind"] == "insertion":
                require(end != "", f"{k}: empty insertion")
            require(c["before"] != c["after"], f"{k}: no change")
    for e in doc["events"]:
        k = e["id"]
        if e["knowledge"] == "A":
            require(e.get("changes") and e["level"] == 0, f"{k}: A needs L0")
            for cid in e["changes"]:
                ch = idx[cid]
                if doc["tel"] in MODERN:
                    require(any(idx[x]["stance"] == "support" for x in ch["evidence"]),
                            f"{cid}: A change lacks supporting evidence")
                require(ch["meaning"] == "inferred" and
                        all(ch[side]["type"] == "literal" for side in ("before", "after")),
                        f"{k}: observation or unknown is not a resolved occurrence")
        elif doc["tel"] in MODERN and e["knowledge"]=="B" and e["level"]==0:
            require(any(k in s.get("events",()) and s["meaning"]=="inferred" for s in doc["structures"]),
                    "a partial L0 occurrence requires a reported genetic descriptor")
        else:
            require(e["level"] > 0, f"{k}: L0 requires A")
        if e["knowledge"] == "C":
            require("changes" not in e, f"{k}: C cannot claim changes")
        require(any(idx[x]["stance"] == "support" for x in e["evidence"]), f"{k}: missing support")
        for oid in e.get("observations", []):
            require(idx[oid]["taxon"] in e["taxa"], f"{k}: observation outside scope")
    # Direction is between *incoming branches*, not states of extant terminal taxa.
    # One projected minor source per recipient in this release.
    targets = set()
    for ret in doc.get("reticulations",[]):
        a,b = ret["donor"],ret["recipient"]
        tree = trees[ret["tree"]]
        require(a in tree.nodes and b in tree.nodes and a != b and
                not tree.below[a] & tree.below[b], "reticulation needs disjoint same-tree branches")
        require(b not in targets, "multiple projected minor sources are not supported")
        targets.add(b)
        require(any(idx[ev]["stance"] == "support" and idx[ev]["basis"] in ("computation","synthetic")
                    for ev in ret["evidence"]), "no model support for reticulation")
    dag([(n["parent"],n["id"]) for n in doc["nodes"] if n["parent"]] +
        [(r["donor"],r["recipient"]) for r in doc.get("reticulations",[])],"reticulation projection")
    placed = set()
    for p in doc["placements"]:
        k, tree = p["id"], trees[p["tree"]]
        signature = (p["tree"],p["event"])
        require(signature not in placed, f"{k}: duplicate placement; use a candidate set")
        placed.add(signature)
        require(any(idx[e]["stance"]=="support" for e in p["evidence"]), f"{k}: unsupported placement")
        require(all(n in tree.nodes and n != tree.root for n in p["nodes"]),
                f"{k}: branch outside tree or root")
        require((len(p["nodes"]) > 1) == (p["mode"] == "candidates"), f"{k}: candidate count")
        for node in p["nodes"]:
            require(set(idx[p["event"]]["taxa"]) <= tree.below[node], f"{k}: inconsistent footprint")
    seen = set()
    symmetric = set("simultaneous unordered homologous independent parallel convergent "
                    "associated exclusive competes context possible_match".split())
    for rel in doc["relations"]:
        a, b, kind = rel["from"], rel["to"], rel["predicate"]
        require(a != b and (a, b, kind) not in seen, f"{rel['id']}: reflexive/duplicate relation")
        if kind in symmetric:
            require((b,a,kind) not in seen, f"{rel['id']}: duplicate symmetric relation")
        seen.add((a, b, kind))
        if doc["tel"] in MODERN:
            require(any(idx[x]["stance"] == "support" for x in rel["evidence"]),
                    f"{rel['id']}: relation lacks supporting evidence")
        if kind == "includes":
            require(idx[a]["level"] >= idx[b]["level"] and idx[a]["knowledge"] == "B",
                    "composition requires B parent at same or higher level")
            if doc["tel"] in MODERN:
                require(set(idx[a]["taxa"]) & set(idx[b]["taxa"]), "disjoint composition scope")
                if "organisms" in idx[a] and "organisms" in idx[b]:
                    require(set(idx[a]["organisms"]) & set(idx[b]["organisms"]),
                            "disjoint composition material")
        if kind == "causes":
            require("warrant" in rel and any(idx[x]["stance"] == "support"
                    and idx[x]["basis"] in ("observation", "synthetic") for x in rel["evidence"]),
                    "causal claim lacks warrant and direct support")
    for kind in ("includes", "precedes", "inherits"):
        dag(((a, b) for a, b, p in seen if p == kind), kind)
    rep, earlier = ordering((e["id"] for e in doc["events"]),seen)
    if doc["tel"] in MODERN:
        check_directions(seen, rep, earlier)
    for m in doc["metrics"]:
        value, kind = m["value"], m["measure"]
        if kind in ("BS","LPP","pp1","q1","q2","q3","qU","ICA","QC","QD","QI","gCF","sCF"):
            valid_axes = ("topology","monophyly") if kind in ("BS","LPP","pp1") else ("concordance",)
            branch_target=(kinds[m["target"]] == "nodes" or
                            (kinds[m["target"]]=="lineages" and "anchor" in idx[m["target"]]))
            require(branch_target and m["axis"] in valid_axes,
                    f"{m['id']}: wrong target or axis for branch metric")
        if value is not None and kind != "raw":
            low = -1 if kind in ("ICA", "QC") else 0
            high = 100 if kind in ("gCF", "sCF", "BS") else 1
            require(low <= value <= high, f"{m['id']}: outside metric range")
    if doc["tel"] in MODERN:
        from .extended import check
        check(doc, idx, kinds, trees)
        if "researchBundles" in doc:
            from .study_validation import check_studies
            check_studies(doc,idx)
    return doc
