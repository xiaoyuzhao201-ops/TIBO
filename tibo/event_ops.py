"""Read-only algebra over one validated TEL release. No sequence execution."""
from collections import defaultdict

from .graph import Tree


ORIGINS = {"independent", "parallel", "convergent"}
EFFECTS = {"reverses", "replaces", "maintains", "secondary", "relaxation", "compensates"}


def _sets(left, right):
    a, b = set(left), set(right)
    return dict(shared=sorted(a & b), union=sorted(a | b),
                left=sorted(a - b), right=sorted(b - a))


def _reach(edges, start):
    todo, seen = [start], set()
    while todo:
        for target in edges.get(todo.pop(), ()):
            if target not in seen:
                seen.add(target)
                todo.append(target)
    return seen


def _touches(lo, hi, start, end):
    # A gap on an alignment boundary can have two legitimate projections.
    return start <= lo <= end if lo == hi else lo < end and start < hi


def _structure(change):
    def span(row):
        return row["reference"], row["start"], row["end"], row["orientation"]

    destination = span(change["destination"]) if "destination" in change else None
    return destination, tuple(span(s) for s in change.get("segments", ()))


def _projection(mapping, change, source, target):
    start, end = mapping[source + "Start"], mapping[source + "End"]
    lo, hi = change["start"], change["end"]
    if not _touches(lo, hi, start, end):
        return None
    a, b = mapping[target + "Start"], mapping[target + "End"]
    hit = dict(id=mapping["id"], mode=mapping["mode"], evidence=mapping["evidence"])
    if (mapping["mode"] == "exact" and start <= lo <= hi <= end
            and end - start == b - a and end > start):
        sign = change["orientation"]
        if mapping["orientation"] == "+":
            hit.update(start=a + lo - start, end=a + hi - start, orientation=sign)
        else:
            hit.update(start=b - (hi - start), end=b - (lo - start),
                       orientation="-" if sign == "+" else "+")
    return hit


class EventAlgebra:
    """Use a validated document as an immutable snapshot. Query results are JSON values."""

    def __init__(self, doc):
        self.doc = doc
        self.events = {e["id"]: e for e in doc["events"]}
        self.changes = {c["id"]: c for c in doc["changes"]}
        self.references = {r["id"]: r for r in doc["references"]}
        self.stances = {e["id"]: e["stance"] for e in doc["evidence"]}
        self.relations = sorted(doc["relations"], key=lambda r: r["id"])
        self.edges = defaultdict(lambda: defaultdict(set))
        self.trees = {}
        for r in self.relations:
            self.edges[r["predicate"]][r["from"]].add(r["to"])

        self.time_equals={}
        if self.edges.get("simultaneous"):
            from .validate import ordering
            rep,prior=ordering(self.events,[(r["from"],r["to"],r["predicate"]) for r in self.relations])
            for k in sorted(self.events):
                self.time_equals[k]=sorted(q for q,v in rep.items() if v==rep[k] and q!=k)
                self.edges["precedes"][k]={q for q,v in rep.items() if rep[k] in prior.get(v,())}

    def _ids(self, ids):
        if isinstance(ids, str):
            raise ValueError("expected a list of event IDs")
        path = list(ids)
        for key in path:
            if key not in self.events:
                raise ValueError(f"unknown event: {key}")
        return path

    def compose(self, event_ids):
        """Join includes subgraphs. Never convert their edges to a time order."""
        roots = self._ids(event_ids)
        found, todo = set(), roots.copy()
        while todo:
            key = todo.pop()
            if key not in found:
                found.add(key)
                todo.extend(self.edges["includes"].get(key, ()))
        rows = [self.events[k] for k in sorted(found)]
        composition = [r["id"] for r in self.relations
                       if r["predicate"] == "includes" and r["from"] in found]
        return dict(roots=roots, events=sorted(found), composition=composition,
                    scope={e["id"]: dict(taxa=e["taxa"],organisms=e.get("organisms",[]),**({"lineage":e["lineage"]} if "lineage" in e else {})) for e in rows},
                    occurrences={e["id"]: e["changes"] for e in rows if e["knowledge"] == "A"},
                    gaps={e["id"]: e["gap"] for e in rows if e["knowledge"] != "A"},
                    unresolved_changes={e["id"]: e["changes"] for e in rows
                                        if e["knowledge"] != "A" and e.get("changes")},
                    constraints=self.constraints(found))

    def decompose(self, event_id):
        return dict(root=event_id, **self.compose([event_id]))

    def constraints(self, event_ids):
        selected = set(self._ids(event_ids))
        links = [r for r in self.relations if {r["from"], r["to"]} <= selected]
        closure = {}
        for kind in ("precedes", "requires", "inherits"):
            closure[kind] = {k: sorted(_reach(self.edges[kind], k)) for k in sorted(selected)}
        simultaneous={k:self.time_equals[k] for k in sorted(selected) if k in self.time_equals}
        sources = {kind: selected.union(*rows.values()) for kind, rows in closure.items()}
        if simultaneous:
            sources["precedes"].update(*simultaneous.values())
            sources["simultaneous"]=sources["precedes"]
        witnesses = [r["id"] for r in self.relations
                     if r["from"] in sources.get(r["predicate"], ())]
        required = {v for values in closure["requires"].values() for v in values}
        return dict(**closure, simultaneous=simultaneous, relations=links, closure_edges=witnesses,
                    missing_requirements=sorted(required - selected),
                    dependency_cycles=[k for k, vs in closure["requires"].items() if k in vs],
                    conditional=[r for r in self.relations
                                 if r["from"] in sources["requires"] and r["predicate"] == "conditional"],
                    conflicts=[r["id"] for r in links if r["predicate"] == "exclusive"],
                    alternatives=[r["id"] for r in links if r["predicate"] == "competes"])

    def _hits(self, change, target):
        hits = []
        for m in self.doc.get("homologies", ()):
            if (m["from"], m["to"]) == (change["reference"], target):
                hit = _projection(m, change, "source", "target")
            elif (m["to"], m["from"]) == (change["reference"], target):
                hit = _projection(m, change, "target", "source")
            else:
                continue
            if hit:
                hits.append(hit)
        return sorted(hits, key=lambda x: x["id"])

    def _supported(self, row):
        stances = {self.stances[k] for k in row["evidence"]}
        return "support" in stances and "challenge" not in stances

    def equivalence(self, left_change_id, right_change_id):
        """Compare reported descriptors. Cross-reference compatibility is pairwise only."""
        for key in (left_change_id, right_change_id):
            if key not in self.changes:
                raise ValueError(f"unknown change: {key}")
        a, b = self.changes[left_change_id], self.changes[right_change_id]
        out = dict(left=a["id"], right=b["id"], meanings=[a["meaning"], b["meaning"]],
                   references=[dict(id=c["reference"], version=self.references[c["reference"]]["version"])
                               for c in (a, b)])
        mapped = a["reference"] != b["reference"]
        source = a
        if mapped:
            forward, backward = self._hits(a, b["reference"]), self._hits(b, a["reference"])
            out.update(forward=forward, backward=backward)
            if len(forward) > 1 or len(backward) > 1:
                return dict(out, status="ambiguous")
            if not forward or not backward:
                return dict(out, status="unmapped")
            source = forward[0]
            if "start" not in source or "start" not in backward[0] or not self._supported(source):
                return dict(out, status="unresolved_mapping")
            if source["id"] != backward[0]["id"]:
                return dict(out, status="different_coordinates")
            if self.references[a["reference"]]["alphabet"] != self.references[b["reference"]]["alphabet"]:
                return dict(out, status="incompatible_alphabets")
        if (source["start"], source["end"]) != (b["start"], b["end"]):
            return dict(out, status="different_coordinates")
        if source["orientation"] != b["orientation"]:
            return dict(out, status="unresolved_orientation")
        if a["kind"] != b["kind"] or a["system"] != b["system"]:
            return dict(out, status="different_descriptor")
        if a["kind"] in {"duplication", "translocation", "rearrangement"}:
            field = "segments" if a["kind"] == "rearrangement" else "destination"
            if mapped or not a.get(field) or not b.get(field):
                return dict(out, status="unresolved_structure")
            if _structure(a) != _structure(b):
                return dict(out, status="different_descriptor")
        if any(c[s]["type"] != "literal" for c in (a, b) for s in ("before", "after")):
            return dict(out, status="unresolved_state")
        if any(a[k] != b[k] for k in ("before", "after")):
            return dict(out, status="different_descriptor")
        return dict(out, status="compatible" if mapped else "equal_descriptor")

    def _deltas(self, left, right):
        # A representative labels an equivalence class, never a historical occurrence.
        groups, unresolved = defaultdict(list), []
        for k in sorted(left | right):
            c = self.changes[k]
            if ((c["kind"] in {"duplication", "translocation"} and "destination" not in c) or
                    (c["kind"] == "rearrangement" and "segments" not in c)):
                unresolved.append(k)
                continue
            key = (c["reference"], c["system"], c["start"], c["end"], c["orientation"],
                   c["kind"], c["before"]["value"], c["after"]["value"], _structure(c))
            groups[key].append(k)
        a = {ids[0] for ids in groups.values() if left.intersection(ids)}
        b = {ids[0] for ids in groups.values() if right.intersection(ids)}
        return dict(**_sets(a, b), members={ids[0]: ids for ids in groups.values()},
                    unresolved_structure=unresolved,
                    cross_reference=[self.equivalence(x, y) for x in sorted(a) for y in sorted(b)
                                     if self.changes[x]["reference"] != self.changes[y]["reference"]])

    def _between(self, a, b):
        return [r for r in self.relations
                if (r["from"] in a and r["to"] in b) or (r["to"] in a and r["from"] in b)]

    def compare(self, left_ids, right_ids):
        """Input lists are ordered hypotheses; decomposition forgets order and multiplicity."""
        left, right = self._ids(left_ids), self._ids(right_ids)
        a, b = self.compose(left), self.compose(right)
        changes = [{cid for ids in graph["occurrences"].values() for cid in ids} for graph in (a, b)]
        return dict(same_path=left == right, roots=_sets(left, right),
                    events=_sets(a["events"], b["events"]),
                    occurrences=_sets(a["occurrences"], b["occurrences"]),
                    deltas=self._deltas(*changes),
                    gaps=_sets(a["gaps"], b["gaps"]),
                    order_violations=[self._violations([[k] for k in path]) for path in (left, right)],
                    relations=self._between(set(left), set(right)),
                    constraints=[a["constraints"], b["constraints"]])

    def _violations(self, blocks):
        earlier, failures = set(), []
        for block in blocks:
            for k in block:
                for later in sorted(_reach(self.edges["precedes"], k) & earlier):
                    failures.append([k, later])
            earlier.update(block)
        return failures

    def path(self, tree_id, taxon_id):
        if tree_id not in self.trees:
            if not any(t["id"] == tree_id for t in self.doc["trees"]):
                raise ValueError(f"unknown tree: {tree_id}")
            self.trees[tree_id] = Tree(self.doc, tree_id)
        tree = self.trees[tree_id]
        if taxon_id not in tree.tips:
            raise ValueError(f"unsampled taxon: {taxon_id}")
        nodes = tree.path(tree.tips[taxon_id])
        blocks = {n: [] for n in nodes[1:]}
        material = {k:e["organisms"] for k,e in self.events.items() if taxon_id in e["taxa"] and "organisms" in e}
        scoped = {k for k, e in self.events.items() if taxon_id in e["taxa"] and k not in material}
        placements, uncertain, outside = [], [], []
        for p in sorted(self.doc["placements"], key=lambda p: p["id"]):
            if p["tree"] != tree_id or blocks.keys().isdisjoint(p["nodes"]):
                continue
            k = p["event"]
            if k not in scoped:
                outside.append(k)
                continue
            if p["mode"] != "stem" or self.events[k]["knowledge"] == "C":
                uncertain.append(p)
                continue
            placements.append(p)
            blocks[p["nodes"][0]].append(k)
        stem = sorted(p["event"] for p in placements)
        unplaced = scoped.difference(stem, (p["event"] for p in uncertain))
        network = [r for r in self.doc.get("reticulations", ())
                   if r["tree"] == tree_id and r["recipient"] in blocks]
        return dict(tree=tree_id, taxon=taxon_id, nodes=nodes, branches=blocks,
                    stem=stem, placements=placements, uncertain=uncertain,
                    out_of_scope=sorted(outside), unplaced=sorted(unplaced),
                    material_only=material,
                    reticulations=network, inheritance="unresolved" if network else "tree_projection",
                    constraints=self.constraints(stem), order_violations=self._violations(blocks.values()),
                    observations=[o for o in self.doc["observations"] if o["taxon"] == taxon_id])

    def _origins(self, between, paths):
        placements = {p["event"]: p for path in paths for p in path["placements"] + path["uncertain"]}
        origins = []
        for r in between:
            if r["predicate"] not in ORIGINS:
                continue
            x, y = r["from"], r["to"]
            conflicting = {s["id"] for s in between if s["predicate"] in {"possible_match","exclusive","competes"}
                           and {s["from"], s["to"]} == {x, y}}
            # Retain the actual supporting path, even if the intermediate events do not
            # occur in the two displayed branch histories.
            inherited = self.edges["inherits"]
            sx,sy = _reach(inherited,x)|{x}, _reach(inherited,y)|{y}
            common = sx & sy
            if common:
                for edge in self.relations:
                    if edge["predicate"] == "inherits" and edge["from"] in sx | sy and (
                            edge["to"] in common or _reach(inherited,edge["to"]) & common):
                        conflicting.add(edge["id"])
            supported = all(self._supported(row) for row in
                            (r, self.events[x], self.events[y], placements[x], placements[y]))
            status = "supported" if supported and not conflicting else "unresolved"
            origins.append(dict(r, status=status, conflicts=sorted(conflicting), shared_sources=sorted(common),
                                both_stem=all(placements[k]["mode"] == "stem" for k in (x, y))))
        return origins

    def compare_taxa(self, tree_id, left_taxon_id, right_taxon_id):
        paths = [self.path(tree_id, t) for t in (left_taxon_id, right_taxon_id)]
        sets = _sets(*(p["stem"] for p in paths))
        tree = self.trees[tree_id]
        mrca = tree.mrca([left_taxon_id, right_taxon_id])
        scoped = [set(p["stem"]) | {q["event"] for q in p["uncertain"]
                                   if self.events[q["event"]]["knowledge"] != "C"} for p in paths]
        between = self._between(scoped[0] - scoped[1], scoped[1] - scoped[0])
        candidates = []
        for key in sets["shared"]:
            event = self.events[key]
            placement = next(p for p in paths[0]["placements"] if p["event"] == key)
            flags = []
            if left_taxon_id == right_taxon_id:
                flags.append("same_tip")
            if any(p["reticulations"] for p in paths):
                flags.append("network")
            if not self._supported(event) or not self._supported(placement):
                flags.append("challenged")
            if any(key in pair for p in paths for pair in p["order_violations"]):
                flags.append("order_conflict")
            for r in self._between({key}, scoped[0] | scoped[1]):
                if r["predicate"] in {"exclusive", "competes"}:
                    flags.append(r["id"])
            effects = [[r for r in self.relations if r["predicate"] in EFFECTS
                        and r["to"] == key and r["from"] in group] for group in scoped]
            candidates.append(dict(event=key, placement=placement["id"], node=placement["nodes"][0],
                                   on_mrca_stem=placement["nodes"][0] == mrca,
                                   knowledge=event["knowledge"], evidence=event["evidence"],
                                   status="unresolved" if flags else "candidate", flags=sorted(flags),
                                   terminal_retention="unknown", effects=effects))
        return dict(**sets, paths=paths, mrca=mrca, synapomorphy_candidates=candidates,
                    independent_origins=self._origins(between, paths), relations=between)
