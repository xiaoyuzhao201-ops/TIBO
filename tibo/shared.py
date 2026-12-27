"""G28. Which full sets of original records work under every selected condition?

The primary release uses 18 historical trees, only their G27-displayed
nontrivial projections, and the common 22,005-unit registration.
"""

import argparse
import gzip
from collections import Counter, defaultdict
from hashlib import sha256
from pathlib import Path

from .benchmark import deliver
from .common import ARCHIVE, DEFAULT, SCOPES, VERSION, Analysis, Universe, indices
from .extensions import LAYERS, POLICIES, Target
from .registry import Registry, hierarchy
from .systematics import dump, ensure, rows, tsv
from .systematics.compare import signature
from .systematics.tree import Index

RESULTS = ARCHIVE / "results"
REFERENCE = ARCHIVE / "independent"


def canonical(scene, results):
    """Produce a hashed record stream identical to the independent specification."""
    return tsv(scene.canonical(k, results[k]) for k in scene.a.names).encode("ascii")


def compare_stream(scene, answers, ref, scratch=None):
    name = scene.name
    layer = scene.a.layer
    condition = 1 + POLICIES.index(scene.policy)
    data = canonical(scene, answers)
    units = len((scene.u.current if scene.both else scene.u.db.registrations[scene.regs[0]]).units)
    report = {
        "scope": name,
        "condition": condition,
        "level": layer,
        "trees": len(scene.views),
        "both": int(scene.both),
        "units": units,
        "blocks": scene.atoms,
        "targets": len(answers),
        "none": sum(not z.ways for z in answers.values()),
        "one": sum(z.ways == 1 for z in answers.values()),
        "many": sum(z.ways > 1 for z in answers.values()),
        "one_unshown": sum(z.ways == 1 and not z.shown for z in answers.values()),
        "many_unshown": sum(z.ways > 1 and not z.shown for z in answers.values()),
        "sha256": sha256(data).hexdigest(),
    }
    for key, v in ref.items():
        ensure(
            str(report[key]) == v,
            f"independent check failed for {name} {layer} {condition} {key}: {report[key]} != {v}",
        )
    file = f"{name}-{condition}-{layer}.tsv.gz"
    if name == DEFAULT:
        ensure(gzip.decompress((REFERENCE / file).read_bytes()) == data, "different primary tables")
    if scratch:
        with (
            (scratch / file).open("xb") as f,
            gzip.GzipFile(filename="", mode="wb", fileobj=f, mtime=0, compresslevel=4) as z,
        ):
            z.write(data)
    return report


def verify_refutations(scene, answers):
    """Validate every step as a consequence of an original condition or registration."""
    expected = {k for k, v in answers.items() if not v.ways}
    paths = defaultdict(list)
    for row in rows(REFERENCE / "certificates.tsv"):
        if (row["level"], int(row["condition"])) == (scene.a.layer, 1 + POLICIES.index(scene.policy)):
            paths[row["target"]].append(row)
    ensure(paths.keys() == expected, "unexplained impossible target")
    for k, proof in paths.items():
        verify_path(scene, k, proof)
    return paths


def verify_path(scene, k, proof):
    tips = scene.h.groups[k]
    db = scene.u.db
    ensure(len(proof) >= 2, "empty refutation")
    for i, r in enumerate(proof):
        x, y = r["from"], r["to"]
        source = r["origin"]
        old = r["reference"]
        ensure(
            x in db.records
            and y in db.records
            and r["node"] == scene.h.source[k]
            and r["target"] == k
            and i == int(r["step"])
            and int(r["hops"]) == len(proof) - 2
            and (i == 0 or x == proof[i - 1]["to"]),
            "broken record implication",
        )
        start, end = i == 0, i == len(proof) - 1
        relation = r["rule"]
        ensure(
            start == (relation in ("smaller", "anchor_in"))
            and end == (relation in ("anchor_out", "larger", "disjoint")),
            "unexpected implication direction",
        )
        if start or end:
            ensure(x == y, "incorrect endpoint")
        if relation in ("anchor_in", "anchor_out"):
            ensure(
                old == k and source == "target" and x in db.anchors and (x in tips) == start,
                "anchor proof",
            )
        elif relation == "unit":
            ensure(
                source in scene.regs
                and db.registrations[source].unit[x] == db.registrations[source].unit[y] == old,
                "not the same unit",
            )
        else:
            ensure(
                source in scene.views and old in scene.a.kept[scene.policy, source],
                "unavailable premise",
            )
            records = db.groups[old]
            pr = records & db.anchors
            if relation == "smaller":
                valid = bool(pr) and pr < tips and x in records
            elif relation == "larger":
                valid = tips < pr and x not in records
            elif relation == "disjoint":
                valid = bool(pr) and pr.isdisjoint(tips) and x in records
            elif relation == "pure":
                valid = not pr and x in records and y in records
            elif relation == "equal":
                valid = tips == pr and x not in records and y in records
            else:
                valid = False
            ensure(valid, "invalid old branch implication")


def extremes(scene, answers):
    """Check nesting and count disjoint targets competing for optional records.

    Earlier nodes in preorder are ancestors or disjoint. Store the earlier
    owners of each component in two bit sets, for required and possible use.
    """
    tree = scene.h.tree
    active = {}
    latest = {tree.root: ""}
    lineage = {"": 0}
    owners = [0] * len(scene.p.parts)
    obligatory = owners.copy()
    visited = []
    pairs = involved = 0
    example = {}
    examples = {}
    for k in tree.pre[1:]:
        if k not in answers:
            continue
        parent = latest[tree.parent[k]]
        answer = answers[k]
        if not answer.ways:
            latest[k] = parent
            continue
        low, high = answer.ends()
        latest[k] = k
        if parent:
            small, large = active[parent]
            ensure(not (low & ~small or high & ~large), "non-nested extrema")
        active[k] = (low, high)
        bit = 1 << len(visited)
        lineage[k] = lineage[parent] | bit
        block = 0
        for i in indices(low):
            block |= owners[i]
        competing = 0
        for i in indices(high):
            competing |= owners[i]
            block |= obligatory[i]
            owners[i] |= bit
        ensure(not (block & ~lineage[parent]), "a required block meets a disjoint maximum")
        for i in indices(low):
            obligatory[i] |= bit
        others = competing & ~lineage[parent]
        if others:
            pairs += others.bit_count()
            involved |= others | bit
            other = visited[(others & -others).bit_length() - 1]
            overlap = active[other][1] & high
            ensure(scene.h.groups[k].isdisjoint(scene.h.groups[other]) and overlap, "invalid overlap")
            if not example:
                example = {
                    "left": other,
                    "right": k,
                    "record": min(scene.u.raw(scene.p.unpack(overlap))),
                }
            examples[k] = other
            for j in indices(others):
                old = visited[j]
                if old not in examples:
                    examples[old] = k
        visited.append(k)
    ensure(len(examples) == involved.bit_count(), "missing upper conflict example")
    row = {
        "level": scene.a.layer,
        "condition": 1 + POLICIES.index(scene.policy),
        "targets": len(answers),
        "feasible": len(visited),
        "distinct_extrema": sum(1 + (lo != hi) for lo, hi in active.values()),
        "shown_sets": sum(len(r.shown) for r in answers.values()),
        "upper_conflicting_pairs": pairs,
        "upper_involved": involved.bit_count(),
    }
    (ref,) = [
        r
        for r in rows(REFERENCE / "bounds.tsv")
        if r["level"] == row["level"] and int(r["condition"]) == row["condition"]
    ]
    ensure(all(str(v) == ref[key] for key, v in row.items()), "different extremal comparisons")
    return row | {"example": example}, examples


class Catalog:
    """Encode variable bands as small reusable sets of additional G27 units."""

    def __init__(self, scene):
        self.universe = scene.u
        self.blocks = scene.p
        self.reg = scene.u.current
        self.extras = defaultdict(list)
        membership = {}
        for u in self.reg.extra:
            raw = scene.u.mask(self.reg.units[u])
            atom = self.blocks.touched(raw)
            ensure(atom and atom.bit_count() == 1, "new unit fractured")
            self.extras[atom.bit_length() - 1].append(u)
        self.moving = sum(1 << b for b in self.extras)
        self.unit_order = sorted(self.reg.units)
        for units in self.extras.values():
            for u in units:
                membership[u] = "b" + signature(units)
        self.ledger = [
            {
                "unit": u,
                "records": ",".join(sorted(self.reg.units[u])),
                "anchor": self.reg.anchor.get(u, ""),
                "block": membership.get(u, ""),
            }
            for u in self.unit_order
        ]
        self.seen = {}
        self.sets = {}
        self.claims = []
        self.base_members = {}
        self.summaries = {}
        self.trees = {}
        self.groups = {}
        self.final = []

    def store(self, atoms):
        mask = atoms & self.moving
        if mask not in self.seen:
            members = frozenset(u for i in indices(mask) for u in self.extras[i])
            k = "e" + signature(members)
            ensure(k not in self.sets, "new supplemental set ID collision")
            self.seen[mask] = k
            self.sets[k] = members
        return self.seen[mask]

    def check_raw(self, scene, k, mask, key):
        units = self.reg.touched(scene.h.groups[k]) | self.sets[key]
        raw = self.reg.expand(units)
        ensure(
            raw == scene.a.bundles[k] | scene.u.raw(self.blocks.unpack(mask)),
            "incorrect choice decomposition",
        )
        ensure("tbg" + signature(raw) == scene.identity(k, mask), "wrong record set")
        return units, len(raw)

    def include(self, scene, answers, counts, examples, paths):
        ensure(
            scene.p is self.blocks and scene.name == DEFAULT and scene.policy == "projected",
            "not the primary case",
        )
        h = scene.h
        layer = scene.a.layer
        groups = {}
        claim_for = {}
        all_bands = 0
        for k in scene.a.names:
            answer = answers[k]
            rec = scene.canonical(k, answer)
            rec.update(
                layer=layer,
                anchors=len(h.groups[k]),
                historical=",".join(answer.shown),
                min_units="",
                max_units="",
                min_records="",
                max_records="",
                bands="",
                conflict="",
                shared_unit="",
                hops="",
            )
            if answer.ways:
                slots = []
                for low, high in answer.bands:
                    x, y = self.store(low), self.store(high)
                    ensure((low ^ high) & ~self.moving == 0, "unanchored condition differs")
                    ensure(self.sets[x] <= self.sets[y], "wrong interval")
                    slots.append(x + "/" + y)
                rec["bands"] = ",".join(slots)
                all_bands += len(slots)
                lo, hi = answer.ends()
                first, rec["min_records"] = self.check_raw(scene, k, lo, self.store(lo))
                last, rec["max_records"] = self.check_raw(scene, k, hi, self.store(hi))
                rec["min_units"], rec["max_units"] = len(first), len(last)
                if k in examples:
                    other = examples[k]
                    m = hi & answers[other].ends()[1] & self.moving
                    ensure(m, "no common optional block")
                    rec["conflict"] = scene.h.source[other]
                    rec["shared_unit"] = min(self.extras[(m & -m).bit_length() - 1])
                if answer.ways == 1:
                    ensure(
                        first == last and rec["low"] == rec["high"] and rec["low"] not in groups,
                        "repeated group",
                    )
                    groups[rec["low"]] = first
                    claim_for[rec["low"]] = rec
            else:
                rec["hops"] = len(paths[k]) - 2
            self.claims.append(rec)
        tree = Index(hierarchy(self.reg.root, self.reg.units, groups))
        ensure(set(tree.leaf) == self.reg.units.keys(), "sample count")
        for key, collection in groups.items():
            ensure(frozenset(tree.descendants(key)) == collection, "full tree reconstruction mismatch")
            row = tree.records[key]
            row["source"] = claim_for[key]["node"]
            row["target"] = claim_for[key]["target"]
            row["shown"] = claim_for[key]["shown"]
        self.trees[layer] = tree
        self.groups[layer] = claim_for
        self.summaries[layer] = dict(
            **counts,
            units=len(tree.leaf),
            records=len(self.reg.unit),
            one=len(groups),
            many=counts["feasible"] - len(groups),
            none=counts["targets"] - counts["feasible"],
            unique_previously_shown=sum(bool(v["shown"]) for v in claim_for.values()),
            intervals=all_bands,
            root_fan=len(tree.children[tree.root]),
            largest_fan=max(map(len, tree.children.values())),
        )

    def compare_trees(self):
        tests = {name: Target(tree) for name, tree in self.trees.items()}
        moves = []
        for name, other in (LAYERS, LAYERS[::-1]):
            source = tests[name]
            destination = tests[other]
            for k in sorted(source.groups):
                raw = source.groups[k]
                kind, found, conflicts = destination.classify(raw)
                ensure(
                    kind in ("exact", "compatible", "crossing") and (not found or k == found),
                    "other tree",
                )
                rec = self.groups[name][k]
                moves.append(
                    {
                        "layer": name,
                        "id": k,
                        "node": rec["node"],
                        "target": rec["target"],
                        "against": other,
                        "relation": kind,
                        "opponents": ",".join(conflicts),
                    }
                )
        return moves

    def tables(self, reports):
        reference = sorted(
            reports,
            key=lambda r: (list(SCOPES).index(r["scope"]), -r["condition"], LAYERS.index(r["level"])),
        )
        ensure(tsv(reference) == (REFERENCE / "canonical.tsv").read_text(), "incomplete report")
        moves = self.compare_trees()
        summary = {
            "version": VERSION,
            "condition": "projected",
            "scope": DEFAULT,
            "layers": self.summaries,
        }
        by_target = {l: {r["target"]: r for r in self.claims if r["layer"] == l} for l in LAYERS}
        working, strict = (by_target[k] for k in LAYERS)
        summary["cross_layer"] = {
            layer: dict(Counter(r["relation"] for r in moves if r["layer"] == layer))
            for layer in LAYERS
        }
        summary["shared_targets"] = dict(
            Counter(working[k]["status"] + "_to_" + r["status"] for k, r in strict.items())
        )
        summary["sets"] = len(self.sets)
        for k, r in strict.items():
            x = working[k]
            if x["status"] == "one":
                ensure(
                    r["status"] != "none" and int(r["ways"]) >= 1, "strict lost a working expression"
                )
            if x["status"] == r["status"] == "one":
                ensure(x["low"] == r["low"], "unique sets differ by layer")
        disputed = []
        for r in rows(ARCHIVE.parent / "g27/g25/results/disputed.tsv.gz"):
            q = {
                k: r[k]
                for k in ("node", "id", "kew_cross", "other_cross", "g11_pass", "main", "halves")
            }
            for layer in LAYERS:
                d = by_target[layer].get(r["id"])
                ensure(bool(d) == (r[layer] == "1"), "missing dispute")
                q[layer] = d["status"] if d else "outside_layer"
                q[layer + "_unique"] = d["low"] if d and d["status"] == "one" else ""
            disputed.append(q)
        summary["disputed"] = {layer: dict(Counter(d[layer] for d in disputed)) for layer in LAYERS}
        table = {
            "claims": self.claims,
            "units": self.ledger,
            "sets": [
                {"key": k, "n": len(units), "units": ",".join(sorted(units))}
                for k, units in sorted(self.sets.items())
            ],
            "comparisons": moves,
        }
        table["disputed.tsv"] = tsv(disputed)
        table["summary.json"] = dump(summary)
        for name, tree in self.trees.items():
            table[name] = [
                {
                    "id": k,
                    "parent": tree.parent[k],
                    "sample": tree.records[k]["sample"],
                    "source": tree.records[k].get("source", ""),
                    "target": tree.records[k].get("target", ""),
                    "shown": tree.records[k].get("shown", ""),
                }
                for k in tree.pre
            ]
            table[name + ".nwk"] = tree.newick()
        return table


def compute(scratch=None):
    u = Universe(Registry())
    refs = {(r["scope"], r["level"], int(r["condition"])): r for r in rows(REFERENCE / "canonical.tsv")}
    reports = []
    primary = None
    if scratch:
        scratch.mkdir(parents=True, exist_ok=False)
    for layer in LAYERS:
        job = Analysis(u, layer, SCOPES)
        for number, policy in enumerate(POLICIES, 1):
            for name in SCOPES:
                scene = job.scenario(name, policy)
                answers = {k: scene.classify(k) for k in job.names}
                reports.append(compare_stream(scene, answers, refs.pop((name, layer, number)), scratch))
                if name == DEFAULT:
                    paths = verify_refutations(scene, answers)
                    counts, examples = extremes(scene, answers)
                    if policy == "projected":
                        if primary is None:
                            primary = Catalog(scene)
                        primary.include(scene, answers, counts, examples, paths)
            print(layer, policy, len(SCOPES), "scopes verified", flush=True)
        job._identity.cache_clear()
        del answers, scene, job
    ensure(not refs and len(reports) == 144, "different number of comparisons")
    return primary.tables(reports)


def variant(layer, scope, condition, query, details=False):
    """Recompute a control from its own registrations, down to tbm members."""
    u = Universe(Registry())
    analysis = Analysis(u, layer, (scope,), (condition,))
    scene = analysis.scenario(scope, condition)
    keys = [k for k in analysis.names if query in (k, analysis.h.source[k])]
    ensure(len(keys) == 1, "expected a tbc or i10 identifier in the requested layer")
    k = keys[0]
    answer = scene.classify(k)
    result = dict(
        version=VERSION,
        layer=layer,
        scope=scope,
        condition=condition,
        registrations=scene.regs,
        views=scene.views,
        **scene.canonical(k, answer),
    )
    result["historical_solutions"] = answer.shown
    intervals = []
    for lower, upper in answer.bands:
        item = {
            "minimum": scene.identity(k, lower),
            "maximum": scene.identity(k, upper),
            "choice_blocks": (lower ^ upper).bit_count(),
        }
        if details:
            item.update(
                required=sorted(analysis.bundles[k] | u.raw(scene.p.unpack(lower))),
                options=[sorted(u.raw(scene.p.parts[j])) for j in indices(upper ^ lower)],
            )
        intervals.append(item)
    result["record_intervals"] = intervals
    return result


def main():
    from .placements import Positions

    ap = argparse.ArgumentParser(description=__doc__)
    mode = ap.add_mutually_exclusive_group(required=True)
    mode.add_argument("--verify", action="store_true", help="recompute all 144 comparison tables")
    mode.add_argument("--build", type=Path, metavar="NEW_DIRECTORY")
    mode.add_argument("--summary", action="store_true")
    mode.add_argument(
        "--joint", type=Path, metavar="TSV", help="joint requests with columns target, action, member"
    )
    mode.add_argument("query", nargs="?", help="i10 or tbc group, or primary tbg, tbu, tbm or sample")
    ap.add_argument("--export", type=Path, help="also write all 144 tables to a new directory")
    ap.add_argument("--layer", choices=LAYERS)
    ap.add_argument("--condition", choices=POLICIES)
    ap.add_argument("--scope", choices=SCOPES)
    ap.add_argument("--include", "--with", action="append", default=[], metavar="MEMBER")
    ap.add_argument("--exclude", "--without", action="append", default=[], metavar="MEMBER")
    ap.add_argument("--members", action="store_true", help="list record IDs and complete choices")
    a = ap.parse_args()
    if a.export and not (a.verify or a.build):
        ap.error("--export requires --verify or --build")
    if (
        not a.query
        and not a.joint
        and any((a.members, a.include, a.exclude, a.scope, a.layer, a.condition))
    ):
        ap.error("query options require a group or sample ID")
    if a.build or a.verify:
        deliver(a.build or RESULTS, compute(a.export), a.verify)
        print(VERSION, "verified" if a.verify else "written", a.build or RESULTS)
        return
    if a.summary:
        print((RESULTS / "summary.json").read_text(), end="")
        return
    layer = a.layer or "working"
    policy = a.condition or "projected"
    scope = a.scope or DEFAULT
    try:
        if a.joint:
            if a.include or a.exclude or scope != DEFAULT or policy != "projected":
                ap.error("--joint requires primary conditions and takes constraints from TSV")
            requests = list(rows(a.joint))
            ensure(
                requests and set(requests[0]) == {"target", "action", "member"},
                "expected target, action, member in a non-empty TSV",
            )
            result = Positions(layer).joint(
                [(r["target"], r["action"], r["member"]) for r in requests], a.members
            )
        elif scope == DEFAULT and policy == "projected":
            result = Positions(layer).inspect(a.query, a.include, a.exclude, a.members)
        else:
            if a.include or a.exclude:
                ap.error("membership filters require the primary scope and condition")
            result = variant(layer, scope, policy, a.query, a.members)
    except ValueError as error:
        ap.error(str(error))
    print(dump(result), end="")


if __name__ == "__main__":
    main()
