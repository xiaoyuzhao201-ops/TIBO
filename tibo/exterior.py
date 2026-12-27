"""G25. Does the contrast between two sampled clades depend on distant tips?

The two topologies independently define the nearest exterior. No phylogenetic
label is used. See docs/research/148-local-exterior.md for the primary design.
"""

import argparse
import gzip
import json
from collections import Counter, defaultdict
from functools import lru_cache
from hashlib import sha256
from pathlib import Path

from . import ROOT
from .benchmark import ARCHIVE as G24
from .benchmark import CODES, SCOPE, deliver, registrations, sources
from .challenge import ROOT23 as G23
from .systematics import dump, ensure, rows

G25 = ROOT / "study/g25"
VERSION = "g20261227.25"
NAMES = ("base", "a", "b", "common", "fresh_a", "fresh_b")
FULL = SCOPE[0]
ABC = ("x", "z", "y")


@lru_cache(maxsize=18432)
def chunk(offset, v):
    return ",".join(str(8 * offset + j + 1) for j in range(8) if v & (1 << j))


def listed(m):
    """Kew indices in ascending order. Cache short runs in dense exterior sets."""
    return ",".join(
        chunk(i, x) for i, x in enumerate(m.to_bytes((m.bit_length() + 7) // 8, "little")) if x
    )


class Layers:
    """All members of each clade in the alignment of one specified sample panel."""

    def __init__(self, topology):
        self.parents = {}
        self.members = {}
        self.names = []
        for key, parent, mask in topology:
            ensure(
                key not in self.parents and (parent in self.parents if self.names else not parent),
                "expected one topologically ordered tree",
            )
            self.parents[key] = parent
            self.members[key] = mask
            self.names.append(key)
        for key in reversed(self.names[1:]):
            self.members[self.parents[key]] |= self.members[key]

    @classmethod
    def from_masks(cls, clades):
        direct = {j: clades.names[i] for i, kids in enumerate(clades.children) for j in kids}
        return cls(
            (k, direct.get(i, ""), clades.masks[i] if not clades.children[i] else 0)
            for i, k in enumerate(clades.names)
        )

    @classmethod
    def published(cls, study, pairs):
        """Include unpaired official tips in the topology with zero aligned weight."""
        with gzip.open(ROOT / "site/data" / (study + ".json.gz"), "rt", encoding="utf-8") as f:
            items = json.load(f)["rows"]
        aligned = {r["peer_sample"]: (int(r["right"]), int(r["left"])) for r in pairs}
        leaves = {}
        for _, _, sample, *_ in items:
            if sample:
                leaves[sample] = len(leaves) + 1
        ensure(all(leaves[s] == i for s, (i, _) in aligned.items()), "source tip order")
        table = cls(
            (k, items[p][1] if p >= 0 else "", 1 << (aligned[s][1] - 1) if s in aligned else 0)
            for p, k, s, *_ in items
        )
        ensure(table.members[table.names[0]].bit_count() == len(pairs), "publication registration")
        return table

    def nearest(self, group, d):
        """Only ancestor distance is used. No sampling is done at individual loci."""
        ensure(
            group in self.parents and not self.members[group] & d, "invalid starting group or exterior"
        )
        if not d:
            return "", 0
        cur = self.parents[group]
        while cur and not self.members[cur] & d:
            cur = self.parents[cur]
        ensure(cur, "missing exterior")
        return cur, self.members[cur] & d


class Queries:
    def __init__(self):
        self.ids = {}
        self.matrix = []
        self.comparisons = []

    def add(self, key, u, xyz, d):
        peer, policy = key
        x, z, y = xyz
        original = u & ~(x | z | y)
        ensure(
            x
            and z
            and y
            and not (x & z or x & y or z & y)
            and (x | z | y) & ~u == 0
            and not d & ~original,
            "bad regions",
        )
        tag = (*key, x, z, y, d)
        if tag in self.ids:
            return self.ids[tag]
        parts = [listed(v) for v in (x, z, y, d)]
        sig = sha256("|".join(parts).encode("ascii")).hexdigest()
        ref = "g25-" + sha256(f"{peer}|{policy}|{sig}".encode("ascii")).hexdigest()[:20]
        self.ids[tag] = ref
        mode = "include" if d.bit_count() < (original ^ d).bit_count() else "exclude"
        self.matrix.append(
            {
                "test": ref,
                "x": parts[0],
                "z": parts[1],
                "y": parts[2],
                "mode": mode,
                "d": parts[3] if mode == "include" else listed(original ^ d),
            }
        )
        self.comparisons.append(
            {
                "test": ref,
                "peer": peer,
                "policy": policy,
                "n": u.bit_count(),
                "x": x.bit_count(),
                "z": z.bit_count(),
                "y": y.bit_count(),
                "d": d.bit_count(),
                "signature": sig,
            }
        )
        return ref


def partition(a, b, u):
    return a & b & u, a & ~b & u, b & ~a & u, u & ~(a | b)


def shape(a, b, d):
    if not a or not b:
        return "both_empty" if not a and not b else "empty_a" if not a else "empty_b"
    if a == b:
        return "unchanged" if a == d else "same"
    if not a & b:
        return "disjoint"
    if (a & b) in (a, b):
        return "nested"
    return "partial"


def prepare(*, start=G23, reference=G24, registration=None):
    published, fitted, _, _ = sources()
    A, K = Layers.from_masks(fitted), Layers.from_masks(published)
    del published, fitted
    matching, universes = registration if registration is not None else registrations(start=start)
    trees = {k: Layers.published(k[0], matching[k]) for k in SCOPE if k != FULL}
    trees[FULL] = K
    cases = []
    index = Queries()

    def record(origin, node, branch, test, key, projected, aa=None, bb=None):
        # A and B identify the challenger and the published alternative.
        # Both use Kew coordinates. For G24 the alternative is always Kew.
        u = universes[key]
        B = K if origin == "g24" else trees[key]
        g, h = A.members[node], B.members[branch]
        x, z, y, d = partition(g, h, u)
        fresh_a, va = A.nearest(node, d)
        fresh_b, vb = B.nearest(branch, d)
        if origin == "g24":
            ancestor_a, a = aa
            ancestor_b, b = bb
            a &= u
            b &= u
        else:
            ancestor_a, a = fresh_a, va
            ancestor_b, b = fresh_b, vb
            for old in projected.split(","):
                ensure(
                    B.members[old] == h and B.nearest(old, d)[1] == b, "inconsistent contracted edge"
                )
        ensure((not a or a == va) and (not b or b == vb), "projection replaced a surviving neighbour")
        variants = d, a, b, a & b, va, vb
        ids = {k: index.add(key, u, (x, z, y), part) for k, part in zip(NAMES, variants, strict=True)}
        cases.append(
            dict(
                origin=origin,
                node=node,
                branch=branch,
                test=test,
                peer=key[0],
                policy=key[1],
                projected=projected,
                ancestor_a=ancestor_a,
                ancestor_b=ancestor_b,
                fresh_ancestor_a=fresh_a,
                fresh_ancestor_b=fresh_b,
                shape=shape(a, b, d),
                d=d.bit_count(),
                da=a.bit_count(),
                db=b.bit_count(),
                overlap=(a & b).bit_count(),
                remaining=(d & ~(a | b)).bit_count(),
                **ids,
            )
        )
        return x, z, y, d

    for trial in rows(start / "results/comparisons.tsv.gz"):
        if trial["primary"] != "1":
            continue
        arms = record(
            "g23",
            trial["node"],
            trial["branch"],
            trial["test"],
            (trial["peer"], trial["policy"]),
            trial["projected"],
        )
        ensure(
            [v.bit_count() for v in arms] == [int(trial[k]) for k in (*ABC, "d")], "G23 sample counts"
        )
    ensure(len(cases) == 2220, "G23 coverage")
    oldtests = {r["test"]: r for r in rows(reference / "inputs/comparisons.tsv.gz")}
    for r in rows(reference / "results/checks.tsv.gz"):
        node, branch = r["node"], r["branch"]
        full = universes[FULL] & ~(A.members[node] | K.members[branch])
        aa, bb = A.nearest(node, full), K.nearest(branch, full)
        for key, label in zip(SCOPE, CODES, strict=True):
            if not r[label]:
                continue
            arms = record("g24", node, branch, r[label], key, branch, aa, bb)
            original = oldtests[r[label]]
            ensure(
                [v.bit_count() for v in arms] == [int(original[k]) for k in (*ABC, "d")],
                "G24 sample counts",
            )
    ensure(
        len(cases) == 3580
        and len({(r["origin"], r["node"], r["branch"], r["test"]) for r in cases}) == len(cases),
        "wrong G25 scope",
    )
    ensure(len(set(index.ids.values())) == len(index.ids), "duplicate comparison ID")
    originals = {(r["origin"], r["test"]): r["base"] for r in cases}
    # Require actual identities, not just equal region counts.
    matrix = {r["test"]: r for r in index.matrix}
    for name, source in (("g23", start), ("g24", reference)):
        for r in rows(source / "inputs/matrix.tsv.gz"):
            key = (name, r["test"])
            if key not in originals:
                continue
            now = matrix[originals.pop(key)]
            ensure(
                not r["exclude"]
                and all(r[k] == now[k] for k in ABC)
                and now["mode"] == "exclude"
                and not now["d"],
                "different original question",
            )
    ensure(not originals, "missing original tests")
    return {
        "contexts": cases,
        "comparisons": index.comparisons,
        "matrix": index.matrix,
        "matching": [r for k in SCOPE for r in matching[k]],
    }


# Disjoint cells have identical X, Z, Y and additive visible D and direction counts.
def split_exterior(full, a, b, overlap):
    xyz = full[:3]
    ensure(xyz == a[:3] == b[:3] == overlap[:3], "different representatives of X,Z,Y")

    def without(x, y):
        return xyz + tuple(x[j] - y[j] for j in range(3, 8))

    only_a, only_b = without(a, overlap), without(b, overlap)
    rest = without(without(full, a), only_b)
    scale = xyz[0] * xyz[1] * xyz[2]
    for group in (overlap, only_a, only_b, rest):
        ensure(
            min(group) >= 0 and sum(group[4:]) == scale * group[3],
            "impossible four-region decomposition",
        )
    return only_a, only_b, rest


def sided(peer):
    return ("left",) if peer == "kew4" else ("left", "right")


class Transcript:
    """Keep compact bytes only. Expand individual per-locus series on demand."""

    def __init__(self, archive, folder, *, profiles=False):
        from .challenge import CELL, read_transcript
        from .systematics import check_file

        meta = json.loads((folder / "trials.json").read_text())
        ensure(meta["inputs"] == check_file(archive / "inputs/manifest.json"), "transcript version")
        expected = {
            r["panel"]: r["gzip_sha256"]
            for r in (
                json.loads(s)
                for s in (ROOT / "study/topologies/sources.jsonl").read_text().splitlines()
            )
        }
        keys = {"loci", "z24-loci", "z24-raw", "chen-loci", "onekp-loci"}
        ensure(meta["panels"] == {k: expected[k] for k in keys}, "unexpected input topology hash")
        groups = defaultdict(list)
        for r in rows(archive / "inputs/comparisons.tsv.gz"):
            groups[r["peer"], r["policy"]].append(r["test"])
        self.index = {}
        self.totals = 0
        for t in meta["trials"]:
            if t["profile"] != "main":
                ensure(profiles or archive in (G23, G24), "non-primary G25 profile")
                continue
            peer = t["peer"]
            which = t["side"]
            sides = ("left", "right") if which == "pair" else (which,)
            ensure(which == "pair" if peer == "nuclear" else which in sided(peer), "unexpected side")
            ensure(groups[peer, t["policy"]] == t["tests"], "trial tests not in ledger order")
            data = read_transcript(folder, t)
            width = len(t["tests"]) * CELL.size * len(sides)
            loci = tuple(t["loci"])
            ensure(
                len(set(loci)) == len(loci) > 0 and len(data) == width * len(loci), "trial dimensions"
            )
            for j, key in enumerate(t["tests"]):
                for i, side in enumerate(sides):
                    ensure((key, side) not in self.index, "repeated test in manifest")
                    self.index[key, side] = (data, (j * len(sides) + i) * CELL.size, width, loci)
                    self.totals += len(loci)
        ensure(
            set(self.index)
            == {(k, s) for (p, _), ids in groups.items() for k in ids for s in sided(p)},
            "missing primary comparisons",
        )

    def series(self, key, side):
        from .challenge import CELL

        data, start, width, _ = self.index[key, side]
        return [CELL.unpack_from(data, p) for p in range(start, len(data), width)]

    def order(self, key, side):
        return self.index[key, side][3]


def reconcile(cases, trial, former, source):
    """Test every base cell against the older study with the same regions."""
    n = 0
    v = 0
    for c in cases:
        if c["origin"] != source:
            continue
        for side in sided(c["peer"]):
            a, b = c["base"], c["test"]
            values = trial.series(a, side)
            ensure(
                trial.order(a, side) == former.order(b, side) and values == former.series(b, side),
                "old observations differ",
            )
            n += len(values)
            v += sum(all(row[:4]) for row in values)
    print(source, "original context rows, including reused observations", n, "measured", v, flush=True)


def measured(seq):
    return [i for i, r in enumerate(seq) if all(r[:4])]


def summary_subset(cells, places):
    """No fictitious zeros: use the chosen rows, with original parity retained."""
    from .challenge import measures, summarize

    data = [cells[i] for i in places]
    result = summarize(data)
    for j in (0, 1):
        n, v, *_ = measures([cells[i] for i in places if i % 2 == j])
        result["half" + str(j)] = v
        result["n" + str(j)] = n
    ensure(result["loci"] == result["usable"] == len(places), "subset must be measurable")
    return result


def group_id(row):
    return (
        "ctx-"
        + sha256("|".join(row[k] for k in ("base", "a", "b", "common")).encode()).hexdigest()[:20]
    )


CONTROL = ("only_a", "only_b", "rest", "base_on_a", "base_on_b", "base_shared", "a_shared", "b_shared")


def controls(trial, cases):
    from .challenge import summarize

    seen = {}
    for c in cases:
        context = group_id(c)
        choice = tuple(c[k] for k in ("base", "a", "b", "common"))
        if context in seen:
            ensure(choice == seen[context], "context collision")
            continue
        seen[context] = choice
        for side in sided(c["peer"]):
            ensure(len({trial.order(k, side) for k in choice}) == 1, "different locus orders")
            full, a, b, both = (trial.series(k, side) for k in choice)
            parts = list(
                zip(*(split_exterior(*row) for row in zip(full, a, b, both, strict=True)), strict=True)
            )
            ensure(len(parts) == 3, "partition")
            ia, ib = measured(a), measured(b)
            together = sorted(set(ia) & set(ib))
            results = [summarize(part) for part in parts]
            results.extend(
                (
                    summary_subset(full, ia),
                    summary_subset(full, ib),
                    summary_subset(full, together),
                    summary_subset(a, together),
                    summary_subset(b, together),
                )
            )
            for name, r in zip(CONTROL, results, strict=True):
                yield dict(context=context, side=side, view=name, **r)


def quantify(inputs, folder, prior=None, *, origins=(G23, G24)):
    from .challenge import summarize

    cases = list(rows(inputs / "contexts.tsv.gz"))
    trial = Transcript(inputs.parent, folder)
    if prior:
        for source, region, p in zip(("g23", "g24"), origins, prior, strict=True):
            reconcile(cases, trial, Transcript(region, p, profiles=True), source)
    raw = []
    for r in rows(inputs / "comparisons.tsv.gz"):
        key = r["test"]
        sizes = None
        for side in sided(r["peer"]):
            seq = trial.series(key, side)
            limits = tuple(int(r[k]) for k in ("x", "z", "y", "d"))
            ensure(
                all(max(v[i] for v in seq) <= limits[i] for i in range(4)),
                "region count exceeds capacity",
            )
            if r["peer"] == "nuclear":
                if side == "left":
                    sizes = [v[:4] for v in seq]
                else:
                    ensure(sizes == [v[:4] for v in seq], "unequal paired denominators")
            raw.append(dict(test=key, profile="main", side=side, **summarize(seq)))
    print(
        "Measured",
        sum(r["usable"] for r in raw),
        "of",
        trial.totals,
        "test × locus × panel cells",
        flush=True,
    )
    diagnostic = list(controls(trial, cases))
    print("Control summaries", len(diagnostic), flush=True)
    return {"evidence": raw, "controls": diagnostic}


def check_panels(claims, tests):
    from .challenge import index_evidence

    evidence = index_evidence(claims)
    for k, t in tests.items():
        sides = sided(t["peer"])
        panels = [evidence[k, "main", i] for i in sides]
        if t["peer"] == "nuclear":
            ensure(
                all(panels[0][v] == panels[1][v] for v in ("usable", "n0", "n1", "loci")),
                "unbalanced Z24 evidence",
            )
        if not int(t["d"]):
            ensure(all(r["usable"] == "0" for r in panels), "observable empty region")
    ensure(len(evidence) == sum(len(sided(r["peer"])) for r in tests.values()), "stale evidence")
    return evidence


def combined(outcomes):
    """Two nearest sets must both pass. Empty sets are not negative votes."""
    if "counter" in outcomes:
        return "counter"
    if "unavailable" in outcomes:
        return "unavailable"
    if "insufficient" in outcomes:
        return "insufficient"
    if not outcomes:
        return "not_tested"
    if set(outcomes) == {"supports"}:
        return "supports"
    return "open"


def interpret(inputs, data, *, start=G23, reference=G24):
    from .benchmark import verdict

    prior = {}
    for source, archive in (("g23", start), ("g24", reference)):
        for r in rows(archive / "results/evidence.tsv.gz"):
            if r["profile"] == "main":
                prior[source, r["test"], r["side"]] = r
    tests = {r["test"]: r for r in rows(inputs / "comparisons.tsv.gz")}
    evidence = check_panels(data["evidence"], tests)
    controls = {}
    for r in data["controls"]:
        k = (r["context"], r["view"], r["side"])
        ensure(k not in controls and r["view"] in CONTROL, "invalid control")
        ensure(int(r["usable"]) == int(r["n0"]) + int(r["n1"]) <= int(r["loci"]), "control size")
        controls[k] = r
    used = set()
    for c in rows(inputs / "contexts.tsv.gz"):
        control = group_id(c)
        sides = sided(c["peer"])
        views = {k: [evidence[c[k], "main", s] for s in sides] for k in NAMES}
        for side, r in zip(sides, views["base"], strict=True):
            ensure(
                dict(r, test=c["test"]) == prior[c["origin"], c["test"], side],
                "different baseline panel",
            )
        for field in CONTROL:
            views[field] = [controls[control, field, s] for s in sides]
            used.update((control, field, s) for s in sides)
        areas = {k: int(tests[c[k]]["d"]) for k in NAMES}
        areas.update(
            only_a=int(c["da"]) - int(c["overlap"]),
            only_b=int(c["db"]) - int(c["overlap"]),
            rest=int(c["remaining"]),
        )
        for j in range(len(sides)):
            p = {key: v[j] for key, v in views.items()}
            n = {k: int(r["usable"]) for k, r in p.items()}
            ensure(
                n["a"] == n["base_on_a"] <= n["base"]
                and n["b"] == n["base_on_b"] <= n["base"]
                and n["common"]
                <= n["a_shared"]
                == n["b_shared"]
                == n["base_shared"]
                <= min(n["a"], n["b"]),
                "matched control uses different loci",
            )
            for direction in ("xz", "xy", "yz", "unresolved"):
                vote = {k: int(r["count_" + direction]) for k, r in p.items()}
                ensure(
                    vote["a"] == vote["only_a"] + vote["common"]
                    and vote["b"] == vote["only_b"] + vote["common"]
                    and vote["base"] == sum(vote[k] for k in ("only_a", "only_b", "common", "rest")),
                    "non-additive exterior",
                )

        def read(k, v="vote", views=views, areas=areas):
            if areas.get(k) == 0:
                return "unavailable"
            return verdict(*(p[v] for p in views[k]))

        all_views = {k: read(k) for k in views}
        first, second = (combined([read(k, "half" + str(j)) for k in ("a", "b")]) for j in (0, 1))
        shape = c["shape"]
        active = int(any(0 < int(c[key]) < int(c["d"]) for key in ("da", "db")))
        yield dict(
            origin=c["origin"],
            node=c["node"],
            branch=c["branch"],
            test=c["test"],
            context=control,
            peer=c["peer"],
            policy=c["policy"],
            shape=shape,
            contrast=active,
            **all_views,
            main=combined([all_views["a"], all_views["b"]]),
            first=first,
            second=second,
            fresh=combined([all_views["fresh_a"], all_views["fresh_b"]]),
            common_loci=combined([all_views["a_shared"], all_views["b_shared"]]),
        )
    ensure(used == controls.keys(), "orphaned control")


def select(before, records):
    status = Counter(r["main"] for r in records)
    count = len(records)
    changed = sum(int(r["contrast"]) for r in records)
    contrast = (
        "not_tested" if not records else "every" if changed == count else "some" if changed else "none"
    )
    full = combined([r["main"] for r in records])
    working = before["working"] == "1" and full != "counter"
    strict = before["strict"] == "1" and full in ("supports", "not_tested")
    both = bool(records) and all(r["first"] == r["second"] == "supports" for r in records)
    if before["working"] == "1":
        ensure(
            not any(r["base"] == "counter" for r in records), "unexpected previous contrary evidence"
        )
    if before["strict"] == "1":
        ensure(all(r["base"] == "supports" for r in records), "unresolved strict baseline")
    ensure(not strict or working, "selection layers not nested")
    return {
        "node": before["node"],
        "id": before["id"],
        "kew_cross": int(before["kew"] == "crossed"),
        "other_cross": before["other_cross"],
        "g24_working": before["working"],
        "g24_strict": before["strict"],
        "g11": before["g11"],
        "g11_pass": before["g11_pass"],
        "g23": sum(r["origin"] == "g23" for r in records),
        "g24": sum(r["origin"] == "g24" for r in records),
        "contexts": count,
        "distinct": len({r["context"] for r in records}),
        "changed": changed,
        "contrast": contrast,
        "main": full,
        "support": status["supports"],
        "counter": status["counter"],
        "missing": status["unavailable"],
        "few": status["insufficient"],
        "mixed": status["open"],
        "fresh": combined([r["fresh"] for r in records]),
        "joint": combined([r["common_loci"] for r in records]),
        "halves": int(both) if count else "",
        "working": int(working),
        "strict": int(strict),
    }


def products(inputs, data, *, start=G23, reference=G24, edition=VERSION):
    from .challenge import build_tree
    from .systematics.tree import Index

    results = list(interpret(inputs, data, start=start, reference=reference))
    grouped = defaultdict(list)
    for row in results:
        grouped[row["node"]].append(row)
    base = list(rows(reference / "results/decisions.tsv.gz"))
    decisions = [select(r, grouped.pop(r["node"], [])) for r in base]
    ensure(not grouped and len(results) == 3580 and len(decisions) == 20473, "incomplete G25 edition")
    tree = Index(
        {"id": r["node"], "parent": r["parent"], "sample": r["sample"], "label": r["id"]}
        for r in rows(start / "inputs/scaffold.tsv.gz")
    )
    out = {
        **data,
        "contexts": results,
        "decisions": decisions,
        "disputed": [r for r in decisions if r["contexts"]],
    }
    counts = {}
    for view in ("working", "strict"):
        keep = [r for r in decisions if r[view]]
        new = build_tree(tree, {r["node"] for r in keep})
        out[view] = [new.records[k] for k in new.pre]
        out[view + ".nwk"] = new.newick()
        counts[view] = {
            "nonroot": len(keep),
            "kew_cross": sum(r["kew_cross"] for r in keep),
            "other_cross": sum(int(r["other_cross"]) for r in keep),
            "both": sum(r["kew_cross"] and r["other_cross"] == "1" for r in keep),
            "direct": sum(bool(r["contexts"]) for r in keep),
            "root_fan": len(new.children[new.root]),
            "largest_fan": max(map(len, new.children.values())),
        }
    summary = {
        "version": edition,
        "terminals": 20475,
        "contexts": len(results),
        "unique_scopes": len({r["context"] for r in results}),
        "queries": len({r["test"] for r in data["evidence"]}),
        "records": sum(int(r["loci"]) for r in data["evidence"]),
        "usable": sum(int(r["usable"]) for r in data["evidence"]),
        "directions": dict(Counter(r["main"] for r in results)),
        "by_clade": dict(Counter(r["main"] for r in decisions if r["contexts"])),
        "treatments": counts,
    }
    cohorts = {
        "g23": {
            r["node"]
            for r in rows(start / "results/decisions.tsv.gz")
            if r["crossed"] == r["challenged"] == "1"
        },
        "g24": {r["node"] for r in base if r["kew"] == "crossed" and r["strict"] == "1"},
    }
    summary["cohorts"] = {}
    for name, keys in cohorts.items():
        group = [r for r in decisions if r["node"] in keys]
        summary["cohorts"][name] = {
            "n": len(group),
            "working": sum(r["working"] for r in group),
            "strict": sum(r["strict"] for r in group),
            "strict_halves": sum(r["strict"] and r["halves"] == 1 for r in group),
            "strict_g11_halves": sum(
                r["strict"] and r["halves"] == 1 and r["g11_pass"] == "1" for r in group
            ),
            "main": dict(Counter(r["main"] for r in group)),
        }
    out["summary.json"] = dump(summary)
    return out


def edition(root, cells=None, earlier=None, verify=True):
    inputs, results = root / "inputs", root / "results"
    if not verify:
        ensure(not root.exists() and cells, "build using --cells into a fresh directory")
    deliver(inputs, prepare(), verify)
    if cells:
        quantified = quantify(inputs, cells, earlier)
        data = {
            k: [{s: str(v) for s, v in row.items()} for row in seq] for k, seq in quantified.items()
        }
    else:
        ensure(not earlier, "to verify older transcripts, also supply --cells")
        data = {k: list(rows(results / (k + ".tsv.gz"))) for k in ("evidence", "controls")}
    product = products(inputs, data)
    deliver(results, product, verify)
    print(product["summary.json"], end="")


def find(root, target, branch=None, policy=None):
    def table(d, name):
        return rows(root / d / (name + ".tsv.gz"))

    hit = [r for r in table("results", "decisions") if target in (r["id"], r["node"])]
    ensure(len(hit) == 1, "provide a G10 or TIBO group ID")
    current = hit[0]
    contexts = [
        r
        for r in table("inputs", "contexts")
        if r["node"] == current["node"]
        and (not branch or r["branch"] == branch)
        and (not policy or r["policy"] == policy)
    ]
    if branch or policy:
        ensure(contexts, "no direct comparison for the requested branch or policy")
    codes = {c[k] for c in contexts for k in NAMES}
    controls = {group_id(c) for c in contexts}
    selected = {(c["node"], c["branch"], c["test"]) for c in contexts}
    return {
        "version": VERSION,
        "decision": current,
        "contexts": contexts,
        "comparisons": [
            r for r in table("results", "contexts") if (r["node"], r["branch"], r["test"]) in selected
        ],
        "evidence": [r for r in table("results", "evidence") if r["test"] in codes],
        "controls": [r for r in table("results", "controls") if r["context"] in controls],
    }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("ID", nargs="?")
    p.add_argument("--root", type=Path, default=G25)
    p.add_argument("--branch", help="restrict query to one original opponent")
    p.add_argument("--policy", choices=("all", "same_unit", "literal_runs"))
    p.add_argument("--cells", type=Path)
    p.add_argument("--earlier", type=Path, nargs=2, metavar=("G23", "G24"))
    actions = p.add_mutually_exclusive_group()
    actions.add_argument("--prepare", type=Path, metavar="NEW_INPUTS")
    actions.add_argument("--build", type=Path, metavar="NEW_EDITION")
    actions.add_argument("--verify", action="store_true")
    args = p.parse_args()
    if args.prepare:
        print(dump(deliver(args.prepare, prepare())))
    elif args.build or args.verify:
        edition(args.build or args.root, args.cells, args.earlier, args.verify)
    elif args.ID:
        print(dump(find(args.root, args.ID, args.branch, args.policy)), end="")
    else:
        p.print_help()


if __name__ == "__main__":
    main()
