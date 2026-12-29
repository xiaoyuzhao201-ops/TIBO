"""G77. Reproject paired research/reference withdrawals into the G62 slice."""

import argparse
from collections import Counter, defaultdict
from dataclasses import replace
from hashlib import sha256
from itertools import combinations
from math import prod
from pathlib import Path

from . import ROOT
from .boundary_input import FOCUS, LAYERS, Design
from .boundary_logic import Framework
from .boundary_scores import flags, read_profiles
from .character import ROOTS, compact
from .histories import slices
from .joint_withdrawal import SOURCES, inputs
from .marine_projection import coding
from .placement_input import products
from .reference_spaces import localize, specialize
from .resolution_unique import distinct
from .systematics import dump, ensure, tsv

HOME = ROOT / "study/g77"


def project():
    cases = list(inputs(66, "interactions.tsv"))
    targets = {r["first"] for r in cases}
    states = {
        (r["node"], int(r["mask"]), int(r["omit"])): r
        for r in inputs(66, "states.tsv.gz", "witness")
    }
    base = {l: s for (p, l, _), _, s, _ in products() if p == "g40"}
    old = slices()["g28_working"]
    d = Design()
    changes = defaultdict(dict)
    for r in inputs(54, "changes.tsv.gz", "scores"):
        if r["anchor"] in targets:
            key = tuple(r[k] for k in ("node", "panel", "question", "unit"))
            ensure(key not in changes[r["anchor"]], "repeated replacement")
            changes[r["anchor"]][key] = bool(
                flags(r["question"], r["vote"], r["half0"], r["half1"]) & 3
            )
    # Replace source-specific profiles first, aggregate to blocks last.
    supports = defaultdict(Counter)
    for n, p, q, u, record, tip, num, v, ne, e, no, o in read_profiles():
        item = n, d.block[u], "in" if q == "I" else "out"
        k = n, p, q, u
        truth = bool(flags(q, v, e, o) & 3)
        for a in ("", *sorted(targets)):
            ok = changes[a].pop(k, truth)
            if ok:
                supports[a][item] |= SOURCES[p]
    ensure(not any(changes.values()), "unexpected edits")
    for layer in LAYERS:
        frame = Framework(d, layer)
        inside = localize(frame, base[layer])
        for c in cases:
            if c["layer"] != layer:
                continue
            n = c["node"]
            for mask, omit in [(7, 0), (7, 1), (6, 0), (6, 1)]:
                anchor = c["first"] if omit else ""
                demands = {
                    (frame.id[k, b], sign)
                    for (k, b, sign), bits in supports[anchor].items()
                    if bits & mask and (k, b) in frame.id
                }
                hard = frame.closure.solve(demands)
                state = hard if hard.feasible else frame.closure.solve(demands, defer=True)
                lo, hi, ways = frame.bounds(n, state)
                expected = states[n, mask, omit]
                ensure(
                    (
                        len(hard.conflicts),
                        len(state.deferred),
                        ways,
                        d.group(d.core(n) | lo),
                        d.group(d.core(n) | hi),
                    )
                    == (
                        int(expected["conflicts"]),
                        int(expected["deferred"]),
                        int(expected["ways"]),
                        expected["low"],
                        expected["high"],
                    ),
                    "G66 mismatch",
                )
                key = {"layer": layer, "node": n, "mask": mask, "omit": omit, "reference": anchor}
                audit = {
                    "hard_feasible": int(hard.feasible),
                    "conflicts": len(hard.conflicts),
                    "deferred": len(state.deferred),
                    "ways": ways,
                }
                ensure(
                    not any(i in state.yes for i in frame.indices[FOCUS]), "infeasible focal root"
                )
                parts = [s for fixed, s in specialize(frame, state, inside, old)]
                ensure(
                    all(
                        (s.parent, s.blocks, s.anchors)
                        == (base[layer].parent, base[layer].blocks, base[layer].anchors)
                        for s in parts
                    ),
                    "backbone",
                )
                for a, b in combinations(parts, 2):
                    ensure(
                        any(set(x).isdisjoint(b.options[k]) for k, x in a.options.items()),
                        "overlap",
                    )
                if mask == 7 and not omit:
                    ensure(
                        len(parts) == 1 and parts[0].geometry() == base[layer].geometry(),
                        "baseline",
                    )
                yield key, audit, parts


def reduce_space(s, obs):
    # All omitted leaves can be inserted at any original node of this skeleton.
    spine = {s.root, "i10-n00236"}
    for n, p in s.parent.items():
        if p in spine and p != s.root:
            spine.add(n)
    hidden = {
        b
        for b, opts in s.options.items()
        if set(opts) == spine and len(s.blocks[b]) == 1 and s.blocks[b][0] not in obs
    }
    if not hidden:
        return s, 0, 0, 0
    ensure(
        all(set(v) <= spine or not set(v) & spine for v in s.options.values()),
        "mobile across skeleton",
    )
    ensure(
        all(p in spine or p not in s.parent for n, p in s.parent.items() if n in spine),
        "unconnected skeleton",
    )
    small = replace(
        s,
        blocks={b: v for b, v in s.blocks.items() if b not in hidden},
        options={b: v for b, v in s.options.items() if b not in hidden},
    )
    small.check()
    t = (
        sum(p in spine for p in s.anchors.values())
        + sum(len(s.blocks[b]) for b, v in small.options.items() if v[0] in spine)
        + sum(n not in spine and p in spine for n, p in s.parent.items())
    )
    ensure(s.count == small.count * len(spine) ** len(hidden), "layout factor")
    return small, len(hidden), t, len(spine)


def above(s):
    # Evaluate the root's stem message with a neutral sister, never adding an empirical record.
    key = ":boundary:"
    parents = {key: "", **s.parent}
    parents[s.root] = key
    other = replace(s, root=key, parent=parents, anchors={**s.anchors, ":neutral:": key})
    other.check()
    return other


def binary(s, obs, measure):
    from .resolution_domains import enumerate_trees

    if measure == "pairs":
        raw = enumerate_trees(s, obs, "1:1")[0]
        return {
            root: Counter({key: n for key, (n, i) in hist.items()}) for root, hist in raw.items()
        }
    return distinct((s, {}), obs, "1:1")


def restored(s, obs, measure):
    small, k, t, n = reduce_space(s, obs)
    old = binary(small, obs, measure)
    if not k:
        return old
    stem = binary(above(small), obs, measure)
    slots = 2 * t - 1 if measure == "trees" else 2 * t + n - 2
    total = prod(slots + 2 * i for i in range(k))
    alive = prod(slots + 2 * i - 1 for i in range(k))
    result = {}
    for root in ROOTS:
        ensure(sum(old[root].values()) == sum(stem[root].values()), "stem altered size")
        result[root] = Counter(
            {
                key: old[root][key] * alive + stem[root][key] * (total - alive)
                for key in old[root].keys() | stem[root].keys()
            }
        )
    return result


def histograms(s, obs):
    from .placement_dp import score

    hard = score(s, obs, "1:1")[0]
    data = {
        "placements": {
            root: Counter({key: n for key, (n, i) in hist.items()}) for root, hist in hard.items()
        }
    }
    for label in ("pairs", "trees"):
        data[label] = restored(s, obs, label)
    for root in ROOTS:
        tree, pair = data["trees"][root], data["pairs"][root]
        ensure(tree.keys() == pair.keys() and tree <= pair, "binary support")
    return {
        (measure, root): Counter({(score, compact(opts)): n for (score, opts), n in table.items()})
        for measure, by_root in data.items()
        for root, table in by_root.items()
    }


def extension(a, b):
    return all(set(a.options[k]) <= set(v) for k, v in b.options.items())


def panels(projections):
    # Every case here consists of one product; abort rather than treating regions as independent.
    case_rows = []
    domains = {}
    for key, meta, parts in projections:
        (s,) = parts
        profile = next((p for p, v in domains.items() if s.geometry() == v.geometry()), "")
        if not profile:
            profile = "d" + str(len(domains) + 1)
            domains[profile] = s
        case_rows.append({**key, **meta, "profile": profile, "placements": s.count})
    ensure(len(domains) == 5 and len(case_rows) == 12, "unexpected G66 geometry")
    a, b = domains["d2"], domains["d3"]
    changes = [k for k in a.options if a.options[k] != b.options[k]]
    ensure(changes == ["b651e9a69b6e6eaf86eff"], "different focal change")
    (k,) = changes
    for op, tag in ((set.union, "union"), (set.intersection, "intersection")):
        choices = op(set(a.options[k]), set(b.options[k]))
        domains[tag] = replace(
            a, options={**a.options, k: tuple(n for n in a.parent if n in choices)}
        )
        domains[tag].check()
    for small, big in [("d1", "intersection"), ("d4", "d5")]:
        ensure(extension(domains[small], domains[big]), "nonmonotone baseline")
    return case_rows, domains


def compare(domains, data):
    for a, b in [("d1", "d2"), ("d1", "d3"), ("d2", "d3"), ("d4", "d5")]:
        for (measure, root), before in data[a].items():
            after = data[b][measure, root]
            if (a, b) == ("d2", "d3"):
                # One block differs. The tree union is exactly the image of the domain union.
                union = data["union"][measure, root]
                ensure(
                    before <= union and after <= union <= before + after, "union bounds"
                )
                shared = before + after - union
                restricted = data["intersection"][measure, root]
                ensure(
                    restricted <= shared and (measure == "trees" or shared == restricted),
                    "intersection",
                )
            else:
                ensure(before <= after, "lost old condition")
                shared = before
            n, m = sum(before.values()), sum(after.values())
            kept = sum(shared.values())
            keys = before.keys() | after.keys()
            different = sum(before[k] * m != after[k] * n for k in keys)
            yield {
                "before": a,
                "after": b,
                "measure": measure,
                "root": root,
                "old": n,
                "new": m,
                "shared": kept,
                "lost": n - kept,
                "added": m - kept,
                "prior_classes": len(before),
                "classes": len(after),
                "old_only": len(before.keys() - after.keys()),
                "new_only": len(after.keys() - before.keys()),
                "reweighted": different,
            }


def baseline(data):
    frozen = defaultdict(Counter)
    for r in inputs(62, "spectrum.tsv.gz"):
        if (
            r["panel"] == "g40"
            and not r["representative"]
            and r["treatment"] == "native"
            and r["cost"] == "1:1"
        ):
            for measure in ("pairs", "trees"):
                frozen[r["layer"], measure, r["root"]][int(r["score"]), r["optima"]] = int(
                    r[measure]
                )
    for r in inputs(42, "spectrum.tsv.gz"):
        if r["panel"] == "g40" and r["treatment"] == "native" and r["cost"] == "1:1":
            frozen[r["layer"], "placements", r["root"]][int(r["score"]), r["optima"]] = int(
                r["placements"]
            )
    for name, l in [("d1", "working"), ("d4", "strict")]:
        for (measure, root), hist in data[name].items():
            ensure(hist == frozen[l, measure, root], "G42/G62 mismatch")


def calculate(chen, projections=None):
    obs = coding(chen)
    scenarios, domains = panels(project() if projections is None else projections)
    outputs = {}
    positions = []
    scores = []
    for name, s in domains.items():
        for b, owners in s.options.items():
            positions.append(
                {
                    "profile": name,
                    "block": b,
                    "units": ",".join(s.blocks[b]),
                    "owners": ",".join(owners),
                }
            )
        outputs[name] = histograms(s, obs)
        for (measure, root), hist in outputs[name].items():
            for (cost, opts), n in sorted(hist.items()):
                scores.append(
                    {
                        "profile": name,
                        "measure": measure,
                        "root": root,
                        "score": cost,
                        "optima": opts,
                        "count": n,
                    }
                )
    baseline(outputs)
    return {
        "cases.tsv": tsv(scenarios),
        "domains.tsv": tsv(positions),
        "spectrum.tsv": tsv(scores),
        "comparisons.tsv": tsv(compare(domains, outputs)),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--chen", type=Path)
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    files = calculate(args.chen)
    files["manifest.json"] = dump({k: sha256(v.encode()).hexdigest() for k, v in files.items()})
    if args.out:
        args.out.mkdir(parents=True, exist_ok=False)
        for name, data in files.items():
            (args.out / name).write_bytes(data.encode())
    else:
        for name, data in files.items():
            ensure((HOME / "results" / name).read_bytes() == data.encode(), name)
    print(files["manifest.json"])
