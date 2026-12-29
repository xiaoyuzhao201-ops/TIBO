"""G66. Cross study eligibility with reference omission at the source of each vote."""

import argparse
import gzip
from collections import defaultdict
from hashlib import sha256
from itertools import groupby
from pathlib import Path

from .benchmark import deliver
from .boundary_input import LAYERS, STUDY, Design
from .boundary_logic import Framework
from .boundary_scores import flags, read_profiles
from .early_decisions import source
from .marker_logic import partition, simultaneous, totals
from .marker_results import endpoints
from .placement_dp import bits
from .reference_results import apply, cohorts
from .systematics import dump, ensure, rows, tsv

HOME = STUDY / "g66"
VERSION = "g20261229.66"
SOURCES = {"z24-loci": 1, "onekp-loci": 2, "chen-loci": 4}
PAIRS = (3, 5, 6)


def inputs(g, name, folder="results"):
    path = STUDY / f"g{g}" / folder
    if g == 46:
        digest = next(
            r["sha256"] for r in rows(path / "manifest.tsv") if r["file"] == name
        )
        raw = (path / name).read_bytes()
        ensure(
            sha256(gzip.decompress(raw) if name.endswith(".gz") else raw).hexdigest()
            == digest,
            name,
        )
        return rows(path / name)
    return rows(source(path, name))


def source_mask(support):
    """The same literal may have more than one witness in the same source."""
    ensure(all(x >= 0 for x in support), "negative support")
    return sum((1 << j) for j, x in enumerate(support) if x)


def source_changes(d):
    # The reference may be shared between studies. Change all affected rows first.
    initial = {}
    counts = defaultdict(lambda: [0, 0, 0])
    for n, p, q, u, _, _, _, v, _, v0, _, v1 in read_profiles():
        key = (p, n, u, q)
        ensure(key not in initial, "duplicate profile")
        initial[key] = bool(flags(q, v, v0, v1) & 3)
        if initial[key]:
            counts[n, d.block[u], q][SOURCES[p].bit_length() - 1] += 1
    original = {k: source_mask(c) for k, c in counts.items()}
    changes = []
    previous = ""
    for anchor, group in groupby(
        inputs(54, "changes.tsv.gz", "scores"), lambda r: r["anchor"]
    ):
        ensure(previous < anchor and anchor in d.anchor, "withdrawal order")
        previous = anchor
        seen = set()
        delta = defaultdict(lambda: [0, 0, 0])
        for r in group:
            p, n, u, q = key = tuple(
                r[k] for k in ("panel", "node", "unit", "question")
            )
            ensure(key not in seen and key in initial, "invalid replacement")
            seen.add(key)
            after = bool(flags(q, r["vote"], r["half0"], r["half1"]) & 3)
            if after != initial[key]:
                delta[n, d.block[u], q][SOURCES[p].bit_length() - 1] += (
                    after - initial[key]
                )
        for k, ds in sorted(delta.items()):
            before = original.get(k, 0)
            after = source_mask([a + b for a, b in zip(counts[k], ds, strict=True)])
            if before != after:
                changes.append((anchor, k, before, after))
    return original, changes


def previous_results(layer):
    def collect(g, filters):
        selected = {}
        for r in inputs(g, "identity.tsv.gz" if g != 46 else "recovery.tsv.gz"):
            if r["layer"] == layer and all(r[k] == v for k, v in filters.items()):
                ensure(r["node"] not in selected, "repeated identity")
                selected[r["node"]] = r
        return selected

    g46 = collect(46, {"panel": "g40", "policy": "split_deferred"})
    g49 = collect(49, {})
    g54 = collect(54, {"policy": "split"})
    old = {
        r["node"]: r["id"]
        for r in inputs(40, "new.tsv.gz")
        if r["layer"] == layer and r["policy"] == "split_deferred"
    }
    ensure(old.keys() == g46.keys(), "G46 set changed")
    for n, key in old.items():
        ensure(key == g46[n]["member"] == g49[n]["original"] == g54[n]["original"], n)
    return old, g46, g49, g54


def evaluate(frame, mask, base, updates, anchors, original, old_studies, ref, out):
    layer = frame.layer
    active = {
        (frame.id[n, b], "in" if q == "I" else "out")
        for (n, b, q), v in base.items()
        if v & mask and (n, b) in frame.id
    }
    edits = defaultdict(list)
    for a, (n, b, q), before, after in updates:
        if (n, b) in frame.id and bool(before & mask) != bool(after & mask):
            bit = 1 if q == "I" else 2
            edits[a].append(
                (n, b, bit if before & mask else 0, bit if after & mask else 0)
            )
    sets, members = cohorts(anchors, edits)
    size = len(sets)
    universe = (1 << size) - 1
    demands = apply(frame, active, sets)
    clashes, withheld, yes, no = simultaneous(frame.closure, demands, universe)
    conflicts = totals(clashes.values(), size)
    requests = totals(demands.values(), size)
    skipped = totals(withheld.values(), size)
    hard = sum(1 << i for i, c in enumerate(conflicts) if not c)
    inverse = {a: i for i, group in members.items() for a in group}
    if mask == 7:
        check = {
            r["anchor"]: r
            for r in inputs(54, "solutions.tsv.gz")
            if r["layer"] == layer and r["policy"] == "split"
        }
        ensure(set(inverse) == set(check), "reference set")
        for a, i in inverse.items():
            ensure(
                (requests[i], conflicts[i], skipped[i])
                == tuple(
                    int(check[a][k]) for k in ("requests", "conflicts", "deferred")
                ),
                a,
            )
        prior = {
            r["anchor"]: int(r["index"])
            for r in inputs(54, "index.tsv.gz")
            if r["layer"] == layer and r["policy"] == "split"
        }
    baseline = next(
        r
        for r in inputs(46, "summary.tsv")
        if r["layer"] == layer
        and r["panel"] == "g40"
        and r["policy"] == "split"
        and int(r["mask"]) == mask
    )
    ensure(
        (int(baseline["requests"]), int(baseline["conflicts"]))
        == (requests[0], conflicts[0]),
        "study baseline",
    )
    tag = {"layer": layer, "mask": mask}
    # Each compressed class is exact for this layer and source mask only.
    ordinal = {a: i for i, a in enumerate(anchors)}
    for i, group in members.items():
        out["cohorts"].append(
            dict(
                **tag,
                index=i,
                anchors=",".join(str(ordinal[a]) for a in group if a) if i else "",
                count=len(group) - int(i == 0),
                requests=requests[i],
                conflicts=conflicts[i],
                deferred=skipped[i],
            )
        )

    def number(s):
        return sum(len(members[i]) for i in bits(s)) - int(bool(s & 1))

    status = {}
    for n, key in sorted(original.items()):
        lost = changed = 0
        for s in partition(frame.indices[n], yes, no, universe):
            v = endpoints(frame, yes, no, n, s)
            if not v["unique"]:
                lost |= s
            elif v["low"] != key:
                changed |= s
            if v["unique"] and v["low"] != key:
                out["replaced"].append(
                    dict(**tag, node=n, replacement=v["low"], classes=format(s, "x"))
                )
        failure = lost | changed
        passes = not (failure & 1)
        ensure(
            passes == (str(mask) in old_studies[n]["masks"].split(",")),
            "G46 mismatch " + n,
        )
        if mask == 7:
            for s, k in ((lost, "loss_mask"), (changed, "change_mask")):
                expected = int(ref[n][k], 16)
                ensure(
                    not expected
                    and not s
                    or all(
                        bool(s & (1 << j)) == bool(expected & (1 << prior[a]))
                        for a, j in inverse.items()
                    ),
                    "G54 mismatch " + n,
                )
        witness = (
            next((a for a in anchors[1:] if failure & (1 << inverse[a])), "")
            if failure
            else ""
        )
        out["members"].append(
            dict(
                **tag,
                node=n,
                original=key,
                zero_same=int(passes),
                lost=number(lost),
                changed=number(changed),
                failed_hard_feasible=number(hard & failure),
                first=witness,
                loss_mask=format(lost, "x"),
                change_mask=format(changed, "x"),
            )
        )
        status[n] = passes, not failure, witness
    out["conditions"].append(
        dict(
            **tag,
            cases=len(anchors) - 1,
            classes=size,
            conflicts_zero=conflicts[0],
            hard_feasible=number(hard),
            zero_same=sum(x[0] for x in status.values()),
            all_same=sum(x[1] for x in status.values()),
        )
    )
    return status


def compute():
    d = Design()
    anchors = [""] + sorted(d.anchor)
    ensure(len(anchors) == 20476, "unexpected G10 register")
    base, updates = source_changes(d)
    out = defaultdict(list)
    out["anchors"] = [
        {"position": i, "anchor": a, "kew": d.anchor[a]}
        for i, a in enumerate(anchors)
        if i
    ]
    for layer in LAYERS:
        frame = Framework(d, layer)
        old, g46, g49, g54 = previous_results(layer)
        checks = {
            m: evaluate(frame, m, base, updates, anchors, old, g46, g54, out)
            for m in range(8)
        }
        for n, k in sorted(old.items()):
            reference = checks[7][n][1]
            studies = all(checks[m][n][0] for m in PAIRS)
            both = reference and studies
            joint = both and all(checks[m][n][1] for m in PAIRS)
            interaction = [
                m
                for m in PAIRS
                if reference and checks[m][n][0] and not checks[m][n][1]
            ]
            ensure(bool(both and not joint) == bool(both and interaction), "joint flag")
            out["groups"].append(
                {
                    "layer": layer,
                    "node": n,
                    "original": k,
                    "g49": int(g49[n]["diagnostic_invariant"]),
                    "g54": int(reference),
                    "g46": int(studies),
                    "separate": int(both),
                    "joint": int(joint),
                    "interactions": ",".join(map(str, interaction)),
                }
            )
            for m in interaction:
                out["interactions"].append(
                    {
                        "layer": layer,
                        "node": n,
                        "mask": m,
                        "all_separate": int(both),
                        "first": checks[m][n][2],
                    }
                )
        for m in (*PAIRS, "all"):
            selected = [r for r in out["groups"] if r["layer"] == layer]
            subset = PAIRS if m == "all" else (m,)

            def stage(r, j, checks=checks, subset=subset):
                return all(checks[s][r["node"]][j] for s in subset)

            out["summary"].append(
                {
                    "layer": layer,
                    "mask": m,
                    "base": len(old),
                    "reference": sum(r["g54"] for r in selected),
                    "studies": sum(stage(r, 0) for r in selected),
                    "separate": sum(r["g54"] * stage(r, 0) for r in selected),
                    "joint": sum(r["g54"] * stage(r, 1) for r in selected),
                    "with_g49": sum(
                        r["g49"] * r["g54"] * stage(r, 1) for r in selected
                    ),
                }
            )
        print(out["summary"][-1], flush=True)
    result = {
        k + (".tsv.gz" if k in {"members", "cohorts", "anchors"} else ".tsv"): tsv(v)
        for k, v in out.items()
    }
    result.setdefault("replaced.tsv", "layer\tmask\tnode\treplacement\tclasses\n")
    result.setdefault("interactions.tsv", "layer\tnode\tmask\tall_separate\tfirst\n")
    result["summary.json"] = dump(
        {
            "version": VERSION,
            "anchors": len(anchors) - 1,
            "changed_source_literals": len(updates),
            "scenarios": len(anchors) * 8 * len(LAYERS),
        }
    )
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--out",
        type=Path,
        help="Write a new directory. By default verify the saved tables.",
    )
    args = parser.parse_args()
    print(deliver(args.out or HOME / "results", compute(), args.out is None))
