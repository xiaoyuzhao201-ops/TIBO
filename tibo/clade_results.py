"""G72. Compare exact full-layer outcomes by clade size, matched units and panel multiplicity."""

import argparse
from collections import Counter, defaultdict
from pathlib import Path

from .benchmark import deliver
from .boundary_input import LAYERS, SOURCES, Design
from .boundary_logic import Framework, requirements
from .boundary_scores import SCORES as INITIAL
from .clade_effects import EFFECTS
from .clade_paths import RESULTS, VERSION, design
from .early_decisions import source
from .joint_withdrawal import inputs
from .placement_dp import bits
from .reference_results import describe
from .role_query import Query
from .systematics import dump, ensure, rows, tsv


def edits(folder, baseline, labels):
    interventions = {l: defaultdict(list) for l in LAYERS}
    seen = set()
    for r in rows(source(folder, "blocks.tsv.gz")):
        k, n, b, q = (r[c] for c in ("clade", "node", "block", "question"))
        a, v = int(r["before"]), int(r["after"])
        ensure(
            0 <= a < 8
            and 0 <= v < 8
            and a != v
            and int(r["altered"]) == int(bool(a) != bool(v)),
            "wrong qualifications",
        )
        ensure(
            k in labels and q in ("I", "O") and (k, n, b, q) not in seen,
            "bad clade effect",
        )
        seen.add((k, n, b, q))
        if bool(a) == bool(v):
            continue
        offset = 0 if q == "I" else 1
        found = False
        for l in LAYERS:
            if (n, b) in baseline[l]:
                found = True
                ensure(
                    bool(a) == baseline[l][n, b][offset], "mismatched original demand"
                )
                interventions[l][k].append(
                    (n, b, int(bool(a)) << offset, int(bool(v)) << offset)
                )
        ensure(found, "unused effect")
    return interventions


def aligned(layer, clades, actions, query, cohort, solutions):
    """Check all cases in the intersection, including interventions with no effect."""
    by_tip = {(r["panel"], r["action"]): r["anchors"] for r in actions}
    g54 = {
        r["anchor"]: r
        for r in inputs(54, "solutions.tsv.gz")
        if r["layer"] == layer and r["policy"] == "split"
    }
    current = {r["anchor"]: r for r in solutions}
    common = {k for k in current[""] if k not in ("anchor", "policy", "layer")}
    same = Counter()
    shared = {}
    for item in clades:
        if item["maximum"] > 1:
            continue
        name = item["clade"]
        tips = tuple(by_tip[p, item[p]] for p in SOURCES)
        units = set(tips) - {""}
        ensure(len(units) == item["matched"], "ambiguous unit count")
        if len(units) <= 1:
            v = g54[next(iter(units), "")]
            ensure(
                all(str(current[name][k]) == v[k] for k in common),
                "G54 joint projection",
            )
            same["g54"] += 1
        z, o, c = (
            int(query.axes[layer, p][a]["index"])
            for p, a in zip(SOURCES, tips, strict=True)
        )
        feasible = bool(query.hard[layer, o, c] & (1 << z))
        ensure(feasible == (current[name]["conflicts"] == 0), "G69 hard status")
        key = (z, o, c)
        ensure(
            shared.setdefault(key, cohort[name]) == cohort[name],
            "G69 not a common projection",
        )
        same["g69"] += 1
    return shared, same


def crosscheck(layer, n, query, shared, lost, changed):
    for (z, o, c), i in shared.items():
        x, y = query.entries.get((layer, n, o, c), query.entries[layer, n, 0, 0])
        ensure(
            ((x >> z) & 1, (y >> z) & 1) == ((lost >> i) & 1, (changed >> i) & 1),
            "G69 projected group identity",
        )


def stratum(n):
    if n == 2:
        return "2"
    return "3-4" if n <= 4 else "5-8"


def summarize(layer, clades, actions, query, table, report):
    index = {r["anchor"]: r["index"] for r in table["index"]}
    groups = defaultdict(list)
    for item in clades:
        groups[index[item["clade"]]].append(item)
    eligible = sum(1 << r["index"] for r in table["cohorts"] if r["hard_feasible"])
    common, checked = aligned(layer, clades, actions, query, index, table["solutions"])
    strata = {
        "all": lambda r: True,
        **{k: lambda r, k=k: stratum(r["leaves"]) == k for k in ("2", "3-4", "5-8")},
        "none": lambda r: r["matched"] == 0,
        "one": lambda r: r["matched"] == 1,
        "many_separate": lambda r: r["matched"] > 1 and r["maximum"] == 1,
        "many_same": lambda r: r["maximum"] >= 2,
    }
    totals = {}
    masks = {}
    for k, f in strata.items():
        counter = Counter(index[r["clade"]] for r in clades if f(r))
        masks[k] = sum(1 << i for i in counter)
        totals[k] = {
            "layer": layer,
            "stratum": k,
            "clades": sum(counter.values()),
            "feasible": sum(
                count for i, count in counter.items() if eligible & (1 << i)
            ),
            "original": 0,
            "same": 0,
            "prior": 0,
            "retained": 0,
            "hard_retained": 0 if eligible & masks[k] else "",
        }
    metrics = ("leaves", "matched", "maximum")

    def order(a):
        return a["leaves"], a["matched"], a["maximum"], a["clade"]

    def witness(cases):
        return min(cases, key=order)["clade"] if cases else ""

    baseline = 0
    for r in table["identity"]:
        if not r["original"]:
            continue
        baseline += 1
        n = r["node"]
        old = query.groups[layer, n]
        ensure(
            old["original"] == r["original"] and r["g49"] == int(old["g49"]),
            "prior match",
        )
        prior = all(old[k] == "1" for k in ("g49", "g54", "same"))
        lost, changed = (int(r[k + "_mask"], 16) for k in ("loss", "change"))
        ensure(not lost & changed and not (lost | changed) & 1, "baseline state")
        crosscheck(layer, n, query, common, lost, changed)
        bad = lost | changed
        hard_bad = bad & eligible
        for k, m in masks.items():
            t = totals[k]
            t["original"] += 1
            t["same"] += int(not bad & m)
            t["prior"] += int(prior)
            t["retained"] += int(prior and not bad & m)
            if eligible & m:
                t["hard_retained"] += int(prior and not hard_bad & m)
        failures = [a for i in bits(bad) for a in groups[i]]
        viable = [a for a in failures if eligible & (1 << index[a["clade"]])]
        ensure(len(failures) == r["lost"] + r["changed"], "clade failure weight")

        record = {
            "layer": layer,
            "node": n,
            "original": r["original"],
            "g49": old["g49"],
            "g54": old["g54"],
            "g69": old["same"],
            "prior": int(prior),
            "same": int(not bad),
            "lost": r["lost"],
            "changed": r["changed"],
            "hard_failed": len(viable) if eligible else "",
            "first": witness(failures),
            "hard_first": witness(viable),
        }
        for k in metrics:
            record["min_" + k] = min((a[k] for a in failures), default="")
        report["groups.tsv"].append(record)
        if prior:
            for a in sorted(failures, key=order):
                j = index[a["clade"]]
                report["counterexamples.tsv"].append(
                    {
                        "layer": layer,
                        "node": n,
                        "clade": a["clade"],
                        "leaves": a["leaves"],
                        "matched": a["matched"],
                        "maximum": a["maximum"],
                        "hard": int(bool(eligible & (1 << j))),
                        "state": "lost" if lost & (1 << j) else "changed",
                    }
                )
    ensure(baseline == sum(l == layer for l, n in query.groups), "G40 denominator")
    report["summary.tsv"].extend(totals.values())
    report["alignment.tsv"].append(
        dict(
            layer=layer,
            **checked,
            g69_classes=len(common),
            projected_groups=baseline * checked["g69"],
        )
    )
    print(totals["all"], flush=True)


def compute(folder=EFFECTS):
    d = Design()
    clades, actions, _ = design(d)
    labels = [""] + [r["clade"] for r in clades]
    base = requirements(source(INITIAL, "blocks.tsv.gz"))
    effects = edits(folder, base, set(labels[1:]))
    previous = {
        (r["layer"], r["node"]): r["original"]
        for r in inputs(49, "identity.tsv.gz")
        if int(r["conditional_invariant"])
    }
    query = Query()
    report = defaultdict(list)
    for layer in LAYERS:
        table = defaultdict(list)
        describe(
            Framework(d, layer),
            base[layer],
            "split",
            effects[layer],
            labels,
            previous,
            table,
        )
        summarize(layer, clades, actions, query, table, report)
        for name, rows_ in table.items():
            if name in ("solutions", "index", "summary.tsv"):
                continue
            for item in rows_:
                item.pop("policy")
                if name == "cohorts":
                    item["clades"] = item.pop("withdrawals")
            report[name].extend(rows_)
        report["index"].extend(
            {"layer": layer, "clade": r["anchor"], "index": r["index"]}
            for r in table["index"]
        )
    meta = {
        "version": VERSION,
        "clades": len(clades),
        "rows": {k: len(v) for k, v in report.items()},
    }
    return {
        (k if k.endswith(".tsv") else k + ".tsv.gz"): tsv(v) for k, v in report.items()
    } | {"summary.json": dump(meta)}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--effects", type=Path, default=EFFECTS)
    p.add_argument("--out", type=Path)
    a = p.parse_args()
    print(deliver(a.out or RESULTS, compute(a.effects), a.out is None))
