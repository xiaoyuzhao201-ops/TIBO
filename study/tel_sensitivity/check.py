"""Independent upward/downward solver check of the six-treatment compatibility study.

Run as python -SB -m study.tel_sensitivity.check from the checkout root.
Only the separate G40 constraint verifier is imported, never the TEL scorer.
"""

import argparse
import json
from collections import Counter
from itertools import combinations
from pathlib import Path

from study.g40.constraints.audit import baseline, requests
from study.g40.constraints.history import LAYERS, Universe, check, read

STUDY = Path(__file__).resolve().parents[1]
PANELS = (
    "g40",
    "z24-retained",
    "z24-contracted",
    "z24-raw",
    "onekp-uncontracted",
    "chen-contracted",
)
POLICIES = ("split", "split_deferred", "split_exclude")


def check_values(row, **fields):
    for k, v in fields.items():
        check(str(v) == row[k], ("wrong observation", row.get("node"), k, row[k], v))


def index(path, *keys):
    items = {}
    for r in read(path):
        k = tuple(r[j] for j in keys)
        check(k not in items, ("duplicate", k))
        items[k] = r
    return items


def count(frame, s):
    """An infeasible treatment has no marginal counts."""
    check(not s.conflicts, "infeasible assignment")
    fixed_in = fixed_out = unique = 0
    for node, t in frame.targets.items():
        fixed_in += len(s.lower[node] - t.low)
        fixed_out += len(t.high - s.upper[node])
        if t.ways > 1 and s.lower[node] == s.upper[node]:
            unique += 1
    return dict(requests=len(s.active), forced=fixed_in + fixed_out, new_unique=unique)


def choose(whole, layer):
    labels = {}
    for panel in PANELS:
        path = STUDY / (
            "g40/independent/blocks.tsv.gz"
            if panel == "g40"
            else f"g41/independent/{panel}.blocks.tsv.gz"
        )
        flags = requests(path, layer, whole.frame, {})
        for k, s in whole.frame.policies(flags, split_only=True):
            labels[panel, k] = s
    return labels


def history(whole, results, tag, archives, out):
    """Recover identities directly from the alternative solver's exact lower and upper sets."""
    full = whole.frame
    base = set()
    census = Counter()
    for node, t in full.targets.items():
        if t.ways == 1:
            continue
        exact = {}
        for p, r in results.items():
            if r.lower[node] == r.upper[node]:
                code, m, n = whole.members(node, r.lower[node])
                exact[p] = code
        if not exact:
            continue
        (key,) = set(exact.values())
        entry = out["history"].pop((*tag, node))
        old = archives.get(key, "")
        low = []
        high = []
        is_base = "g40" in exact
        always = len(exact) == len(results)
        if is_base:
            base.add(node)
            census[bool(old), always] += 1
            for p, r in results.items():
                if p in exact:
                    continue
                a = whole.members(node, r.lower[node])[0]
                b = whole.members(node, r.upper[node])[0]
                check(a != b and key in (a, b), ("old member no longer an endpoint", node))
                (low if key == a else high).append(p)
        check_values(
            entry,
            id=key,
            units=len(m),
            records=n,
            base=int(is_base),
            displayed=int(bool(old)),
            views=old,
            always_same=int(always),
            unique_count=len(exact),
            unique_in=",".join(exact),
            lost_to_low=",".join(low),
            lost_to_high=",".join(high),
        )
    check_values(
        out["overlap"].pop(tag),
        base_new=len(base),
        both=census[True, True],
        displayed_only=census[True, False],
        stable_only=census[False, True],
        neither=census[False, False],
    )


def audit(whole, layer, rule, results, archives, out):
    frame = whole.frame
    tag = layer, rule
    valid = sum(not r.conflicts for r in results.values())
    status = out["joint"].pop(tag)
    check_values(status, feasible_panels=valid)
    sets = {}
    for panel, s in results.items():
        if not s.conflicts:
            sets[panel] = frozenset(
                (node, b, "in" if b in s.lower[node] else "out")
                for node, choices in frame.choices.items()
                if s.lower[node] == s.upper[node]
                for b in choices
            )
    for a, b in combinations(PANELS, 2):
        entry = out["compatibility"].pop((*tag, a, b))
        if a not in sets or b not in sets:
            check_values(
                entry, simultaneous="", first_with_second_groups="", second_with_first_groups=""
            )
            continue
        x, y = results[a].active, results[b].active
        first = frame.solve(x | sets[b])
        second = frame.solve(y | sets[a])
        check_values(
            entry,
            first_with_second_groups=int(not first.conflicts),
            second_with_first_groups=int(not second.conflicts),
        )
        check_values(entry, simultaneous=1, requests=len(x | y))
    if valid != len(PANELS):
        check_values(status, all_compatible="", joint_unique="", requests="")
        check_values(out["overlap"].pop(tag), feasible_panels=valid, base_new="", both="")
        return None
    history(whole, results, tag, archives, out)
    # Solve every nonempty subset from its own direct requirements, with no union-of-closures shortcut.
    union = frozenset().union(*(s.active for s in results.values()))
    joint = frame.solve(union)
    totals = count(frame, joint)
    pos = {(node, b) for node, t in frame.targets.items() for b in joint.lower[node] - t.low}
    check_values(
        status,
        all_compatible=1,
        requests=totals["requests"],
        joint_unique=totals["new_unique"],
        in_blocks=len(pos),
        out_blocks=totals["forced"] - len(pos),
    )
    for node, b in pos:
        row = out["positive"].pop((*tag, node, b))
        direct = [p for p, s in results.items() if (node, b, "in") in s.active]
        true = [p for p, s in results.items() if b in s.lower[node]]
        check_values(row, required=",".join(direct), forced=",".join(true))
    for node, t in frame.targets.items():
        if t.ways == 1:
            continue
        row = out["bounds"].pop((*tag, node))
        lo, hi = joint.lower[node], joint.upper[node]
        a, low, _ = whole.members(node, lo)
        b, high, _ = whole.members(node, hi)
        many = 1 + sum((1 << len((hi - lo).intersection(band))) - 1 for _, band in t.bands)
        unique = [p for p, s in results.items() if s.lower[node] == s.upper[node]]
        check_values(
            row,
            low=a,
            high=b,
            min_units=len(low),
            max_units=len(high),
            ways=many,
            unique_in=",".join(unique),
        )
    minimum = min(
        int(r["size"]) for k, r in out["subsets"].items() if k[:2] == tag and r["all_unique"] == "1"
    )
    for mask in range(1, 1 << len(PANELS)):
        panels = [p for i, p in enumerate(PANELS) if mask & (1 << i)]
        active = frozenset().union(*(results[p].active for p in panels))
        s = frame.solve(active)
        record = out["subsets"].pop((*tag, str(mask)))
        check_values(
            record,
            panels=",".join(panels),
            size=len(panels),
            **count(frame, s),
            all_requests=int(s.active == joint.active),
            all_variables=int(s.lower == joint.lower and s.upper == joint.upper),
            all_unique=int(
                all(
                    s.lower[k] == s.upper[k]
                    for k in frame.targets
                    if joint.lower[k] == joint.upper[k]
                )
            ),
        )
        if len(panels) != minimum or record["all_unique"] != "1":
            continue
        for node, t in frame.targets.items():
            for block in (joint.lower[node] - s.lower[node]) | (s.upper[node] - joint.upper[node]):
                row = out["residual"].pop((*tag, str(mask), node, block))
                forced = [
                    p
                    for p, r in results.items()
                    if block in r.lower[node] or block not in r.upper[node]
                ]
                check_values(
                    row,
                    action="in" if block in joint.lower[node] else "out",
                    forced=",".join(forced),
                )
                for name, state in (("subset", s), ("joint", joint)):
                    lo, hi = state.lower[node], state.upper[node]
                    many = 1 + sum(
                        (1 << len((hi - lo).intersection(band))) - 1 for _, band in t.bands
                    )
                    check_values(
                        row,
                        **{
                            name + "_low": whole.members(node, lo)[0],
                            name + "_high": whole.members(node, hi)[0],
                            name + "_ways": many,
                        },
                    )
    return totals


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tables", type=Path, default=STUDY / "tel_sensitivity")
    folder = parser.parse_args().tables
    keys = {
        "history": "node",
        "bounds": "node",
        "subsets": "mask",
        "residual": "mask node block",
        "positive": "node block",
        "joint": "",
        "overlap": "",
        "compatibility": "first second",
    }
    out = {
        k: index(
            folder / (k + (".tsv.gz" if k in ("history", "bounds", "positive") else ".tsv")),
            "layer",
            "policy",
            *suffix.split(),
        )
        for k, suffix in keys.items()
    }
    views = {r["id"]: r["views"] for r in read(STUDY / "registry/inputs/clades.tsv.gz")}
    universe = Universe(STUDY)
    for layer in LAYERS:
        whole, _ = baseline(universe, layer)
        selected = choose(whole, layer)
        for rule in POLICIES:
            results = {p: selected[p, rule] for p in PANELS}
            report = audit(whole, layer, rule, results, views, out)
            print(layer, rule, json.dumps(report), flush=True)
        del whole, selected, results
    check(not any(out.values()), "unused evidence row")
    print("All historical comparisons and all 315 feasible subsets verified.")


if __name__ == "__main__":
    main()
