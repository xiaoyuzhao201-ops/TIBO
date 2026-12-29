"""G47. Reconstruct changed directions and synchronize each removal across all units and blocks."""

import argparse
from collections import Counter, defaultdict
from math import prod
from pathlib import Path

from .benchmark import deliver
from .boundary_counts import COLUMNS
from .boundary_input import LAYERS, SOURCES, Design
from .boundary_scores import FLAGS, VALID, flags, read_profiles
from .boundary_scores import SCORES as PREVIOUS
from .early_decisions import source
from .marker_counts import COUNTS, HOME, VERSION, VOTES, change_key, marker_order
from .systematics import dump, ensure, rows

SCORES = HOME / "scores"
PARTS = (*VOTES, "split")
CHANGE = [
    "panel",
    "position",
    "locus",
    "node",
    "unit",
    "question",
    "record",
    "tip",
    "n",
    "vote",
    "n0",
    "half0",
    "n1",
    "half1",
]


def mark(votes):
    v, a, b = votes
    return v if v == a == b and v in ("A", "B", "C") else "undecided"


def mask(counts):
    ensure(len(counts) == len(FLAGS) and min(counts) >= 0, "invalid G47 block support")
    return sum(1 << j for j, v in enumerate(counts) if v)


def add(counts, bits, sign):
    for j in range(len(counts)):
        counts[j] += sign * ((bits >> j) & 1)


def baseline(d):
    profiles = {}
    supports = defaultdict(lambda: [0] * 4)
    for node, p, q, u, record, tip, n, v, n0, a, n1, b in read_profiles():
        key = (p, node, u, q)
        ensure(
            key not in profiles and d.samples[u][SOURCES[p][0]] == (record, tip), "profile mismatch"
        )
        profiles[key] = (record, tip, n, n0, n1, (v, a, b))
        add(supports[node, d.block[u]], flags(q, v, a, b), 1)
    layers = defaultdict(list)
    for r in rows(source(PREVIOUS, "blocks.tsv.gz")):
        layer, n, b = r["layer"], r["node"], r["block"]
        key = n, b
        original = sum(int(r[k]) << j for j, k in enumerate(FLAGS))
        ensure(
            key in supports and layer not in layers[key] and mask(supports[key]) == original,
            "zero-deletion mask does not match G40",
        )
        layers[key].append(layer)
    ensure(
        len(profiles) == 319462
        and supports.keys() == layers.keys()
        and sum(map(len, layers.values())) == 152733,
        "G40 coverage",
    )
    return profiles, supports, layers


def movement(a, b):
    ensure(a != b, "unchanged grade in transition list")
    signs = ("A", "B", "C")
    if a in signs:
        return "switch" if b in signs else "lost"
    return "gained" if b in signs else "coverage"


def transitions(key, rows_here, profiles, d):
    events = Counter()
    deltas = defaultdict(lambda: [0] * 4)
    updates = []
    i = key["position"]
    for r in rows_here:
        node, q, u = r["node"], r["question"], r["unit"]
        record, tip, n, n0, n1, old = profiles[key["panel"], node, u, q]
        x, z, y, t, a, b, c, unresolved = (int(r[k]) for k in COLUMNS)
        ensure(
            (x, y)[int(q == "I")] == 1
            and min(x, z, y, t) > 0
            and min(a, b, c, unresolved) >= 0
            and prod((x, z, y, t)) == a + b + c + unresolved,
            "invalid removed cell",
        )
        votes = tuple(r[k] for k in VOTES)
        n -= 1
        n0 -= int(i % 2 == 0)
        n1 -= i % 2
        ensure(
            n == n0 + n1
            and min(n0, n1) >= 0
            and old != votes
            and old[2 - i % 2] == votes[2 - i % 2]
            and all(
                v in VALID and (k == 0) == (v == "missing") and (k == 1) == (v == "single")
                for k, v in zip((n, n0, n1), votes, strict=True)
            ),
            "invalid omitted profile",
        )
        for part, before, after in zip(
            PARTS, (*old, mark(old)), (*votes, mark(votes)), strict=True
        ):
            if before != after:
                events[q, part, before, after] += 1
        before, after = flags(q, *old), flags(q, *votes)
        if before != after:
            change = deltas[node, d.block[u]]
            add(change, before, -1)
            add(change, after, 1)
        row = (*key.values(), node, u, q, record, tip, n, votes[0], n0, votes[1], n1, votes[2])
        updates.append(dict(zip(CHANGE, row, strict=True)))
    return updates, events, deltas


def masks(key, deltas, supports, layers):
    results = []
    for state, change in deltas.items():
        counts = supports[state]
        old = mask(counts)
        new = mask([x + y for x, y in zip(counts, change, strict=True)])
        if new != old:
            node, b = state
            for layer in layers[state]:
                results.append(
                    {**key, "layer": layer, "node": node, "block": b, "before": old, "after": new}
                )
    return sorted(results, key=lambda r: (LAYERS.index(r["layer"]), r["node"], r["block"]))


def compute():
    d = Design()
    profiles, supports, layers = baseline(d)
    data = rows(source(COUNTS, "affected.tsv.gz"))
    markers = rows(source(COUNTS, "markers.tsv.gz"))
    current = next(data, None)
    previous = None
    changes, blocks, parts, counts = [], [], [], []
    info = {}
    for panel, genes in marker_order().items():
        summary = Counter()
        for i, locus in enumerate(genes):
            item = next(markers)
            key = {"panel": panel, "position": i, "locus": locus}
            ensure(all(item[k] == str(v) for k, v in key.items()), "marker alignment")
            rows_here = []
            while current and current["panel"] == panel and int(current["position"]) == i:
                k = change_key(current)
                ensure(previous is None or previous < k, "unexpected change order")
                previous = k
                rows_here.append(current)
                current = next(data, None)
            fresh, events, deltas = transitions(key, rows_here, profiles, d)
            by_q = Counter(r["question"] for r in fresh)
            ensure(
                all(
                    by_q[q] == int(item["changed_" + q]) <= int(item["measured_" + q])
                    for q in ("O", "I")
                ),
                "changed row totals",
            )
            altered = masks(key, deltas, supports, layers)
            changes.extend(fresh)
            blocks.extend(altered)
            stats = Counter()
            for (q, part, a, b), n in sorted(events.items()):
                event = movement(a, b)
                parts.append(
                    {
                        **key,
                        "question": q,
                        "part": part,
                        "before": a,
                        "after": b,
                        "type": event,
                        "profiles": n,
                    }
                )
                if part == "split":
                    stats["split_" + event] += n
                elif event == "switch":
                    stats["switch"] += n
            for r in altered:
                for j, label in enumerate(FLAGS):
                    if (r["before"] ^ r["after"]) & (1 << j):
                        change = "gain" if r["after"] & (1 << j) else "loss"
                        stats[r["layer"] + "_" + label + "_" + change] += 1
            fields = ["split_lost", "split_gained", "split_switch", "switch"]
            fields.extend(
                f"{layer}_{label}_{change}"
                for layer in LAYERS
                for label in FLAGS
                for change in ("loss", "gain")
            )
            record = {
                "profiles": len(fresh),
                "blocks": len(altered),
                **{k: stats[k] for k in fields},
            }
            counts.append({**key, **record})
            summary.update(record)
            summary["markers"] += 1
            summary["changed_profiles"] += bool(fresh)
            summary["changed_blocks"] += bool(altered)
        info[panel] = dict(summary)
        print(panel, info[panel], flush=True)
    ensure(
        not current and next(data, None) is None and next(markers, None) is None,
        "excess omission rows",
    )
    return {
        "changes": changes,
        "blocks": blocks,
        "transitions": parts,
        "markers": counts,
        "summary.json": dump({"version": VERSION, "by_panel": info, "flags": FLAGS}),
    }


def run(out=None):
    return deliver(out or SCORES, compute(), out is None)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path)
    print(run(**vars(parser.parse_args())))
