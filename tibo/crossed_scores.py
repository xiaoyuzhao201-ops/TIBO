"""G49. Rebuild block requirements for every treatment crossed with every original marker."""

import argparse
import io
from collections import Counter, defaultdict
from dataclasses import dataclass
from itertools import groupby
from pathlib import Path

from .benchmark import deliver
from .boundary_input import LAYERS, QUESTIONS, SOURCES
from .boundary_scores import FLAGS, flags, read_profiles
from .boundary_scores import SCORES as ORIGINAL
from .crossed_counts import COUNTS, HOME, VERSION
from .early_decisions import source
from .marker_counts import COUNTS as NATIVE
from .marker_counts import marker_order
from .marker_scores import CHANGE, add, mask, masks, movement, transitions
from .marker_scores import SCORES as FIRST
from .sensitivity_counts import REPLACE, Alternate
from .sensitivity_scores import SCORES as ALTERNATE
from .systematics import dump, ensure, rows

SCORES = HOME / "scores"
TREATMENTS = ("g40", *REPLACE)


@dataclass
class Contribution:
    support: dict
    changes: list
    rows: list


def relevant(treatment, origin):
    ensure(treatment in TREATMENTS and origin in SOURCES, "unknown crossed panel")
    return treatment if REPLACE.get(treatment) == origin else origin


def panel_input(design, panel, profiles):
    lookup = {}
    support = defaultdict(lambda: [0] * 4)
    source_name = SOURCES[REPLACE.get(panel, panel)][0]
    for node, p, q, u, record, tip, n, v, n0, a, n1, b in profiles:
        key = p, node, u, q
        ensure(
            panel == p
            and key not in lookup
            and design.samples[u][source_name] == (record, tip)
            and n == n0 + n1,
            "incorrect individual registration",
        )
        lookup[key] = (record, tip, n, n0, n1, (v, a, b))
        add(support[node, design.block[u]], flags(q, v, a, b), 1)
    return lookup, support


def collect(design, root, order, grades, store, targets):
    """For each real panel, save every individual flag count and every simultaneous change."""
    stream = rows(source(root, "affected.tsv.gz"))
    markers = rows(source(root, "markers.tsv.gz"))
    item = next(stream, None)
    evidence = {}
    for (p, profiles), (panel, labels) in zip(
        groupby(read_profiles(grades), key=lambda x: x[1]), order.items(), strict=True
    ):
        ensure(p == panel, "unexpected grade order")
        index, support = panel_input(design, panel, profiles)
        changes, sizes = [], []
        for i, locus in enumerate(labels):
            key = {"panel": p, "position": i, "locus": locus}
            control = next(markers)
            ensure(
                all(control[k] == str(v) for k, v in key.items())
                and int(control["profiles"]) == len(index),
                "wrong original marker alignment",
            )
            affected = []
            previous = None
            while item and item["panel"] == p and int(item["position"]) == i:
                k = item["node"], item["unit"], QUESTIONS.index(item["question"])
                ensure(previous is None or previous < k, "wrong omission order")
                previous = k
                affected.append(item)
                item = next(stream, None)
            fresh, events, deltas = transitions(key, affected, index, design)
            by_q = Counter(r["question"] for r in fresh)
            for q in QUESTIONS:
                ensure(
                    by_q[q] == int(control["changed_" + q]) <= int(control["measured_" + q]),
                    "unexpected omission count",
                )
            for r in fresh:
                values = tuple(map(str, r.values()))
                if root == NATIVE:
                    ensure(values == tuple(next(targets).values()), "G47 changed grades differ")
                else:
                    store.write("\t".join(values) + "\n")
            if root != NATIVE:
                for (q, part, old, new), n in sorted(events.items()):
                    yield_row = {
                        "question": q,
                        "part": part,
                        "before": old,
                        "after": new,
                        "type": movement(old, new),
                        "profiles": n,
                    }
                    targets.append({**key, **yield_row})
            changes.append(deltas)
            sizes.append(len(fresh))
        evidence[p] = Contribution(support, changes, sizes)
        print(p, "rows", sum(sizes), flush=True)
        del index
    ensure(
        not item and next(stream, None) is None and next(markers, None) is None,
        "unexpected omissions",
    )
    if root == NATIVE:
        ensure(next(targets, None) is None, "unreproduced G47 row")
    return evidence


def merged(components):
    """Count individual requirements. A previously inactive block may gain support."""
    support = defaultdict(lambda: [0] * 4)
    for piece in components:
        for k, counts in piece.support.items():
            current = support[k]
            for j, n in enumerate(counts):
                current[j] += n
    return support


def original(treatment, support):
    folder = ORIGINAL if treatment == "g40" else ALTERNATE
    prefix = "" if treatment == "g40" else treatment + "."
    layers = defaultdict(list)
    for r in rows(source(folder, prefix + "blocks.tsv.gz")):
        k = r["node"], r["block"]
        old = sum(int(r[f]) << j for j, f in enumerate(FLAGS))
        ensure(
            k in support and r["layer"] not in layers[k] and mask(support[k]) == old,
            "crossed zero-removal result differs",
        )
        layers[k].append(r["layer"])
    ensure(
        sum(map(len, layers.values())) == 152733 and layers.keys() == support.keys(),
        "incomplete baseline",
    )
    return layers


def cross(order, components):
    records, impact = [], []
    verified = rows(source(FIRST, "blocks.tsv.gz"))
    info = {}
    for treatment in TREATMENTS:
        chosen = {origin: components[relevant(treatment, origin)] for origin in order}
        support = merged(chosen.values())
        layers = original(treatment, support)
        stats = Counter()
        for origin, labels in order.items():
            piece = chosen[origin]
            for i, (locus, change, n) in enumerate(
                zip(labels, piece.changes, piece.rows, strict=True)
            ):
                key = {"treatment": treatment, "panel": origin, "position": i, "locus": locus}
                actual = masks(key, change, support, layers)
                if treatment == "g40":
                    for r in actual:
                        ensure(
                            tuple(map(str, list(r.values())[1:])) == tuple(next(verified).values()),
                            "different G47 block result",
                        )
                records.extend(actual)
                totals = Counter()
                for row in actual:
                    before, after = row["before"], row["after"]
                    for label, bit in (("split", 3), ("all", 12)):
                        if (before ^ after) & bit:
                            totals[row["layer"] + "_" + label] += 1
                values = {
                    f"{l}_{mode}": totals[l + "_" + mode]
                    for l in LAYERS
                    for mode in ("split", "all")
                }
                impact.append(
                    {
                        **key,
                        "actual": relevant(treatment, origin),
                        "profiles": n,
                        "blocks": len(actual),
                        **values,
                    }
                )
                stats.update(
                    positions=1, changed_positions=int(bool(actual)), blocks=len(actual), **values
                )
        info[treatment] = dict(stats)
        print(treatment, info[treatment], flush=True)
    ensure(next(verified, None) is None and len(impact) == 10608, "incomplete crossed frame")
    return records, impact, info


def compute():
    design = Alternate()
    order = marker_order()
    alt = {k: order[p] for k, p in REPLACE.items()}
    store = io.StringIO()
    store.write("\t".join(CHANGE) + "\n")
    controls = rows(source(FIRST, "changes.tsv.gz"))
    views = collect(design, NATIVE, order, ORIGINAL, store, controls)
    transitions_table = []
    views.update(collect(design, COUNTS, alt, ALTERNATE, store, transitions_table))
    blocks, positions, info = cross(order, views)
    return {
        "changes.tsv.gz": store.getvalue(),
        "blocks": blocks,
        "markers": positions,
        "transitions": transitions_table,
        "summary.json": dump({"version": VERSION, "flags": FLAGS, "by_treatment": info}),
    }


def run(out=None):
    return deliver(out or SCORES, compute(), out is None)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path)
    print(run(**vars(parser.parse_args())))
