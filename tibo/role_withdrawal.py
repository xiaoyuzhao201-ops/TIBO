"""G69. Withdraw at most one actual reference independently in each of three studies.

The study axes commute at *source* level only. In particular, neither combined
G54 block flips nor propagated membership changes can be added across studies.
"""

import argparse
from collections import Counter, defaultdict
from dataclasses import dataclass
from math import prod
from pathlib import Path

from .benchmark import deliver
from .boundary_input import LAYERS, SOURCES, STUDY, Design
from .boundary_logic import Framework
from .joint_withdrawal import SOURCES as FLAGS
from .joint_withdrawal import inputs, previous_results, source_changes
from .marker_logic import partition, simultaneous
from .marker_results import endpoints
from .placement_dp import bits
from .systematics import dump, ensure, tsv

HOME = STUDY / "g69"
VERSION = "g20261229.69"


@dataclass
class Axis:
    """Class zero includes the control and all registered, inert withdrawals."""

    panel: str
    members: list
    changes: list
    index: dict

    @classmethod
    def build(cls, panel, anchors, edits):
        ensure("" not in anchors and set(edits) <= set(anchors), "unregistered role")
        lookup, members, index = {}, [], {}
        for key in ["", *sorted(anchors)]:
            effects = frozenset(edits.get(key, ()))
            j = lookup.setdefault(effects, len(lookup))
            if len(members) == j:
                members.append([])
            members[j].append(key)
            ensure(key not in index, "repeated reference")
            index[key] = j
        return cls(panel, members, list(lookup), index)

    def weights(self, withdraw):
        if withdraw:
            return [len(a) - (j == 0) for j, a in enumerate(self.members)]
        return [1] + [0] * (len(self.members) - 1)

    def example(self, j, withdraw):
        ensure(withdraw or j == 0, "not a control")
        return self.members[j][int(withdraw and j == 0)]


def prepare(frame, base, moves):
    def item(n, b, q):
        ensure(q in ("I", "O"), "unknown question")
        return frame.id[n, b], "in" if q == "I" else "out"

    sources = {item(n, b, q): s for (n, b, q), s in base.items() if (n, b) in frame.id}
    edits = {p: defaultdict(set) for p in FLAGS}
    for a, (n, b, q), before, after in moves:
        if (n, b) not in frame.id:
            continue
        k = item(n, b, q)
        ensure(sources.get(k, 0) == before, "wrong initial votes")
        for panel, bit in FLAGS.items():
            if (before ^ after) & bit:
                ensure(k not in edits[panel][a], "repeated intervention")
                edits[panel][a].add(k)
    axes = []
    for j, (panel, flag) in enumerate(FLAGS.items()):
        ensure(flag == 1 << j, "unrecognized panel order")
        s = SOURCES[panel][0]
        refs = {frame.d.unit[r] for r in frame.d.registered[s]}
        axes.append(Axis.build(panel, refs, edits[panel]))
    return sources, axes


def group_weights(a, b, mask):
    """A class pair is a bit. Weight by the number of real ordered choices."""
    x, y = a.weights(mask & 1), b.weights(mask & 2)
    grouped = defaultdict(int)
    for i, u in enumerate(y):
        if not u:
            continue
        for j, v in enumerate(x):
            if v:
                grouped[u * v] |= 1 << (i * len(x) + j)
    ensure(
        sum(m.bit_count() * w for w, m in grouped.items()) == sum(x) * sum(y),
        "wrong pair weights",
    )
    return tuple(grouped.items())


def weight(cover, mask):
    return sum(w * (s & mask).bit_count() for w, s in cover) if mask else 0


def pair_activation(sources, a, b):
    """Repeat a Z24 stripe once per OneKP class. Chen is constant in each slice."""
    width, height = len(a.members), len(b.members)
    full = (1 << (width * height)) - 1
    stripe = (1 << width) - 1
    repeat = full // stripe
    vals = defaultdict(lambda: [0, 0])
    for j, axis in enumerate((a, b)):
        for i, changes in enumerate(axis.changes):
            sign = repeat << i if j == 0 else stripe << (width * i)
            for lit in changes:
                vals[lit][j] |= sign
    union = {k: full for k, s in sources.items() if s & 3}
    for k, (za, ob) in vals.items():
        m = sources.get(k, 0)
        state = (za ^ (full if m & 1 else 0)) | (ob ^ (full if m & 2 else 0))
        if state:
            union[k] = state
        else:
            union.pop(k, None)
    return union, full


def combined(pair, chen, changes, full):
    return pair | dict.fromkeys(chen ^ changes, full)


def degrees(values, selected, full):
    """Count only the diagonal cells, without expanding all intervention columns."""
    c = Counter(values)
    shared = c.pop(full, 0)
    result = Counter()
    for m, w in c.items():
        if m & 1:
            shared += w
            w = -w
            m ^= full
        for i in bits(m & selected):
            result[i] += w
    return {i: result[i] + shared for i in bits(selected)}


def diagonal(frame, axes, old, prior):
    """Align even nonregistered controls with the 20,475 same-anchor G54 rows."""

    def select(r):
        return r["layer"] == frame.layer and r["policy"] == "split"

    index = {
        r["anchor"]: int(r["index"]) for r in inputs(54, "index.tsv.gz") if select(r)
    }
    ensure(index.keys() == frame.d.anchor.keys() | {""}, "G54 anchors")
    info, known = defaultdict(dict), {}
    for r in inputs(54, "solutions.tsv.gz"):
        if not select(r):
            continue
        a = r["anchor"]
        x, y, z = (axis.index.get(a, 0) for axis in axes)
        j = x + y * len(axes[0].members)
        element = (
            index[a],
            *(int(r[k]) for k in ("requests", "conflicts", "deferred")),
        )
        ensure(
            a not in known and info[z].setdefault(j, element) == element,
            "mixed diagonal class",
        )
        known[a] = True
    ensure(known.keys() == index.keys(), "uncovered G54 diagnostic")
    check = {}
    for c, mapping in info.items():
        mask = sum(1 << i for i in mapping)
        masks = defaultdict(int)
        for i, (original, *_) in mapping.items():
            masks[original] |= 1 << i

        def project(s, masks=masks):
            return sum(masks[j] for j in bits(int(s, 16)) if j in masks)

        check[c] = (
            mask,
            mapping,
            {
                n: tuple(project(prior[n][k]) for k in ("loss_mask", "change_mask"))
                for n in old
            },
        )
    return check


class Report:
    def __init__(self, frame, axes, original, g49, g54, out):
        self.frame, self.axes = frame, axes
        self.out, self.old = out, original
        self.layer = frame.layer
        self.rows = {}
        self.pop = [Counter() for _ in range(8)]
        self.defaults = {}
        self.prior = {
            n: (int(g49[n]["diagnostic_invariant"]), int(g54[n]["stable"]))
            for n in original
        }
        for n, k in sorted(original.items()):
            for m in range(8):
                self.rows[n, m] = {
                    "layer": self.layer,
                    "node": n,
                    "mask": m,
                    "original": k,
                    "lost": 0,
                    "changed": 0,
                    "hard_failed": 0,
                    "z24": "",
                    "onekp": "",
                    "chen": "",
                    "status": "",
                    "hard": "",
                }
        for i, axis in enumerate(axes):
            sid = SOURCES[axis.panel][0]
            for a, idx in axis.index.items():
                out["roles"].append(
                    {
                        "layer": self.layer,
                        "panel": axis.panel,
                        "bit": 1 << i,
                        "index": idx,
                        "anchor": a,
                        "kew": frame.d.anchor[a] if a else "",
                        "record": frame.d.samples[a][sid][0] if a else "",
                        "flips": len(axis.changes[idx]),
                    }
                )
        self.covers = [group_weights(*axes[:2], m) for m in range(4)]
        self.cweights = [axes[-1].weights(m & 4) for m in range(8)]

    def record(self, c, feasible, results):
        a, b, _ = self.axes
        width = len(a.members)
        strip = (1 << width) - 1
        for o in range(len(b.members)):
            self.out["compatibility"].append(
                {
                    "layer": self.layer,
                    "onekp": o,
                    "chen": c,
                    "hard_mask": format((feasible >> (o * width)) & strip, "x"),
                }
            )
        for n, (lost, moved) in sorted(results.items()):
            if not c:
                self.defaults[n] = (lost & strip, moved & strip)
            default = self.defaults[n]
            if not c or lost or moved or default != (0, 0):
                for o in range(len(b.members)):
                    events = (
                        (lost >> (o * width)) & strip,
                        (moved >> (o * width)) & strip,
                    )
                    if (not c and not o) or events != default:
                        self.out["exceptions"].append(
                            {
                                "layer": self.layer,
                                "node": n,
                                "onekp": o,
                                "chen": c,
                                "loss_mask": format(events[0], "x"),
                                "change_mask": format(events[1], "x"),
                            }
                        )
        for m in range(8):
            wc = self.cweights[m][c]
            if not wc:
                continue
            cover = self.covers[m & 3]
            valid = sum(s for w, s in cover)
            self.pop[m]["cases"] += wc * weight(cover, valid)
            self.pop[m]["hard"] += wc * weight(cover, feasible)
            for n, (lost, moved) in results.items():
                if not (lost | moved) & valid:
                    continue
                r = self.rows[n, m]
                r["lost"] += wc * weight(cover, lost)
                r["changed"] += wc * weight(cover, moved)
                r["hard_failed"] += wc * weight(cover, (lost | moved) & feasible)
                if not r["status"]:
                    i = next(bits((lost | moved) & valid))
                    for j, (key, v) in enumerate(
                        zip(
                            ("z24", "onekp", "chen"),
                            (i % width, i // width, c),
                            strict=True,
                        )
                    ):
                        r[key] = self.axes[j].example(v, bool(m & (1 << j)))
                    r["status"] = "lost" if lost & (1 << i) else "changed"
                    r["hard"] = int(bool(feasible & (1 << i)))

    def finish(self):
        for m, pop in enumerate(self.pop):
            expected = prod(
                len(a.index) - 1 if m & (1 << j) else 1 for j, a in enumerate(self.axes)
            )
            ensure(pop["cases"] == expected, "wrong number of choices")
            ok = {n for n in self.old if not self.rows[n, m]["status"]}
            hard_ok = {n for n in self.old if not self.rows[n, m]["hard_failed"]}
            self.out["summary"].append(
                {
                    "layer": self.layer,
                    "mask": m,
                    "cases": pop["cases"],
                    "hard": pop["hard"],
                    "base": len(self.old),
                    "same": len(ok),
                    "hard_same": len(hard_ok) if pop["hard"] else "",
                    "with_prior": sum(prod(self.prior[n]) for n in ok),
                }
            )
        profile = Counter()
        for n, k in sorted(self.old.items()):
            failures = [m for m in range(8) if self.rows[n, m]["status"]]
            ensure(0 not in failures, "control failed")
            g49, g54 = self.prior[n]
            min_axes = min((m.bit_count() for m in failures), default=0)
            all_same = int(not failures)
            ensure(not all_same or g54, "missed prior failure")
            hard_same = not any(self.rows[n, m]["hard_failed"] for m in range(8))
            self.out["groups"].append(
                {
                    "layer": self.layer,
                    "node": n,
                    "original": k,
                    "g49": g49,
                    "g54": g54,
                    "min_axes": min_axes or "",
                    "failed_masks": ",".join(map(str, failures)),
                    "same": all_same,
                    "hard_same": int(hard_same)
                    if any(p["hard"] for p in self.pop)
                    else "",
                }
            )
            profile[min_axes] += 1
        self.out["members"].extend(self.rows.values())
        print(
            self.layer,
            [len(a.index) - 1 for a in self.axes],
            [len(a.members) for a in self.axes],
            sum(p["cases"] for p in self.pop),
            dict(profile),
            flush=True,
        )


def evaluate(frame, sources, axes, out):
    old, _, g49, g54 = previous_results(frame.layer)
    report = Report(frame, axes, old, g49, g54, out)
    pair, full = pair_activation(sources, *axes[:2])
    chen = {k for k, v in sources.items() if v & 4}
    control = diagonal(frame, axes, old, g54)
    for c, flips in enumerate(axes[2].changes):
        demands = combined(pair, chen, flips, full)
        clashes, withheld, yes, no = simultaneous(frame.closure, demands, full)
        hard = full
        for s in clashes.values():
            hard &= ~s
        results = {}
        for n, key in old.items():
            lost = moved = 0
            for s in partition(frame.indices[n], yes, no, full):
                v = endpoints(frame, yes, no, n, s)
                if not v["unique"]:
                    lost |= s
                elif key != v["low"]:
                    moved |= s
            results[n] = lost, moved
        if c in control:
            mask, reference, check = control.pop(c)
            for n, (l, m) in results.items():
                ensure((l & mask, m & mask) == check[n], "G54 changed " + n)
            for j, data in enumerate((demands, clashes, withheld), 1):
                actual = degrees(data.values(), mask, full)
                ensure(
                    all(actual[i] == q[j] for i, q in reference.items()),
                    "wrong G54 diagonal",
                )
        report.record(c, hard, results)
        del yes, no
    ensure(not control, "incomplete controls")
    report.finish()


def compute():
    d = Design()
    sources, moves = source_changes(d)
    out = defaultdict(list)
    for layer in LAYERS:
        frame = Framework(d, layer)
        initial, axes = prepare(frame, sources, moves)
        evaluate(frame, initial, axes, out)
    tables = {
        k + (".tsv" if k in ("summary", "groups") else ".tsv.gz"): tsv(v)
        for k, v in out.items()
    }
    tables["summary.json"] = dump(
        {
            "version": VERSION,
            "scenarios": sum(r["cases"] for r in out["summary"]),
            "layers": {
                l: {
                    "original": sum(1 for r in out["groups"] if r["layer"] == l),
                    "prior": sum(
                        r["g49"] * r["g54"] for r in out["groups"] if r["layer"] == l
                    ),
                    "stable": sum(r["same"] for r in out["groups"] if r["layer"] == l),
                    "stable_prior": sum(
                        r["g49"] * r["g54"] * r["same"]
                        for r in out["groups"]
                        if r["layer"] == l
                    ),
                    "hard": sum(r["hard"] for r in out["summary"] if r["layer"] == l),
                }
                for l in LAYERS
            },
        }
    )
    return tables


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--out", type=Path, help="Write to a new directory. Default is verify."
    )
    args = parser.parse_args()
    print(deliver(args.out or HOME / "results", compute(), args.out is None))
