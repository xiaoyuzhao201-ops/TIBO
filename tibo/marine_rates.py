"""G71. Optimal gain counts across all positive ratios and root conditions after G65."""

import argparse
import gzip
from collections import Counter, defaultdict
from fractions import Fraction
from functools import cache
from hashlib import sha256
from itertools import pairwise
from pathlib import Path

from study.g62.independent import canonical, pareto

from . import ROOT
from .marine_identities import restrict
from .marine_projection import HOME as G65
from .marine_projection import A, B, coding, frame
from .systematics import dump, ensure, rows, tsv

HOME = ROOT / "study/g71"
ROOTS = ("0", "1", "free")


def local(tips, triples):
    codes = {c: 1 << i for i, c in enumerate(tips)}
    rules = [(codes[a] | codes[b], codes[z]) for a, b, z in triples]

    @cache
    def visit(mask):
        if mask.bit_count() == 1:
            return ((tips[list(tips)[mask.bit_length() - 1]], 1),)
        active = [xy for xy, z in rules if mask & xy == xy and mask & z]
        result = Counter()
        left = (mask - 1) & mask
        while left > (mask ^ left):
            if all(left & xy in (0, xy) for xy in active):
                for x, n in visit(left):
                    for y, m in visit(mask ^ left):
                        result[pareto.attach(x, y)] += n * m
            left = (left - 1) & mask
        return tuple(result.items())

    result = visit((1 << len(tips)) - 1)
    visit.cache_clear()
    return result


def hulls(obs, groups, states, structure, rules):
    parent, anchors, blocks, domains = structure
    ((rect, focus, valid),) = canonical.rectangles(domains)
    default = canonical.policy(parent, rect, focus, valid)

    @cache
    def constrained(n, family):
        left = list(family)
        tips = {}
        for c in groups[n]:
            if c != B:
                tips[c] = pareto.EDGE[states[c]]
                left.remove(tips[c])
        if n == A:
            (tips[B],) = left
        else:
            ensure(not left, "extra score message")
        return local(tips, rules[n])

    def select(n, attached, payload, direct):
        if n not in (A, B):
            return default(n, attached, payload, direct)
        ensure(all(rect[b] == {n} for b in attached), "noncanonical local owner")
        return constrained(
            n, tuple(sorted(direct + tuple(e for b in attached for e in payload[b])))
        )

    result, _, _ = pareto.solve(parent, anchors, blocks, rect, obs, select)
    return Counter(dict(result))


def validate(case, table):
    dist = pareto.spectra(table)
    expected = defaultdict(Counter)
    if case == "free":
        for r in rows(ROOT / "study/g62/results/spectrum.tsv.gz"):
            if (r["panel"], r["layer"], r["representative"], r["treatment"]) == (
                "g40",
                "strict",
                "",
                "native",
            ):
                expected[r["root"], r["cost"]][int(r["score"]), r["optima"]] = int(r["trees"])
        ensure(expected == dist, "G62 discrepancy")
    baseline = {
        (int(r["score"]), r["optima"]): int(r["trees"])
        for r in rows(G65 / "results/spectrum.tsv")
        if r["case"] == case and int(r["trees"])
    }
    ensure(dist["0", "1:1"] == baseline, "G65 discrepancy")


def sets(table, root):
    hist = Counter()
    for pair, n in table.items():
        points = pareto.supported(pair[0] + pair[1]) if root == "free" else pair[int(root)]
        hist[points] += n
    return hist


def windows(case, root, hist):
    # Sweep face transitions. Multiple collinear vertices enter the tie only at equality.
    current = Counter()
    change = defaultdict(Counter)
    for points, n in hist.items():
        current[(points[-1][0],)] += n
        groups = defaultdict(list)
        for (g, a), (h, b) in pairwise(points):
            groups[Fraction(a - b, h - g)].append((g, h))
        for rate, pairs in groups.items():
            gains = tuple(sorted({x for edge in pairs for x in edge}))
            change[rate][gains] += n

    def row(lo, hi, d):
        active = [k for k, v in d.items() if v]
        total = sum(d.values())
        ensure(total == sum(hist.values()) and min(d.values()) >= 0, "mass changed")
        item = {
            "case": case,
            "root": root,
            "lo": str(lo),
            "hi": str(hi),
            "trees": total,
            "min_gain": min(x[0] for x in active),
            "max_gain": max(x[-1] for x in active),
        }
        for i in (0, 1, 2):
            item["allows_" + str(i)] = sum(d[k] for k in active if i in k)
            item["only_" + str(i)] = d[i,]
        return item

    lo = 0
    for r, events in sorted(change.items()):
        ensure(r > lo, "bad endpoint")
        yield row(lo, r, current)
        tie = current.copy()
        for gains, n in events.items():
            key = (gains[-1],)
            current[key] -= n
            current[gains[0],] += n
            tie[key] -= n
            tie[gains] += n
        yield row(r, r, tie)
        lo = r
    yield row(lo, "inf", current)


def spans(data, field, all_trees):
    intervals = []
    start = None
    for i, r in enumerate([*data, None]):
        hit = r and (r[field] == r["trees"] if all_trees else r[field] > 0)
        if hit and start is None:
            start = r
        elif not hit and start is not None:
            end = data[i - 1]
            a = "[" if start["lo"] == start["hi"] else "("
            b = "]" if end["lo"] == end["hi"] else ")"
            intervals.append(f"{a}{start['lo']},{end['hi']}{b}")
            start = None
    return "|".join(intervals) or "-"


def run(chen):
    obs = coding(chen)
    groups, states, _ = frame(obs)
    data = next(v for k, v in pareto.data() if k == ("g40", "strict", ""))
    summary = []
    facts = []
    totals = []
    for case in ("free", "p21", "li23"):
        rules = restrict([r for r in rows(G65 / "results/triples.tsv") if r["source"] == case])
        table = hulls(obs, groups, states, data, rules)
        validate(case, table)
        for root in ROOTS:
            hist = sets(table, root)
            data_rows = list(windows(case, root, hist))
            summary.extend(data_rows)
            item = {"case": case, "root": root, "fronts": len(hist), "windows": len(data_rows)}
            for field in ("allows_0", "allows_1", "allows_2", "only_2"):
                for quantifier in ("some", "all"):
                    item[quantifier + "_" + field] = spans(data_rows, field, quantifier == "all")
            totals.append(item)
            for points, n in sorted(hist.items()):
                facts.append(
                    {
                        "case": case,
                        "root": root,
                        "front": "|".join(f"{g},{l}" for g, l in points),
                        "trees": n,
                    }
                )
    return {"windows.tsv.gz": tsv(summary), "fronts.tsv.gz": tsv(facts), "summary.tsv": tsv(totals)}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--chen", type=Path)
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    files = run(args.chen)
    files["manifest.json"] = dump({k: sha256(v.encode()).hexdigest() for k, v in files.items()})
    if args.out:
        args.out.mkdir(parents=True, exist_ok=False)
        for name, data in files.items():
            (args.out / name).write_bytes(
                gzip.compress(data.encode(), mtime=0) if name.endswith(".gz") else data.encode()
            )
    else:
        for name, data in files.items():
            raw = (HOME / "results" / name).read_bytes()
            ensure((gzip.decompress(raw) if name.endswith(".gz") else raw) == data.encode(), name)
    print(files["manifest.json"])
