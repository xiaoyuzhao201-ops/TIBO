"""Independent G33 grading of the 353-locus integer tapes. No TIBO module imports."""

import argparse
import csv
import gzip
import io
import json
from collections import Counter, defaultdict
from contextlib import ExitStack
from fractions import Fraction
from hashlib import sha256
from math import prod
from pathlib import Path
from struct import Struct

SOURCE = Path("study/g33/inputs")
PREVIOUS = Path("study/g31/results")
CELL = Struct("<4H4Q")
TALLY = Struct("<H4Q")
KEYS = ("base", "a", "b", "common")
SIDES = ("left", "right")
WINDOWS = ("M", "S", "N", "E")
OPTIONS = ("M", "N", "MN")
DIRECTIONS = ("xz", "xy", "yz", "unresolved")
FIELDS = "test side window usable vote half0 n0 half1 n1 count_xz xz min_xz count_xy xy min_xy count_yz yz min_yz count_unresolved unresolved"
COVER = "test policy shared separate left right neither pattern"
LAYERS = (
    "node id cases M_working M_strict N_working N_strict MN_working MN_strict M_reason N_reason MN_reason"
)


def ensure(ok, why):
    if not ok:
        raise ValueError(why)


def rows(file):
    with (
        gzip.open(file, "rt", encoding="utf8") if file.suffix == ".gz" else file.open(encoding="utf8")
    ) as f:
        yield from csv.DictReader(f, delimiter="\t")


def table(fields, items):
    header = fields.split()
    s = io.StringIO()
    writer = csv.writer(s, delimiter="\t", lineterminator="\n")
    writer.writerow(header)
    for r in items:
        writer.writerow([r[k] for k in header])
    return s.getvalue().encode("ascii")


def old_layers():
    groups = {}
    for layer in ("working", "strict"):
        d = {}
        for r in rows(PREVIOUS / ("N_" + layer + ".tsv.gz")):
            if not r["parent"] or r["sample"]:
                continue
            ensure(r["source"] not in d, "duplicate retained source")
            d[r["source"]] = r["id"]
        groups[layer] = d
    w, s = groups["working"], groups["strict"]
    ensure(len(w) == 11764 and len(s) == 2788 and s.items() <= w.items(), "G31 start layers")
    disputed = {}
    for r in rows(PREVIOUS / "disputed.tsv"):
        k = r["node"]
        if k in w:
            ensure(
                w[k] == r["id"] and r["N_working"] == "1" and (r["N_strict"] == "1") == (k in s),
                "dispute join",
            )
            disputed[k] = r
    ensure(len(s.keys() & disputed.keys()) == 24, "G31 strict disputes")
    status = {}
    for r in rows(Path("study/g28/results/claims.tsv.gz")):
        k = r["node"]
        if r["layer"] == "strict" and k in s:
            ensure(s[k] == r["target"] and k not in status, "G28 join")
            status[k] = r["status"]
    ensure(status.keys() == s.keys(), "G28 coverage")
    return w, s, disputed, status


def load(folder, universe=7239):
    tests = {}
    for r in rows(folder / "tests.tsv.gz"):
        key = r["test"]
        size = tuple(int(r[x]) for x in ("x", "z", "y", "d"))
        ensure(key and key not in tests and min(size) > 0 and sum(size) <= universe, ("test", key))
        tests[key] = size
    cases = defaultdict(list)
    contrasts = {}
    seen = set()
    joins = set()
    for r in rows(folder / "cases.tsv.gz"):
        join = (r["node"], r["b_sha256"])
        ensure(join not in joins, ("duplicate comparison", join))
        joins.add(join)
        block = tuple(r[k] for k in KEYS)
        cases[r["node"]].append(block)
        seen.update(x for x in block if x)
        base, a, b, _common = block
        if not base:
            ensure(not any(block), "empty D with nearby test")
            continue
        ensure(a and b and sum(tests[base]) == universe, "full or nearest exterior")
        xyz = tests[base][:3]
        ensure(all(tests[k][:3] == xyz for k in block if k), "test region mismatch")
        d, l, t, u = [tests[k][3] if k else 0 for k in block]
        capacities = (u, l - u, t - u, d - l - t + u)
        ensure(min(capacities) >= 0, "set-size inclusion")
        contrasts[block] = capacities
    ensure(seen == tests.keys(), "test closure")
    return tests, cases, contrasts


def square(four, size):
    # At most size unique tips. If both panels include many of them, a
    # lower bound on the intersection follows by inclusion-exclusion.
    ml, mr, l, r = four
    if ml[:4] != mr[:4]:
        raise ValueError("different paired denominators")
    for i, bound in enumerate(size):
        if not (l[i] + r[i] - bound <= ml[i] <= min(l[i], r[i])):
            raise ValueError("visibility outside intersection bounds")
    for row in four:
        if sum(row[4:]) != prod(row[:4]):
            raise ValueError("four-region denominator")
    for i in range(4, 8):
        if ml[i] > l[i] or mr[i] > r[i]:
            raise ValueError("direction disappears on extension")
    return (
        "M" if min(ml[:4]) else ("B" if min(l[:4]) else "Z") if min(r[:4]) else "K" if min(l[:4]) else "."
    )


def partition(data, block, capacities):
    # Cut D into C, DA minus C, DB minus C and neither. Work with
    # independent absolute integers in the matched and native windows.
    whole, aa, bb, cc = block
    pieces = [[], [], [], []]
    for p in range(4):
        w, a, b = (data[k][p] for k in (whole, aa, bb))
        c = data[cc][p] if cc else w[:3] + (0, 0, 0, 0, 0)
        if w[:3] != a[:3] or w[:3] != b[:3] or w[:3] != c[:3]:
            raise ValueError("different X,Z,Y")
        x = tuple(i - j for i, j in zip(a[3:], c[3:], strict=True))
        y = tuple(i - j for i, j in zip(b[3:], c[3:], strict=True))
        z = tuple(i - j - k for i, j, k in zip(w[3:], a[3:], y, strict=True))
        for target, nums in zip(pieces, (c[3:], x, y, z), strict=True):
            if min(nums) < 0 or sum(nums[1:]) != prod(w[:3]) * nums[0]:
                raise ValueError("exterior partition")
            target.append(nums)
    for (ml, mr, l, r), limit in zip(pieces, capacities, strict=True):
        if not (ml[0] == mr[0] and l[0] + r[0] - limit <= ml[0]):
            raise ValueError("exterior overlap bound")
        if any(x > y or u > v for x, y, u, v in zip(ml, l, mr, r, strict=True)):
            raise ValueError("exterior nonmonotonicity")


def stream(folder, tests, contrasts, n=353):
    # One locus in memory at a time. Retain only non-empty directional
    # rows in compact little-endian buffers for later per-test grading.
    packed = {k: tuple(bytearray() for _ in range(4)) for k in tests}
    masks = {k: bytearray() for k in tests}
    info = {}
    with ExitStack() as stack:
        handles = []
        for side, factor in (("pair", 2), ("left", 1), ("right", 1)):
            name = side + ".bin.gz"
            f = stack.enter_context(gzip.open(folder / name, "rb"))
            handles.append((name, f, factor * len(tests) * CELL.size, sha256()))
        for i in range(n):
            blocks = []
            for name, f, width, h in handles:
                raw = f.read(width)
                ensure(len(raw) == width, ("truncated", name, i))
                h.update(raw)
                blocks.append(CELL.iter_unpack(raw))
            pair, left, right = blocks
            data = {}
            for k, size in tests.items():
                group = (next(pair), next(pair), next(left), next(right))
                data[k] = group
                try:
                    code = square(group, size)
                except ValueError as e:
                    raise ValueError((k, i, str(e))) from e
                masks[k].append(ord(code))
                for out, cell in zip(packed[k], group, strict=True):
                    if min(cell[:4]):
                        out.extend(TALLY.pack(i, *cell[4:]))
            for block, caps in contrasts.items():
                try:
                    partition(data, block, caps)
                except ValueError as e:
                    raise ValueError((block, i, str(e))) from e
        for name, f, width, h in handles:
            ensure(not f.read(1), ("trailing data", name))
            info[name] = {"sha256": h.hexdigest(), "bytes": width * n}
    return packed, {k: v.decode("ascii") for k, v in masks.items()}, info


def combine(first, second):
    return (
        first[0] + second[0],
        tuple(a + b for a, b in zip(first[1], second[1], strict=True)),
        tuple(a + b for a, b in zip(first[2], second[2], strict=True)),
        tuple(max(a, b) for a, b in zip(first[3], second[3], strict=True)),
    )


def accumulate(hist):
    # Histograms make repeated observed counts exact with one Fraction
    # per distinct distribution. No fixed grid and no floating threshold.
    count = 0
    raw = [0] * 4
    sums = [Fraction()] * 4
    top = [Fraction()] * 3
    for row, weight in hist.items():
        total = sum(row)
        count += weight
        for j, c in enumerate(row):
            if c:
                raw[j] += weight * c
                sums[j] += Fraction(weight * c, total)
                if j < 3 and c * top[j].denominator > top[j].numerator * total:
                    top[j] = Fraction(c, total)
    ensure(sum(sums) == count, "weights")
    return count, tuple(raw), tuple(sums), tuple(top)


def resolve(stats):
    n, _, mass, peak = stats
    if n < 2:
        return "single" if n else "missing", ()
    low = tuple((mass[i] - peak[i]) / (n - 1) for i in range(3))
    wins = [DIRECTIONS[i] for i, x in enumerate(low) if x.numerator * 2 > x.denominator]
    ensure(len(wins) <= 1, "ambiguous majority")
    return wins[0] if wins else "mixed", low


def windows(test, side, matched, native, pattern, borders):
    buckets = {w: [Counter(), Counter()] for w in "MSE"}
    for i, *row in TALLY.iter_unpack(matched):
        ensure(pattern[i] == "M", "incorrect paired locus")
        buckets["M"][i & 1][tuple(row)] += 1
    for i, *row in TALLY.iter_unpack(native):
        buckets["S" if pattern[i] == "M" else "E"][i & 1][tuple(row)] += 1
    halves = {k: [accumulate(a), accumulate(b)] for k, (a, b) in buckets.items()}
    halves["N"] = [combine(u, v) for u, v in zip(halves["S"], halves["E"], strict=True)]
    for w in WINDOWS:
        h0, h1 = halves[w]
        joined = combine(h0, h1)
        n, raw, mass, _ = joined
        answer, low = resolve(joined)
        v0, min0 = resolve(h0)
        v1, min1 = resolve(h1)
        rec = {
            "test": test,
            "side": side,
            "window": w,
            "usable": n,
            "vote": answer,
            "n0": h0[0],
            "half0": v0,
            "n1": h1[0],
            "half1": v1,
        }
        wanted = "M" if w in "MS" else ("M" if w == "N" else "") + "B" + ("K" if side == "left" else "Z")
        for p, h in enumerate((h0, h1)):
            ensure(h[0] == sum(c in wanted for c in pattern[p::2]), ("mask", test, side, w, p))
        for i, d in enumerate(DIRECTIONS):
            rec["count_" + d] = raw[i]
            rec[d] = format(float(mass[i] / n), ".17g") if n else ""
            if i < 3:
                rec["min_" + d] = format(float(low[i]), ".17g") if low else ""
        for part, values in zip(("all", "half0", "half1"), (low, min0, min1), strict=True):
            for i, value in enumerate(values):
                if float(value) == 0.5:
                    borders.append(
                        {
                            "test": test,
                            "side": side,
                            "window": w,
                            "part": part,
                            "direction": DIRECTIONS[i],
                            "minimum": str(value),
                            "sign": int(value > Fraction(1, 2)) - int(value < Fraction(1, 2)),
                        }
                    )
        yield rec


def evaluate(packed, masks):
    grades = []
    cover = []
    borders = []
    reports = {}
    for k, data in packed.items():
        p = masks[k]
        count = Counter(p)
        cover.append(
            {
                "test": k,
                "policy": "literal_runs",
                "shared": count["M"],
                "separate": count["B"],
                "left": count["K"],
                "right": count["Z"],
                "neither": count["."],
                "pattern": p,
            }
        )
        reports[k] = defaultdict(list)
        for i, s in enumerate(SIDES):
            by = {}
            for r in windows(k, s, data[i], data[2 + i], p, borders):
                grades.append(r)
                reports[k][r["window"]].append(r["vote"])
                by[r["window"]] = r
            for d in DIRECTIONS:
                field = "count_" + d
                ensure(
                    by["M"][field] <= by["S"][field] and by["S"][field] + by["E"][field] == by["N"][field],
                    "direction totals",
                )
    return grades, cover, borders, reports


def classify(entries, votes):
    if not entries:
        return {w: "not_tested" for w in OPTIONS}
    required = {key for block in entries for key in block[:3]}
    votes_by = {w: {v for k in required if k for v in votes[k][w]} for w in "MN"}
    votes_by["MN"] = votes_by["M"] | votes_by["N"]
    result = {}
    for w, vs in votes_by.items():
        if "xy" in vs or "yz" in vs:
            result[w] = "counter"
        elif "" in required:
            result[w] = "empty_D"
        elif "missing" in vs:
            result[w] = "missing"
        elif "single" in vs:
            result[w] = "single"
        elif "mixed" in vs:
            result[w] = "mixed"
        else:
            ensure(vs == {"xz"}, "incomplete comparisons")
            result[w] = "supports"
    return result


def select(cases, votes, old):
    work, strict, disputed, g28 = old
    ensure(cases.keys() <= work.keys(), "unexpected G33 candidate")
    result = []
    summary = {}
    for k, key in sorted(work.items()):
        group = cases.get(k, ())
        grade = classify(group, votes)
        r = {"node": k, "id": key, "cases": len(group)}
        for w, v in grade.items():
            r[w + "_reason"] = v
            r[w + "_working"] = int(v != "counter")
            r[w + "_strict"] = int(k in strict and v in ("supports", "not_tested"))
        for layer in ("working", "strict"):
            ensure(r["MN_" + layer] == r["M_" + layer] * r["N_" + layer], "joint selection")
        result.append(r)
    x = set(cases)
    old_conflict = strict.keys() & disputed.keys()
    for w in OPTIONS:
        kept = {r["node"] for r in result if r[w + "_strict"]}
        crossed = kept & x
        union = kept & (x | old_conflict)
        summary[w] = {
            "working": sum(r[w + "_working"] for r in result),
            "strict": len(kept),
            "reason": dict(Counter(r[w + "_reason"] for r in result)),
            "strict_crossed": len(crossed),
            "strict_crossed_unique": sum(g28[k] == "one" for k in crossed),
            "old_disputed_kept": len(kept & old_conflict),
            "both_disputed": len(crossed & old_conflict),
            "strict_disputed_union": len(union),
            "strict_disputed_unique": sum(g28[k] == "one" for k in union),
        }
    return result, summary


def run(args):
    manifest = (args.inputs / "manifest.json").read_bytes()
    index = json.loads(manifest)
    for name in ("tests.tsv.gz", "cases.tsv.gz"):
        data = gzip.decompress((args.inputs / name).read_bytes())
        ensure(
            index[name] == {"bytes": len(data), "sha256": sha256(data).hexdigest()},
            ("input checksum", name),
        )
    tests, cases, contrasts = load(args.inputs)
    trial_file = args.counts / "trials.json"
    if not trial_file.exists():
        trial_file = Path("study/g33/counts/index.json")
    meta = json.loads(trial_file.read_text())
    order = [r["gene"] for r in rows(Path("study/pair_scope/arrival.tsv"))]
    ensure(
        len(order) == len(set(order)) == 353 and meta["loci"] == order and meta["tests"] == list(tests),
        "record order",
    )
    ensure(
        meta["version"] == "g20261227.33" and meta["inputs"] == sha256(manifest).hexdigest(),
        "input provenance",
    )
    packed, masks, digests = stream(args.counts, tests, contrasts)
    ensure(
        meta["trials"] == [dict(side=name.split(".")[0], file=name, **r) for name, r in digests.items()],
        "count fingerprints",
    )
    panels, cover, borders, votes = evaluate(packed, masks)
    old = old_layers()
    grades, summary = select(cases, votes, old)
    report = {
        "tests": len(tests),
        "unique_partitions": len(contrasts),
        "cases": sum(map(len, cases.values())),
        "targets": len(cases),
        "empty_D": sum(not g[0] for groups in cases.values() for g in groups),
        "empty_C_nonempty_D": sum(bool(g[0]) and not g[3] for groups in cases.values() for g in groups),
        "cells": 4 * len(tests) * 353,
        "split_checks": 4 * len(contrasts) * 353,
        "digests": digests,
        "panels": len(panels),
        "thresholds": len(borders),
        "layers": summary,
    }
    out = {
        "panels.tsv.gz": table(FIELDS, panels),
        "coverage.tsv.gz": table(COVER, cover),
        "decisions.tsv.gz": table(LAYERS, grades),
        "limits.tsv.gz": table("test side window part direction minimum sign", borders),
        "summary.json": (json.dumps(report, indent=2, sort_keys=True) + "\n").encode(),
    }
    args.out.mkdir(parents=True, exist_ok=True)
    for name, data in out.items():
        payload = gzip.compress(data, compresslevel=9, mtime=0) if name.endswith(".gz") else data
        (args.out / name).write_bytes(payload)
    print(json.dumps(summary, sort_keys=True))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", type=Path, default=SOURCE)
    parser.add_argument("--counts", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    run(parser.parse_args())
