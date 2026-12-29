"""Rebuild source witnesses, then test membership using the consequences of each literal.

Keep the Z axis as a set, enumerate individual OneKP and Chen columns. The
main solver instead propagates the union in topological order for each slice.
"""

import argparse
import gzip
import json
from collections import Counter, defaultdict
from hashlib import sha256
from itertools import product
from math import prod
from pathlib import Path

from study.g40.constraints.audit import baseline
from study.g40.constraints.history import Universe, check, read
from study.g49.independent.logic import OPEN, YES, Family
from study.g54.independent.merge import registration
from study.g66.independent.check import PANEL, STUDY, effects, project


def tables(folder):
    info = json.loads((folder / "manifest.json").read_text())
    data = {}
    for name, checklist in info.items():
        path = folder / name
        buf = path.read_bytes()
        if name.endswith(".gz"):
            buf = gzip.decompress(buf)
        check(
            sha256(buf).hexdigest() == checklist["sha256"]
            and len(buf) == checklist["bytes"],
            name,
        )
        data[name.split(".")[0] if name.endswith((".gz", ".tsv")) else name] = (
            json.loads(buf) if name.endswith(".json") else list(read(path))
        )
    return data


def axes(u, table, refs, edits):
    classes = []
    for i, p in enumerate(PANEL):
        grouped = defaultdict(list)
        for a in ["", *sorted(refs[p])]:
            grouped[frozenset(edits[a, p])].append(a)
        labels = list(grouped)
        check(not labels[0], "zero")
        expect = {}
        for j, m in enumerate(labels):
            for a in grouped[m]:
                expect[a] = (j, len(m))
        for r in table:
            if r["panel"] != p:
                continue
            a = r["anchor"]
            check(
                int(r["bit"]) == 1 << i
                and expect.pop(a) == (int(r["index"]), int(r["flips"])),
                "axis label",
            )
            if a:
                check(
                    r["kew"] in u.focal
                    and u.unit[r["kew"]] == u.unit[r["record"]] == a,
                    "wrong registration",
                )
            else:
                check(not r["record"] and not r["kew"], "fake control")
        check(not expect, "absent anchor")
        classes.append([(x, grouped[x]) for x in labels])
    check(sum(len(v) for axis in classes for _, v in axis) == len(table), "axis totals")
    return classes


def by_source(whole, claims, delta):
    requests = {pair: 0 for pair in whole.frame.variables()}
    signs = {1: "in", 2: "out"}
    base = defaultdict(set)
    for pair in requests:
        for bit, action in signs.items():
            s = project(claims.get(pair, {}).get(bit, set()))
            for p, value in zip(PANEL, s, strict=True):
                if value:
                    base[p].add((*pair, action))
                    requests[pair] |= bit
    edits = defaultdict(set)
    for pair, a, bit, before, after in delta:
        if pair not in requests:
            continue
        for p, old, new in zip(PANEL, before, after, strict=True):
            k = (*pair, signs[bit])
            check(old == (k in base[p]), "wrong starting source")
            if old != new:
                edits[a, p].add(k)
    return Family(whole, requests, edits), base, edits


def solve(f, base, classes, old):
    """Explicit support lists, grouped separately for each variable and sign."""
    z, o, c = classes
    full = (1 << len(z)) - 1
    live = f.consequence.keys()
    by_z = dict.fromkeys(live, 0)
    for k in base[PANEL[0]] & live:
        by_z[k] = full
    for j, (flips, _) in enumerate(z):
        for k in flips:
            by_z[k] ^= 1 << j
    oc = [
        [(base[p] & live) ^ a for a, _ in options]
        for p, options in zip(PANEL[1:], (o, c), strict=True)
    ]
    ref = f.solve(frozenset())[1]
    incoming = defaultdict(lambda: [[], []])
    for term, (pos, neg) in f.consequence.items():
        for j, items in enumerate((pos, neg)):
            for i in items:
                if f.variables[i][0] in old:
                    incoming[i][j].append(term)
    columns = defaultdict(list)
    for node, original in old.items():
        check(f.group(node, ref) == original, "old identity")
        for i, _ in f.by_node[node]:
            if f.core[i] == OPEN:
                positive, negative = incoming[i]
                columns[node].append((positive, negative, ref[i] == YES))
    for ic, io in product(range(len(c)), range(len(o))):
        enabled = by_z.copy()
        enabled.update(dict.fromkeys(oc[0][io] | oc[1][ic], full))
        bad = defaultdict(int)
        feasible = full
        for left, right in f.edges:
            clash = enabled[left] & enabled[right]
            if clash:
                feasible &= ~clash
                bad[left] |= clash
                bad[right] |= clash
        for k, withheld in bad.items():
            enabled[k] &= ~withheld
        answers = {}
        for n in old:
            ambiguous = different = 0
            for pos, neg, wants_yes in columns[n]:
                yes = no = 0
                for k in pos:
                    yes |= enabled[k]
                for k in neg:
                    no |= enabled[k]
                check(not yes & no, "incompatible signs")
                ambiguous |= (yes | no) ^ full
                different |= no if wants_yes else yes
            answers[n] = (ambiguous, different & ~ambiguous)
        yield io, ic, feasible, answers


def inspect(u, layer, refs, claims, delta, dataset):
    only = lambda stem: [r for r in dataset[stem] if r["layer"] == layer]
    old = {
        r["node"]: r["id"]
        for r in read(STUDY / "g40/results/new.tsv.gz")
        if r["layer"] == layer and r["policy"] == "split_deferred"
    }
    f, base, edits = by_source(baseline(u, layer)[0], claims, delta)
    classes = axes(u, only("roles"), refs, edits)
    z, o, c = classes
    width = len(z)
    hard = {
        (int(r["onekp"]), int(r["chen"])): int(r["hard_mask"], 16)
        for r in only("compatibility")
    }
    check(len(hard) == len(only("compatibility")) == len(o) * len(c), "hard coverage")
    exceptions = {
        (r["node"], int(r["onekp"]), int(r["chen"])): (
            int(r["loss_mask"], 16),
            int(r["change_mask"], 16),
        )
        for r in only("exceptions")
    }
    check(len(exceptions) == len(only("exceptions")), "duplicate exception")
    default = {n: exceptions[n, 0, 0] for n in old}
    weights = Counter()
    for j, (_, anchors) in enumerate(z):
        weights[len(anchors) - int(j == 0)] |= 1 << j

    def weigh(x):
        return sum((x & mask).bit_count() * w for w, mask in weights.items() if w)

    profiles = Counter()
    tallies = defaultdict(Counter)
    examples = {}
    covered = 0
    for io, ic, allowed, answers in solve(f, base, classes, old):
        check(hard.pop((io, ic)) == allowed, "feasibility")
        for node, value in answers.items():
            check(
                exceptions.pop((node, io, ic), default[node]) == value,
                ("mask", layer, node, io, ic),
            )
        for outer in (0, 2, 4, 6):
            if (io and not outer & 2) or (ic and not outer & 4):
                continue
            no, nc = (
                len(a[i][1]) - int(i == 0) if outer & flag else 1
                for a, i, flag in ((o, io, 2), (c, ic, 4))
            )
            if not no * nc:
                continue
            for zz in (0, 1):
                mask = outer + zz
                count = weigh if zz else lambda x: x & 1
                profiles[mask] += no * nc * count(allowed)
                covered += no * nc * count((1 << width) - 1)
                for node, (lost, changed) in answers.items():
                    if not (lost | changed):
                        continue
                    key = (node, mask)
                    tallies[key]["lost"] += no * nc * count(lost)
                    tallies[key]["changed"] += no * nc * count(changed)
                    tallies[key]["hard_failed"] += (
                        no * nc * count((lost | changed) & allowed)
                    )
                    if key not in examples and count(lost | changed):
                        j = next(
                            j
                            for j in range(width)
                            if (lost | changed) >> j & 1
                            and (len(z[j][1]) > int(j == 0) if zz else j == 0)
                        )
                        examples[key] = (
                            z[j][1][int(zz and not j)],
                            o[io][1][int(bool(outer & 2) and not io)],
                            c[ic][1][int(bool(outer & 4) and not ic)],
                            "lost" if lost >> j & 1 else "changed",
                            str(allowed >> j & 1),
                        )
    check(not exceptions and not hard, "extraneous masks")
    check(covered == prod(len(refs[p]) + 1 for p in PANEL), "population")
    seen = set()
    for r in only("members"):
        node, mask = r["node"], int(r["mask"])
        key = (node, mask)
        check(key not in seen and old[node] == r["original"], "wrong member")
        seen.add(key)
        check(
            all(
                tallies[key][col] == int(r[col])
                for col in ("lost", "changed", "hard_failed")
            ),
            ("tally", key),
        )
        check(
            tuple(r[col] for col in ("z24", "onekp", "chen", "status", "hard"))
            == examples.get(key, ("",) * 5),
            ("witness", key),
        )
    check(len(seen) == 8 * len(old), "identity coverage")
    for r in only("groups"):
        node = r["node"]
        violation = [m for m in range(8) if (node, m) in examples]
        check(
            r["failed_masks"] == ",".join(map(str, violation))
            and bool(int(r["same"])) == (not violation),
            "failed conditions",
        )
        check(
            r["min_axes"] == str(min((m.bit_count() for m in violation), default="")),
            "minimum",
        )
    for r in only("summary"):
        m = int(r["mask"])
        check(profiles[m] == int(r["hard"]), "hard count")
        check(
            prod(len(refs[p]) for j, p in enumerate(PANEL) if m & (1 << j))
            == int(r["cases"]),
            "mask count",
        )
        check(
            sum((n, m) not in examples for n in old) == int(r["same"]), "stable count"
        )
    print(
        layer,
        covered,
        prod(map(len, classes)),
        sum(profiles.values()),
        len(old),
        flush=True,
    )


def run(folder):
    data = tables(folder)
    u = Universe(STUDY)
    refs = registration(u)[0]
    _, claims, delta = effects(u)
    for layer in ("working", "strict"):
        inspect(u, layer, refs, claims, delta, data)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--results", type=Path, default=STUDY / "g69/results")
    run(parser.parse_args().results)
