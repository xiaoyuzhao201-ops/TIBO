"""Reproduce the G22 opposing directions and their post hoc controls.

Run from the TIBO root. Default checks use public numeric summaries. --data
additionally reads frozen local trees and redacted-source inputs, offline.
"""

import argparse
import csv
import gzip
import io
import json
import re
import xml.etree.ElementTree as ET
from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import product
from math import prod
from pathlib import Path
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent
G23 = Path("study/g23/inputs")
VOTES = ("ab", "ac", "bc", "u")
COLUMNS = [a + "_" + b for a in VOTES for b in VOTES]
BASE = ("main", "raw_common", "cut_full", "raw_full", "raw_abc", "raw_d")
SOURCES = ("loci", "z24-loci", "z24-retained", "z24-contracted", "z24-raw")
csv.field_size_limit(2000000)


def check(ok, message):
    if not ok:
        raise ValueError(message)


def rows(path):
    with (gzip.open if path.suffix == ".gz" else open)(
        path, "rt", encoding="utf-8", newline=""
    ) as f:
        yield from csv.DictReader(f, delimiter="\t")


def table(columns, records):
    f = io.StringIO()
    writer = csv.writer(f, delimiter="\t", lineterminator="\n")
    writer.writerow(columns)
    writer.writerows(records)
    return f.getvalue().encode()


def indices():
    cases = {
        r["node"]: r
        for r in rows(G23 / "candidates.tsv.gz")
        if r["paired_kew4"] in VOTES[:3]
        and r["paired_nuclear"] in VOTES[:3]
        and r["paired_kew4"] != r["paired_nuclear"]
    }
    check(len(cases) == 13, "baseline changed")
    pair, runs = {}, {}
    for r in rows(G23 / "matching.tsv.gz"):
        if r["peer"] != "nuclear" or r["policy"] not in ("same_unit", "literal_runs"):
            continue
        (pair if r["policy"] == "same_unit" else runs)[int(r["left"])] = (
            r["right"],
            r["peer_sample"],
        )
    check(
        len(pair) == 8123 and len(runs) == 7272 and runs.items() <= pair.items(),
        "mapping",
    )
    parents, children, tips, leaves = {}, defaultdict(list), {}, {}
    for r in rows(G23 / "scaffold.tsv.gz"):
        n = r["node"]
        parents[n] = r["parent"]
        children[r["parent"]].append(n)
        if r["left"]:
            l = int(r["left"])
            leaves[l] = r["sample"]
            tips[n] = {l}
    for n in reversed(parents):
        if children[n]:
            tips[n] = set().union(*(tips[m] for m in children[n]))
    arms = {}
    for n in cases:
        p = parents[n]
        a, b = [tips[m] & pair.keys() for m in children[n]]
        c = (tips[p] - tips[n]) & pair.keys()
        near = tips[parents[p]] - tips[p]
        check(all((a, b, c)), "expanded arm missing")
        arms[n] = (a, b, c, near)
    return cases, arms, leaves, pair, runs


def tracked(arms, runs):
    keep = {}
    for n, labels in arms.items():
        lost = [s for s in labels[:3] if not s & runs.keys()]
        check(all(len(s) == 1 for s in lost), "nonunique restoration")
        keep[n] = sorted(set().union(*lost))
    check(sum(bool(s) for s in keep.values()) == 8, "missing arm controls")
    return keep


def extract(data, arms, leaves, pair, runs):
    k = {r["sample"]: r for r in rows(data / "kew4/kew4_samples.tsv.gz")}
    z = {r["sample"]: r for r in rows(data / "genetic/nuclear_samples.tsv.gz")}
    source = {}
    for path in (
        "registrations/registrations.tsv.gz",
        "registrations/additional.tsv.gz",
        "registry/ena.tsv",
    ):
        for r in rows(data / path):
            source[r["run_accession"]] = r["sample_accession"]
    restored = tracked(arms, runs)
    for n, group in arms.items():
        for side, tips in zip("abc", group[:3]):
            for l in sorted(tips):
                a, b = k[leaves[l]], z[pair[l][1]]
                acc1, acc2 = a["accession"], b["accession"]
                reg = ""
                if l in restored[n] or (n == "i10-n01089" and l == 553):
                    ids = {source[x] for x in acc1.split("_")} | {source[acc2]}
                    check(
                        len(ids) == 1 and "" not in ids,
                        "different records on restored side",
                    )
                    reg = ids.pop()
                yield (
                    n,
                    side,
                    l,
                    a["sample"],
                    b["sample"],
                    int(l in runs),
                    a["manifest_row"],
                    b["row"],
                    acc1,
                    acc2,
                    a["scientific_name"],
                    b["scientific_name"],
                    int(l in restored[n]),
                    reg,
                )


def near_tips(data, arms, leaves, pair, runs):
    k = {r["sample"]: r for r in rows(data / "kew4/kew4_samples.tsv.gz")}
    loss = tracked(arms, runs)
    for n, group in arms.items():
        if not loss[n]:
            for l in sorted(group[3]):
                a = k[leaves[l]]
                yield (
                    n,
                    l,
                    a["sample"],
                    a["manifest_row"],
                    a["accession"],
                    a["scientific_name"],
                    pair.get(l, ("", ""))[1],
                    int(l in runs),
                )


NEAR = ["node", "left", "kew4", "k_row", "k_id", "k_name", "nuclear", "literal"]


def starts(data, cases):
    for r in rows(data / "inference/scores/starts.tsv.gz"):
        if r["node"] in cases:
            yield [r[k] for k in STARTS]


STARTS = [
    "start",
    "node",
    "edge",
    "same_arms",
    "decisive",
    "q_ab",
    "min_without_one",
    "strict_after_any_one",
]
ARMS = [
    "node",
    "side",
    "left",
    "kew4",
    "nuclear",
    "literal",
    "k_row",
    "z_row",
    "k_id",
    "z_id",
    "k_name",
    "z_name",
    "restored",
    "registry",
]
HEAD = ["node", "scope", "panel", "locus", "a", "b", "c", "d"] + COLUMNS
TOKEN = re.compile(r"[()]|\d+")


def parse(tree, ids, watched):
    """For each focal tip, record its nested ancestral descendant sets."""
    stack = []
    paths = {}
    order = []
    seen = 0
    for token in TOKEN.findall(tree):
        if token == "(":
            stack.append((seen, len(order)))
            seen = 0
        elif token == ")":
            prev, start = stack.pop()
            for i in order[start:]:
                paths[i].append(seen)
            seen |= prev
        elif token in ids:
            i, bit = ids[token]
            seen |= bit
            if i in watched:
                paths[i] = [bit]
                order.append(i)
    check(not stack and len(order) == len(paths), "invalid topology")
    return seen, paths


def directions(paths, bits, triple):
    # At the median of a,b,c, an exterior tip in c's direction gives AB.
    # If the LCA of two tips lies below the third, the stem towards the
    # third includes everything outside that lower LCA.
    a, b, c = triple

    def stem(i, j, k):
        other = bits[j] | bits[k]
        last = bits[i]
        for clade in paths[i]:
            if clade & other:
                return last, clade
            last = clade
        raise ValueError("disconnected path")

    x, p = stem(a, b, c)
    y, q = stem(b, c, a)
    z, r = stem(c, a, b)
    if p != q or q != r:
        if p == q:
            z = ~p
        elif p == r:
            y = ~p
        else:
            check(q == r, "missing median")
            x = ~q
    return z, y, x, ~(x | y | z)


def joint(k, z, exterior):
    cells = [0] * 16
    for i, x in enumerate(k):
        use = exterior & x
        if use:
            for j, y in enumerate(z):
                cells[4 * i + j] = (use & y).bit_count()
    return cells


def add(a, b):
    for i, x in enumerate(b):
        a[i] += x


def count_one(node, labels, trees, bits, runs, restored, gene):
    (k, pk), (m, pm), (h, ph), (c, pc), (r, pr) = trees
    check(m == h and c == r and m & ~r == 0, "Z24 leaf selection")
    u, v = k & m, k & r
    abc = set().union(*labels[:3])
    local = sum(bits[i] for i in abc)
    near = sum(bits[i] for i in labels[3] if i in bits)
    expanded = set(bits)
    literal = runs.keys()
    modes = {}
    for s, allowed in (("expanded", expanded), ("literal", literal)):
        mask = sum(bits[i] for i in allowed)
        modes[s, "main"] = u & mask, "main"
        modes[s, "raw_common"] = u & mask, "retained"
        modes[s, "cut_full"] = v & mask, "cut"
        modes[s, "raw_full"] = v & mask, "raw"
        modes[s, "raw_abc"] = (u | (v & local)) & mask, "raw"
        modes[s, "raw_d"] = (u | (v & ~local)) & mask, "raw"
    strict = modes["literal", "main"][0]
    if not restored[node]:
        modes["literal", "raw_c"] = (
            (strict | (v & sum(bits[i] for i in labels[2] if i in runs))),
            "raw",
        )
    loss = restored[node]
    if loss:
        modes["restored", "main"] = (
            u & (sum(bits[i] for i in literal) | sum(bits[i] for i in loss)),
            "main",
        )
        minimum = modes["restored", "main"][0]
        modes["restored", "unit_abc"] = minimum | (u & local), "main"
        modes["restored", "unit_d"] = minimum | (u & ~local), "main"
    else:
        modes["literal", "near"] = modes["literal", "main"][0] & (local | near), "main"
    lost = [
        (node, gene, i, side, int(i in literal))
        for side, group in zip("abc", labels)
        for i in sorted(group)
        if bits[i] & v & ~u
    ]
    droppable = [
        i
        for group in labels[:3]
        if len(group & literal) > 1
        for i in sorted(group & literal)
    ]
    if loss:
        droppable = []
    parts = {i: [0] * 16 for i in droppable}
    cells = {key: [0] * 16 for key in modes}
    counts = {}
    active = []
    for key, (mask, panel) in modes.items():
        d = mask & ~local
        counts[key] = [sum(bool(mask & bits[i]) for i in s) for s in labels[:3]] + [
            d.bit_count()
        ]
        if all(counts[key]):
            active.append((key, mask, panel, d))
    visible = [[i for i in group if bits[i] & v] for group in labels[:3]]
    for triple in product(*visible):
        t = sum(bits[i] for i in triple)
        dirs = {
            "raw": directions(pr, bits, triple),
            "cut": directions(pc, bits, triple),
        }
        dk = directions(pk, bits, triple)
        if t & u == t:
            dirs["main"] = directions(pm, bits, triple)
            dirs["retained"] = directions(ph, bits, triple)
            for p, q in (("raw", "retained"), ("cut", "main")):
                check(
                    all(not ((x ^ y) & u & ~local) for x, y in zip(dirs[p], dirs[q])),
                    f"changed induced quartet {node} {gene}",
                )
        check(
            all(
                not ((a & ~b) & v & ~local)
                for a, b in zip(dirs["cut"][:3], dirs["raw"])
            ),
            f"unexpected resolution after contraction {node} {gene}",
        )
        for key, mask, panel, d in active:
            if mask & t != t:
                continue
            packet = joint(dk, dirs[panel], d)
            add(cells[key], packet)
            if key == ("literal", "main"):
                for i in triple:
                    if i in parts:
                        add(parts[i], packet)
    for i, part in parts.items():
        key = ("literal", f"drop_{i}")
        mask = modes["literal", "main"][0]
        counts[key] = counts["literal", "main"].copy()
        if mask & bits[i]:
            index = next(j for j in range(3) if i in labels[j])
            counts[key][index] -= 1
        cells[key] = [x - y for x, y in zip(cells["literal", "main"], part)]
    for key, cell in cells.items():
        check(sum(cell) == prod(counts[key]) and min(cell) >= 0, "opportunities")
    return [(node, s, p, gene, *counts[s, p], *v) for (s, p), v in cells.items()], lost


def recount(data, arms, pair, runs, *, legacy=False):
    restored = tracked(arms, runs)
    bits = {i: 1 << j for j, i in enumerate(sorted(pair))}
    kid = {str(i): (i, bits[i]) for i in pair}
    zid = {pair[i][0]: (i, bits[i]) for i in pair}
    watched = set().union(*(s for labels in arms.values() for s in labels[:3]))
    files = [rows(data / p / "topologies.tsv.gz") for p in SOURCES]
    lines, lost = [], []
    for block in zip(*files, strict=True):
        gene = block[0]["locus"]
        check(all(r["locus"] == gene for r in block), "locus order")
        trees = [
            parse(r["tree"], zid if j else kid, watched) for j, r in enumerate(block)
        ]
        for n, labels in arms.items():
            a, b = count_one(n, labels, trees, bits, runs, restored, gene)
            lines.extend(a)
            lost.extend(b)
    if legacy:
        old = {
            tuple(r[k] for k in HEAD[:4]): tuple(int(r[k]) for k in HEAD[4:])
            for r in rows(data / "agreements/g10/opposed/matrices.tsv.gz")
        }
        for r in lines:
            if r[:4] in old:
                check(old.pop(r[:4]) == r[4:], f"legacy mismatch {r[:4]}")
        check(not old, "missing legacy cells")
    return table(HEAD, lines), table(["node", "locus", "left", "side", "literal"], lost)


def read_cells():
    grid = defaultdict(dict)
    for r in rows(HERE / "cells.tsv.gz"):
        key = r["node"], r["scope"], r["panel"]
        v = tuple(int(r[k]) for k in HEAD[4:])
        check(
            min(v) >= 0 and sum(v[4:]) == prod(v[:4]) and not sum(v[16:]),
            "invalid cells",
        )
        check(r["locus"] not in grid[key], "duplicate row")
        grid[key][r["locus"]] = v
    genes = tuple(next(iter(grid.values())))
    check(len(genes) == 353 and all(tuple(v) == genes for v in grid.values()), "loci")
    return grid


def ratio(v):
    return f"{float(v):.9f}" if v is not None else ""


def vote(shares):
    total = [sum(col) for col in zip(*shares)]
    if len(shares) < 2:
        return "insufficient"
    for i in range(3):
        if 2 * (total[i] - max(row[i] for row in shares)) > len(shares) - 1:
            return VOTES[i]
    return "mixed"


def values(observed, index, test):
    result = []
    for i, entry in enumerate(observed):
        cell = entry[4:]
        sides = [
            sum(cell[4 * j : 4 * j + 4]) if index == 0 else sum(cell[j::4])
            for j in range(4)
        ]
        result.append((i, sides, sum(sides)))
    ready = [(i, [Fraction(x, total) for x in v]) for i, v, total in result if total]
    s = [v for i, v in ready]
    tally = vote(s)
    totals = [sum(col) for col in zip(*(v for _, v, _ in result))]
    if sum(totals):
        pool = next(
            (VOTES[i] for i in range(3) if 2 * totals[i] > sum(totals)), "mixed"
        )
    else:
        pool = "insufficient"
    j = VOTES.index(test)
    high = [v[j] for v in s]
    min1 = (sum(high) - max(high)) / (len(high) - 1) if len(high) >= 2 else None
    halves = [vote([v for i, v in ready if i % 2 == parity]) for parity in (0, 1)]
    means = [ratio(sum(col) / len(s)) for col in zip(*s)] if s else [""] * 4
    return [tally, *means, ratio(min1), pool, *halves]


def state(k, z):
    if "insufficient" in (k, z):
        return "insufficient"
    if k == z == "mixed":
        return "both_mixed"
    if "mixed" in (k, z):
        return "one_sided"
    return "same" if k == z else "opposed"


def summary(n, scope, panel, cells, target):
    total = [sum(col) for col in zip(*(r[4:] for r in cells))]
    opp = sum(total)
    same = sum(total[j] for j in (0, 5, 10))
    stars = sum(total[3::4])
    k, z = values(cells, 0, "ab"), values(cells, 1, target)
    return (
        n,
        scope,
        panel,
        sum(bool(prod(r[:4])) for r in cells),
        target,
        state(k[0], z[0]),
        opp,
        same,
        opp - same - stars,
        stars,
        *k,
        *z,
    )


SUM = [
    "node",
    "scope",
    "panel",
    "usable",
    "z_reference",
    "status",
    "quartets",
    "same",
    "different",
    "star",
] + [
    p + "_" + field
    for p in ("k", "z")
    for field in ("vote", *VOTES, "min_reference", "pooled", "half0", "half1")
]


def analyze(cases, grid):
    data = []
    for (n, s, p), g in grid.items():
        target = cases[n]["paired_nuclear"]
        data.append(summary(n, s, p, list(g.values()), target))
        if p == "near" or p.startswith("drop_"):
            base = grid[n, s, "main"]
            check(
                all(not prod(v[:4]) or prod(base[k][:4]) for k, v in g.items()),
                "subsetting",
            )
            fixed = [base[k] if prod(v[:4]) else (0,) * 20 for k, v in g.items()]
            data.append(summary(n, s, "main_on_" + p, fixed, target))
        if p == "unit_abc":
            base = grid[n, s, "main"]
            fixed = [v if prod(base[k][:4]) else (0,) * 20 for k, v in g.items()]
            data.append(summary(n, s, "unit_abc_old_loci", fixed, target))
        if p != "raw_full":
            continue
        ok = {k for k, v in grid[n, s, "main"].items() if prod(v[:4])}
        added = [k for k, v in g.items() if prod(v[:4]) and k not in ok]
        subsets = {"raw_old_loci": ok}
        if len(added) <= 2:
            subsets.update({"raw_plus_" + gene: ok | {gene} for gene in added})
        for label, which in subsets.items():
            fixed = [v if k in which else (0,) * 20 for k, v in g.items()]
            data.append(summary(n, s, label, fixed, target))
    return sorted(data, key=lambda r: r[:3])


def report(cases, arms, runs, summary_rows):
    results = {(r[0], r[1], r[2]): dict(zip(SUM, r)) for r in summary_rows}
    g11 = {
        r["previous"]: r
        for r in rows(Path("study/g11/decisions.tsv.gz"))
        if r["previous"]
    }
    g23 = {r["node"]: r for r in rows(Path("study/g23/results/decisions.tsv.gz"))}
    old_starts = defaultdict(dict)
    for r in rows(HERE / "starts.tsv"):
        old_starts[r["node"]][r["start"]] = (
            "absent"
            if not r["edge"]
            else "pass"
            if r["strict_after_any_one"] == "1"
            else "weak"
        )
    for n, r in cases.items():
        e = results[n, "expanded", "main"]
        l = results[n, "literal", "main"]
        check(
            (e["k_vote"], e["z_vote"]) == (r["paired_kew4"], r["paired_nuclear"]),
            "G23 numeric anchor",
        )
        lost = "".join(s for s, side in zip("abc", arms[n]) if not side & runs.keys())
        control = (
            results[n, "restored", "main"] if lost else results[n, "literal", "near"]
        )
        check(bool(lost) == (l["usable"] == 0), f"control {n}")
        alt = [
            (p, v)
            for (x, _, p), v in results.items()
            if x == n and p.startswith("drop_")
        ]
        keep = sum(v["status"] == "opposed" for _, v in alt)
        halves = [state(l["k_half" + i], l["z_half" + i]) for i in "01"]
        signs = [old_starts[n][s] for s in ("guided", "average", "nj")]
        check(
            signs.count("pass") == int(r["passing_starts"])
            and 3 - signs.count("absent") == int(r["starts"]),
            n,
        )
        an = g11.get(n, {})
        check(not an or an["id"] == r["id"], "G11 IDs")
        yield (
            n,
            r["paired_nuclear"],
            r["gate"],
            *signs,
            an.get("node", ""),
            an.get("held_out", ""),
            an.get("locus_review", ""),
            an.get("opposite", ""),
            g23[n]["reason"],
            e["usable"],
            l["usable"],
            lost,
            *halves,
            len(arms[n][3] & runs.keys()) if not lost else "",
            "restored" if lost else "near",
            control["usable"],
            control["status"],
            control["k_vote"],
            control["z_vote"],
            len(alt),
            keep,
            ",".join(p[5:] for p, v in alt if v["status"] != "opposed"),
        )


REPORT = [
    "node",
    "z_reference",
    "g10_gate",
    "guided",
    "average",
    "nj",
    "g11",
    "g11_heldout",
    "g11_review",
    "g11_opposite",
    "g23",
    "unit_loci",
    "literal_loci",
    "lost",
    "half0",
    "half1",
    "near_d",
    "control",
    "control_loci",
    "control_status",
    "control_k",
    "control_z",
    "deletions",
    "still_opposed",
    "lost_after",
]


CHECKS = {
    "cells.tsv.gz": "44f20cdc9f60e7ec42d8f41700daa10d09657fc0be636dff77f8a0d189244cc2",
    "arms.tsv": "d7055d99127e13776941f31d976bb581fbc30ebe675019828ebb75d52071eabd",
    "near.tsv": "a75ea46cf88ef66f4dd3c09a54eca85731d20293e35837dedb33032e698c78c4",
    "extra.tsv": "694cb6a7f1a3b5e27791890b1bc18ba5e46442361ebc4f0018c2c67754a37635",
    "starts.tsv": "0d6b6b2342c0b4b5e999068443be6df027e81ccd9c6771120c4680d570827848",
}


def digest(path):
    with (gzip.open if path.suffix == ".gz" else open)(path, "rb") as f:
        h = sha256()
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
        return h.hexdigest()


def verify_meta(arms, leaves, pair, runs):
    restored = tracked(arms, runs)
    links = {
        (n, side, i)
        for n, sets in arms.items()
        for side, group in zip("abc", sets)
        for i in group
    }
    for r in rows(HERE / "arms.tsv"):
        n, l = r["node"], int(r["left"])
        links.remove((n, r["side"], l))
        check(leaves[l] == r["kew4"] and pair[l][1] == r["nuclear"], "samples")
        check(int(r["literal"]) == (l in runs), "literal")
        check(l not in runs or r["k_id"] == r["z_id"], "unexpected literal IDs")
        check(int(r["restored"]) == (l in restored[n]), "restored")
    check(not links, "missing samples")
    near = {(n, i) for n, sets in arms.items() if not restored[n] for i in sets[3]}
    for r in rows(HERE / "near.tsv"):
        n, l = r["node"], int(r["left"])
        near.remove((n, l))
        check(
            leaves[l] == r["kew4"]
            and pair.get(l, ("", ""))[1] == r["nuclear"]
            and int(r["literal"]) == (l in runs),
            "near D",
        )
    check(not near, "missing D")


def check_sources(paths):
    def locate(name, expected):
        for root in paths:
            f = root / name
            if f.is_file() and digest(f) == expected:
                return f
        raise ValueError("missing or changed file " + name)

    k = locate(
        "sequence_manifest.txt",
        "972b0fa4c4bd1ee3206167565ec697a3e765971a53014bd4208e2b249eaa7eb5",
    )
    seq = list(rows(k))
    z = locate(
        "Figures_tables_files.zip",
        "42786688fa88032e7f30a2e57bf100d83752509b82b0144ba58af044695f3adf",
    )
    z24 = {}
    with (
        ZipFile(z) as arc,
        ZipFile(
            io.BytesIO(arc.read("Figures_tables_files/Supplementary_Tables.xlsx"))
        ) as book,
    ):
        strings = [
            "".join(e.itertext())
            for e in ET.fromstring(book.read("xl/sharedStrings.xml"))
        ]
        for _, row in ET.iterparse(book.open("xl/worksheets/sheet1.xml")):
            if not row.tag.endswith("}row"):
                continue
            fields = {}
            for cell in row.findall("{*}c"):
                key = cell.get("r").rstrip("0123456789")
                val = cell.findtext("{*}v")
                if val and key in ("A", "J", "U"):
                    fields[key] = (
                        strings[int(val)] if cell.get("t") == "s" else val
                    ).strip()
            z24[row.get("r")] = fields
            row.clear()
    for name in ("arms.tsv", "near.tsv"):
        for r in rows(HERE / name):
            a = seq[int(r["k_row"]) - 2]
            check(
                (a["Species_name"], a["Sequence_ID"]) == (r["k_name"], r["k_id"]),
                r["kew4"],
            )
            if "z_row" in r:
                b = z24[r["z_row"]]
                check(
                    (b["A"], b["J"], b["U"]) == (r["nuclear"], r["z_name"], r["z_id"]),
                    r["nuclear"],
                )


def query(args, grid, reports, panels):
    n = args.node

    def show(columns, records):
        print(table(columns, records).decode(), end="")

    if args.locus:
        found = [
            (node, s, p, args.locus, *g[args.locus])
            for (node, s, p), g in grid.items()
            if n == node
            and args.locus in g
            and (not args.scope or args.scope == s)
            and (not args.panel or args.panel == p)
        ]
        check(
            found,
            "No measured panel. Subsets derived in panels.tsv have no separate cells.",
        )
        show(HEAD, found)
    elif args.members:
        file, columns = (
            ("arms.tsv", ARMS) if args.members == "abc" else ("near.tsv", NEAR)
        )
        show(
            columns,
            ([r[k] for k in columns] for r in rows(HERE / file) if r["node"] == n),
        )
    elif args.panel or args.scope:
        found = [
            r
            for r in panels
            if r[0] == n
            and (not args.scope or args.scope == r[1])
            and (not args.panel or args.panel == r[2])
        ]
        check(found, "unknown combination of scope and panel")
        show(SUM, found)
    else:
        show(REPORT, (r for r in reports if r[0] == n))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    load = ap.add_mutually_exclusive_group()
    load.add_argument(
        "--trees", type=Path, help="public numeric archive data directory"
    )
    load.add_argument(
        "--data",
        type=Path,
        help="local full data, including legacy G22 and sample extracts",
    )
    ap.add_argument(
        "--sources", type=Path, nargs="+", help="directories of original metadata"
    )
    ap.add_argument("--node")
    ap.add_argument("--scope", choices=("expanded", "literal", "restored"))
    ap.add_argument("--panel")
    ap.add_argument("--locus", help="original locus ID, for measured panels")
    ap.add_argument("--members", choices=("abc", "near"))
    args = ap.parse_args()
    if (args.scope or args.panel or args.locus or args.members) and not args.node:
        ap.error("use --node to specify a case")
    if args.members and (args.scope or args.panel or args.locus):
        ap.error("--members is a separate query")
    for f, expected in CHECKS.items():
        check(digest(HERE / f) == expected, f)
    cases, arms, leaves, pair, runs = indices()
    if args.node and args.node not in cases:
        ap.error("unknown node, see cases.tsv")
    verify_meta(arms, leaves, pair, runs)
    if args.sources:
        check_sources(args.sources)
    data = args.trees or args.data
    if data is not None:
        hashes = {}
        for line in (
            Path("study/topologies/sources.jsonl")
            .read_text(encoding="utf-8")
            .splitlines()
        ):
            r = json.loads(line)
            hashes[r["panel"]] = r["numeric_sha256"]
        for src in SOURCES:
            check(digest(data / src / "topologies.tsv.gz") == hashes[src], src)
        counts, lost = recount(data, arms, pair, runs, legacy=bool(args.data))
        check(sha256(counts).hexdigest() == CHECKS["cells.tsv.gz"], "cross counts")
        check(lost == (HERE / "extra.tsv").read_bytes(), "additional visible tips")
        if args.data:
            for f, cols, records in (
                ("arms.tsv", ARMS, extract(data, arms, leaves, pair, runs)),
                ("near.tsv", NEAR, near_tips(data, arms, leaves, pair, runs)),
                ("starts.tsv", STARTS, starts(data, cases)),
            ):
                check(table(cols, records) == (HERE / f).read_bytes(), f)
    grid = read_cells()
    panels = analyze(cases, grid)
    reports = list(report(cases, arms, runs, panels))
    check(table(SUM, panels) == (HERE / "panels.tsv").read_bytes(), "summary")
    check(table(REPORT, reports) == (HERE / "cases.tsv").read_bytes(), "cases")
    if args.node:
        query(args, grid, reports, panels)
    else:
        source = (
            "local+G22" if args.data else "numeric trees" if args.trees else "summaries"
        )
        if args.sources:
            source += "+metadata"
        print(
            f"OK ({source})  {len(reports)} cases  {len(grid) * 353} locus rows  {len(panels)} panels"
        )


if __name__ == "__main__":
    main()
