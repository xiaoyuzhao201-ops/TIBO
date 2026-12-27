"""Recount archived G10/G11 local and paired evidence for the 31 disputed groups.

With --all-primary, include all 322 challenged branches at the extra cost of
recounting the associated local measurements. Input is existing numerical data.
"""

import argparse
import gzip
import math
import struct
import subprocess
import sys
import tempfile
from collections import Counter
from contextlib import ExitStack
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent.resolve()))
from g11_checks import all_variants, arm_id, h, mask_of, parse
from membership import Topology, require, rows
from votes import verdict

DATA = Path("data")
OLD = DATA / "agreements/g10"
K = DATA / "loci"
PANEL = {
    "z24": ("nuclear", "z24-loci"),
    "z24raw": ("nuclear", "z24-raw"),
    "z24cut": ("nuclear", "z24-contracted"),
    "z24retained": ("nuclear", "z24-retained"),
    "onekp": ("onekp", "onekp-loci"),
    "onekpraw": ("onekp", "onekp-uncontracted"),
    "chen": ("chen", "chen-loci"),
    "chen50": ("chen", "chen-contracted"),
}
PACK = struct.Struct("<4H4Q")


def get_cells(p, kind, needed):
    result = {}
    for r in rows(p):
        name = r[kind]
        if name not in needed:
            continue
        require(name not in result, "duplicate cell")
        result[name] = [tuple(map(int, part.split(","))) for part in r["ordered_counts"].split(";")]
    require(result.keys() == set(needed), "incomplete raw observations")
    return result


def test(exe, label, source, pairs, arms, cells, second=None):
    if not arms:
        print(label, "no applicable groups")
        return Counter()
    require(arms.keys() == cells.keys(), "unpaired focal groups")
    n = len(next(iter(cells.values())))
    require(all(len(v) == n for v in cells.values()), "panel width")

    def line(s):
        return (s + "\n").encode("ascii")

    def chunks():
        yield line(f"{len(pairs)} {len(arms)} {n}")
        yield "".join(f"{x} {y}\n" for x, y in pairs.values()).encode("ascii")
        for sides in arms.values():
            require(
                len(sides) == 3 and all(sides) and len(set().union(*sides)) == sum(map(len, sides)),
                "invalid sides",
            )
            yield "".join(f"{len(v)} " + " ".join(map(str, v)) + "\n" for v in sides).encode() + b"0\n"
        with ExitStack() as files:
            x = files.enter_context(gzip.open(source / "topologies.tsv.gz", "rb"))
            y = files.enter_context(gzip.open(second / "topologies.tsv.gz", "rb")) if second else None
            next(x)
            if y:
                next(y)
            for i in range(n):
                locus, a = x.readline().strip().split(b"\t")
                b = b"-"
                if y:
                    name, b = y.readline().strip().split(b"\t")
                    require(locus == name, "paired locus labels")
                yield a + b" " + b + b" -\n"
                payload = []
                for k in arms:
                    r = cells[k][i]
                    if second:
                        require(len(r) == 11, "original paired cell")
                        payload.append(PACK.pack(*r[:7], 0))
                        payload.append(PACK.pack(*r[:4], *r[7:]))
                    else:
                        require(len(r) in (7, 8), "original local cell")
                        payload.append(PACK.pack(*(r if len(r) == 8 else (*r, 0))))
                yield b"".join(payload)
            require(not x.read(1) and (not y or not y.read(1)), "trailing loci")

    with subprocess.Popen([str(exe)], stdin=subprocess.PIPE, stdout=subprocess.PIPE) as p:
        for v in chunks():
            p.stdin.write(v)
        p.stdin.close()
        total, measured = map(int, p.stdout.read().split())
        require(
            p.wait() == 0 and total == n * len(arms) * (2 if second else 1), "incomplete validation"
        )
    print(label, len(arms), total, measured)
    return Counter(cells=total, measured=measured, tests=len(arms))


def indexes(mask):
    nums = []
    while mask:
        v = mask & -mask
        nums.append(v.bit_length() - 1)
        mask -= v
    return nums


def universe():
    return {f"k4-s{i:05}": (i, i) for i in range(1, 20486)}


def neighbours(tree, node, order):
    a, b = tree.children[node]
    p = tree.parent[node]
    (c,) = set(tree.children[p]) - {node}
    sides = tuple([order[v] for v in tree.members[k] if v in order] for k in (a, b, c))
    return sides if all(sides) else None


def primary(exe, tag, source, t, focus):
    pairs = universe()
    order = {s: i for i, s in enumerate(pairs)}
    arms = {k: neighbours(t, k, order) for k in focus}
    counts = get_cells(source / "scores/quartets.tsv.gz", "node", arms)
    evidence = {r["node"]: r for r in rows(source / "scores/evidence.tsv.gz") if r["node"] in arms}
    for k, values in counts.items():
        check = [(math.prod(r[:4]), *r[4:]) for r in values if math.prod(r[:4])]
        require(
            (verdict(check) == "xz") == bool(int(evidence[k]["strict_after_any_one"]))
            and len(check) == int(evidence[k]["decisive"]),
            "local majority",
        )
    return test(exe, tag + "-full", K, pairs, arms, counts)


def halves(exe, source, wanted):
    result = Counter()
    for fold in (0, 1):
        sets = {}
        for file in all_variants(source, "half" + str(fold)):
            _, focal = parse(file, wanted)
            for masks in focal.values():
                sets[arm_id(masks)] = tuple(indexes(v) for v in masks)
        f = source / f"heldout/{fold}"
        edges = {r["neighbourhood"]: r for r in rows(f / "edges.tsv.gz") if r["split_sha256"] in wanted}
        arms = {i: sets.pop(r["arms_sha256"]) for i, r in edges.items()}
        require(not sets, "unused tie neighbourhood")
        counts = get_cells(f / "quartets.tsv.gz", "neighbourhood", arms)
        for k, values in counts.items():
            for name, index in [("train", fold), ("test", 1 - fold)]:
                useful = [(math.prod(r[:4]), *r[4:]) for r in values[index::2] if math.prod(r[:4])]
                r = edges[k]
                votes = verdict(useful)
                require(
                    (votes == "xz") == bool(int(r[name + "_strict_after_any_one"]))
                    and len(useful) == int(r[name + "_decisive"]),
                    "training/held-out vote",
                )
                require(
                    all(
                        sum(v[j] for v in useful) == int(r[name + "_quartets_" + col])
                        for j, col in enumerate(("ab", "ac", "bc"), 1)
                    ),
                    "pooled votes",
                )
        result.update(test(exe, "G11-half" + str(fold), K, universe(), arms, counts))
    return result


def peer_counts(exe, source, label, t, focus, units, published, paired=None):
    ref, folder = PANEL[label]
    lookup = {s: i for i, s in enumerate(published[ref].tips, 1)}
    if paired:
        directory = OLD / ("runs/matched" if paired == "literal_runs" else "matched")
        if paired == "literal_runs":
            units = list(rows(OLD / "runs/pairs.tsv.gz"))
        pairs = {r["kew4"]: (int(r["kew4"][4:]), lookup[r[ref]]) for r in units if r["kew4"] and r[ref]}
    else:
        directory = source / "peers" / label
        pairs = {r["kew4"]: (lookup[r[ref]], lookup[r[ref]]) for r in units if r["kew4"] and r[ref]}
        for r in rows(DATA / folder / "outgroups.tsv"):
            tip = int(r["tip"])
            require(tip > len(lookup), "non-exterior extra label")
            pairs["extra" + str(tip)] = (tip, tip)
    order = {s: i for i, s in enumerate(pairs)}
    arms = {k: a for k in focus if (a := neighbours(t, k, order)) is not None}
    table = directory / ("summary.tsv.gz" if paired else "evidence.tsv.gz")
    actual = {r["node"]: r for r in rows(table) if r["node"] in focus and r["direct"] == "1"}
    require(set(actual) == set(arms), ("direct coverage", label))
    cells = (
        get_cells(directory / ("cells.tsv.gz" if paired else "quartets.tsv.gz"), "node", arms)
        if arms
        else {}
    )
    for k, values in cells.items():
        for col, idx in [("kew4", 4), ("nuclear", 7)] if paired else [("robust", 4)]:
            useful = [(math.prod(v[:4]), *v[idx : idx + 3]) for v in values if math.prod(v[:4])]
            raw = verdict(useful)
            vote = {"xz": "ab", "xy": "ac", "yz": "bc"}.get(raw, "")
            require(
                vote == actual[k][col] and int(actual[k]["decisive"]) == len(useful),
                ("direct vote", k, col),
            )
    tag = ("G22-" if source == OLD else "G11-") + (paired or label)
    return test(
        exe, tag, K if paired else DATA / folder, pairs, arms, cells, DATA / folder if paired else None
    )


def run(args):
    source = args.g11
    top = {k: Topology(DATA / "genetic" / (k + ".tsv.gz")) for k in ("nuclear", "chen", "onekp")}
    selected = {
        r["previous"]: r["node"]
        for r in rows("study/g11/comparison.tsv")
        if args.all_primary or (r["prior_genetic"] == "1" and r["g23"] == "supports")
    }
    old = Topology("data/inference/scores/candidate.tsv.gz")
    current = Topology(source / "scores/candidate.tsv.gz")
    wanted = {h(mask_of(old.members[k])) for k in selected}
    present = {k for k in selected.values() if k}
    print("Candidates", len(selected), "in G11 full", len(present))
    total = Counter()
    with tempfile.TemporaryDirectory(dir=args.build) as tmp:
        exe = Path(tmp) / "verify"
        subprocess.run(
            ["c++", "-std=c++17", "-O3", str(Path(__file__).with_name("recount.cpp")), "-o", str(exe)],
            check=True,
        )
        total.update(primary(exe, "G10", DATA / "inference", old, selected))
        total.update(primary(exe, "G11", source, current, present))
        total.update(halves(exe, source, wanted))
        for folder, t, focus, p in (
            (OLD, old, selected, "data/registrations/expanded/extent/units.tsv.gz"),
            (source, current, present, "data/extent/units.tsv.gz"),
        ):
            units = list(rows(p))
            for name in PANEL:
                total.update(peer_counts(exe, folder, name, t, focus, units, top))
            if folder == OLD:
                for policy in ("same_unit", "literal_runs"):
                    total.update(peer_counts(exe, folder, "z24", t, focus, units, top, policy))
    print(dict(total))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--g11", type=Path, required=True)
    parser.add_argument("--build", type=Path, required=True)
    parser.add_argument("--all-primary", action="store_true")
    run(parser.parse_args())
