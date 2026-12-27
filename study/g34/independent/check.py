"""Recount G34 by enumerating all paired quartets. Run at the repository root."""

import argparse
import csv
import gzip
import io
import json
import re
import subprocess
from collections import defaultdict
from hashlib import sha256
from itertools import product
from math import prod
from pathlib import Path
from struct import Struct
from tempfile import TemporaryDirectory

G33 = Path("study/g33")
K3 = Path("study/kew3/numeric/topologies.tsv.gz")
PAIR = Struct("<4H4Q4H4Q")
DIR = ("XZ", "XY", "YZ", "U")
FLAGS = ("M_opposed", "N_opposed", "left_flip", "right_flip")
JOINT = "4ecba79e64f0dbe38ddfa4be25fb9c63f5c6144f6617e9260a0bec0d76615a7b"
WITNESS = "e32fcc1337e70d34b8d8fd4c6b1fb6f7790b3569003b8037d7a254ab6ed958bb"


def need(ok, msg):
    if not ok:
        raise ValueError(msg)


def digest(path):
    h = sha256()
    with (gzip.open(path, "rb") if path.suffix == ".gz" else path.open("rb")) as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def rows(path, expected):
    need(digest(path) == expected, path)
    with gzip.open(path, "rt", encoding="ascii") as f:
        yield from csv.DictReader(f, delimiter="\t")


def inputs(folder, k4):
    idx = G33 / "counts/index.json"
    need(digest(idx) == "9c62770c9d106339e5f300d35b1272f0bfaa187f2f90555f9064e52c655f4464", idx)
    prev = json.loads(idx.read_bytes())
    manifest = folder / "trials.json"
    need(digest(manifest) == prev["trial_sha256"], manifest)
    tape = folder / "pair.bin.gz"
    meta = next(r for r in prev["trials"] if r["side"] == "pair")
    need(digest(tape) == meta["sha256"], tape)
    need(digest(k4) == "0424675cd244a020f8c5c0662f35b05aa1c905875db2d11fb57c78334f5fb706", k4)
    need(digest(K3) == "1a207b6d7f31dc7cc1f45d74517997fe1373c43f1b06f6a0943167e75fdf0f59", K3)
    pairs = rows(
        Path("study/kew3_pair/pairs.tsv.gz"),
        "31a5a93c06e9c9edfdccfe78e5bbf44fb44e705a29629a12c9b2d42461603b96",
    )
    links = {int(r["left"]): int(r["k3_row"]) for r in pairs}
    need(len(links) == len(set(links.values())) == 7239, "pairing")
    contrasts = rows(
        G33 / "results/contrasts.tsv.gz",
        "ed41164b7181b877dd545a1e990ead7129bdcab2ccb58bd8c459e63f4b1f9cb1",
    )
    selected = {
        r["test"]: [int(r[k]) for k in FLAGS]
        for r in contrasts
        if r["primary"] == "1" and any(r[k] == "1" for k in FLAGS)
    }
    need(len(selected) == 50 and list(map(sum, zip(*selected.values()))) == [25, 43, 1, 6], "flags")
    matrix = rows(
        G33 / "inputs/matrix.tsv.gz",
        "dd0fb877fbb9595c83cd7982afacb184f312e62bd301a1a8964028bfd933b6cd",
    )
    zones = {}
    for test, r in zip(prev["tests"], matrix, strict=True):
        need(r["test"] == test, "test order")
        if test not in selected:
            continue
        q = [set(map(int, r[k].split(","))) if r[k] else set() for k in "xzyd"]
        need(r["mode"] in ("include", "exclude"), test)
        if r["mode"] == "exclude":
            q[3] = set(links).difference(*q)
        union = set().union(*q)
        need(all(q) and sum(map(len, q)) == len(union) and union <= links.keys(), test)
        zones[test] = [sorted(zone) for zone in q]
    need(zones.keys() == selected.keys(), "missing test")
    return prev, links, dict(sorted(zones.items())), tape


def loci(k4, genes):
    with gzip.open(k4, "rt", encoding="ascii") as left, gzip.open(K3, "rt", encoding="ascii") as right:
        need(next(left) == next(right) == "locus\ttree\n", "tree header")
        need(next(right).startswith("species\t"), "missing Kew 3.0 reference tree")
        for g, a, b in zip(genes, left, right, strict=True):
            gl, l = a.rstrip().split("\t")
            gr, r = b.rstrip().split("\t")
            need(g == gl == gr, ("locus", g))
            yield g, l, r


def enumerate_all(exe, raw, k4, genes, links, zones):
    # Only the pairing, predefined regions and trees go to C++.
    rank = {k: i for i, k in enumerate(sorted(links), 1)}
    with raw.open("wb") as f, subprocess.Popen([exe], stdin=subprocess.PIPE, stdout=f, text=True) as proc:
        with proc.stdin as out:
            print(len(links), len(zones), len(genes), file=out)
            for x in rank:
                print(x, links[x], file=out)
            for q in zones.values():
                for region in q:
                    print(len(region), *(rank[x] for x in region), file=out)
            for _, l, r in loci(k4, genes):
                print(l, r, file=out)
        need(proc.wait() == 0, "C++ enumeration failed")


def reconcile(raw, prev, links, zones, tape):
    # G33 stores 4 region sizes and 4 counts per side, locus-major, original test order.
    ids = [None] + sorted(links)
    offset = {k: i * PAIR.size for i, k in enumerate(prev["tests"])}
    joint = defaultdict(list)
    witnesses = {}
    total = measured = 0
    with raw.open(encoding="ascii") as f, gzip.open(tape, "rb") as expected:
        for g in prev["loci"]:
            block = expected.read(PAIR.size * len(offset))
            for test in zones:
                row = list(map(int, next(f).split()))
                need(len(row) == 25 and min(row) >= 0, (test, g, "layout"))
                size, c, w = row[:4], row[4:20], row[20:]
                left = [sum(c[i:i+4]) for i in range(0, 16, 4)]
                right = [sum(c[i::4]) for i in range(4)]
                need(sum(c) == prod(size), (test, g, "product"))
                pair = PAIR.unpack_from(block, offset[test])
                need(tuple(size + left + size + right) == pair, (test, g, "G33 margins"))
                joint[test].append((test, g, *c))
                total += sum(c)
                measured += int(any(c))
                opposed = any(c[4*i+j] for i in range(3) for j in range(3) if i != j)
                if opposed and test not in witnesses:
                    a, b = divmod(w[-1], 4)
                    need(a != b and max(a, b) < 3 and c[w[-1]] > 0, (test, g, "direction"))
                    witnesses[test] = (g, *(ids[i] for i in w[:4]), DIR[a], DIR[b])
                else:
                    need(not any(w), (test, g, "unexpected witness"))
        need(not f.read() and not expected.read(1), "trailing results")
    need(total == 31008734433 and measured == 8267, "different scope")
    print(f"{total:,} quartets, {measured:,} nonempty rows, {len(witnesses)} witnesses")
    return joint, witnesses


def paths(text, labels):
    # Bit i marks descent from the i-th internal node, in opening-parenthesis order.
    stack = [0]
    bit = 1
    out = {}
    for tok in re.findall(r"[()]|\d+", text):
        if tok == "(":
            stack.append(stack[-1] | bit)
            bit <<= 1
        elif tok == ")":
            stack.pop()
        elif (k := labels.get(int(tok))) is not None:
            out[k] = stack[-1]
    need(len(stack) == 1, "unbalanced Newick")
    return out


def split(x, z, y, d):
    # A branch containing exactly one of the two complementary pairs
    # induces this split, irrespective of root and presentation order.
    if (x & z & ~(y | d)) or (y & d & ~(x | z)):
        return "XZ"
    if (x & y & ~(z | d)) or (z & d & ~(x | y)):
        return "XY"
    if (y & z & ~(x | d)) or (x & d & ~(y | z)):
        return "YZ"
    return "U"


def verify_first(k4, genes, links, zones, witnesses):
    # Earlier loci have no resolved off-diagonal count (checked in reconcile).
    # Independently search through the lexicographic prefix of the first locus.
    by_gene = defaultdict(list)
    for test, (g, *_) in witnesses.items():
        by_gene[g].append(test)
    checked = 0
    for g, l, r in loci(k4, genes):
        if g not in by_gene:
            continue
        left = paths(l, {i: i for i in links})
        right = paths(r, {v: k for k, v in links.items()})
        shared = left.keys() & right.keys()
        for test in by_gene[g]:
            groups = [[i for i in q if i in shared] for q in zones[test]]
            for tips in product(*groups):
                checked += 1
                a = split(*map(left.__getitem__, tips))
                b = split(*map(right.__getitem__, tips))
                if a != b and "U" not in (a, b):
                    need(witnesses[test] == (g, *tips, a, b), (test, "not the first witness"))
                    break
            else:
                raise ValueError((test, "witness not found"))
    print(f"{checked:,} quartet pairs checked by branch splits at first witness loci")


def encode(header, rows):
    buf = io.StringIO()
    w = csv.writer(buf, delimiter="\t", lineterminator="\n")
    w.writerow(header)
    w.writerows(rows)
    return buf.getvalue().encode("ascii")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--trees", type=Path, required=True, help="numeric Kew 4.0 data directory")
    parser.add_argument("--trials", type=Path, required=True, help="G33 integer directory")
    parser.add_argument("--out", type=Path, required=True, help="directory for two new TSV files")
    parser.add_argument("--cxx", default="c++")
    args = parser.parse_args()
    k4 = args.trees / "loci/topologies.tsv.gz"
    prev, links, zones, tape = inputs(args.trials, k4)
    genes = prev["loci"]
    args.out.mkdir(parents=True, exist_ok=True)
    for name in ("joint.tsv", "witness.tsv"):
        need(not (args.out / name).exists(), f"{name} already exists, supply a new output directory")
    with TemporaryDirectory(dir=args.out) as tmp:
        exe, raw = Path(tmp) / "four", Path(tmp) / "rows"
        src = Path(__file__).with_name("four.cpp")
        subprocess.run([args.cxx, "-std=c++17", "-O3", str(src), "-o", str(exe)], check=True)
        enumerate_all(exe, raw, k4, genes, links, zones)
        joint, witnesses = reconcile(raw, prev, links, zones, tape)
    verify_first(k4, genes, links, zones, witnesses)
    columns = ["test", "gene"] + [a + "_" + b for a in DIR for b in DIR]
    counts = encode(columns, (r for k in zones for r in joint[k]))
    first = encode("test gene X Z Y D left right".split(),
                   ((k, *witnesses.get(k, ("",)*7)) for k in zones))
    for name, data, expected in (("joint", counts, JOINT), ("witness", first, WITNESS)):
        h = sha256(data).hexdigest()
        print(name, h)
        need(h == expected, name)
    for name, data in (("joint", counts), ("witness", first)):
        with (args.out / (name + ".tsv")).open("xb") as f:
            f.write(data)


if __name__ == "__main__":
    main()
