"""Independent integer quartet audit by direct four-point distances. No production imports."""
import argparse
from collections import Counter
import csv
import gzip
from itertools import product
from math import prod
from pathlib import Path
from random import Random
import re
import struct
import subprocess
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parents[1]
WORK = ROOT / ".work"
ROW = struct.Struct("<4H4Q")


def check(ok, reason):
    if not ok:
        raise ValueError(reason)


def newick(tree):
    if isinstance(tree, int):
        return str(tree)
    return "(" + ",".join(map(newick, tree)) + ")"


def decode(text):
    stack = []
    for tok in re.findall(r"[0-9]+|[()]", text):
        if tok == "(":
            stack.append([])
        elif tok == ")":
            x = tuple(stack.pop())
            if not stack:
                return x
            stack[-1].append(x)
        else:
            stack[-1].append(int(tok))
    raise ValueError("invalid test tree")


def extensions(tree, leaf):
    """Insert the last leaf at any internal vertex or on any undirected edge."""
    yield tree + (leaf,)
    for i, subtree in enumerate(tree):
        left, right = tree[:i], tree[i+1:]
        yield left + ((subtree, leaf),) + right
        if isinstance(subtree, tuple):
            for expanded in extensions(subtree, leaf):
                yield left + (expanded,) + right


def all_trees(n):
    if n == 3:
        yield (1, 2, 3)
    else:
        for tree in all_trees(n-1):
            yield from extensions(tree, n)


def shuffled(rng, labels, binary):
    pieces = list(labels)
    rng.shuffle(pieces)
    stop = 2 if binary else rng.randint(3, min(len(pieces), 6))
    while len(pieces) > stop:
        width = 2 if binary else rng.randint(2, min(len(pieces) - stop + 1, 5))
        group = tuple(pieces[:width])
        del pieces[:width]
        pieces.insert(rng.randrange(len(pieces)+1), group)
    return tuple(pieces)


def reference(tree, bound):
    records, nodes, below = [], [], {}

    def visit(t, p):
        key = len(records) + 1
        if isinstance(t, int):
            records.append((p, t))
            below[t] = {t}
        else:
            records.append((p, 0))
            nodes.append((t, p))
            for child in t:
                visit(child, key)
            below[t] = below[t[0]] | below[t[1]]

    visit(tree, 0)
    groups = []
    universe = set(range(1, bound+1))
    for t, _ in nodes[1:]:
        a, b = t
        parent = next(ancestor for ancestor, _ in nodes if t in ancestor)
        groups.append((below[a], below[b], below[parent] - below[t], universe - below[parent]))
    return f"{bound} {len(records)}\n" + "".join(f"{p} {x}\n" for p, x in records), groups


def edge_paths(tree):
    """Map each tip to the set of edges on its path to the display vertex."""
    paths = {}
    todo = [(tree, frozenset())]
    index = 0
    while todo:
        t, path = todo.pop()
        if isinstance(t, int):
            paths[t] = path
        else:
            for child in t:
                index += 1
                todo.append((child, path | {index}))
    return paths


def brute(groups, paths, cache):
    def distance(x, y):
        if (x, y) not in cache:
            cache[x, y] = len(paths[x] ^ paths[y])
        return cache[x, y]

    present = [g & paths.keys() for g in groups]
    totals = [0, 0, 0, 0]
    for a, b, c, d in product(*present):
        values = (distance(a,b)+distance(c,d), distance(a,c)+distance(b,d),
                  distance(a,d)+distance(b,c))
        best, second, worst = sorted(values)
        check(second == worst, "four-point inequality")
        totals[3 if best == worst else values.index(best)] += 1
    return tuple(map(len, present)) + tuple(totals)


def run(binary, reference_tree, bound, genes, stats):
    header, groups = reference(reference_tree, bound)
    lines = [newick(g)+";" if isinstance(g, tuple) else g for g in genes]
    text = header + "".join(f"{i} {line}\n" for i, line in enumerate(lines, 1))
    result = subprocess.run([binary], input=text.encode("ascii"), stdout=subprocess.PIPE, check=True)
    check(len(result.stdout) == len(lines)*len(groups)*ROW.size, "record count or length")
    output = ROW.iter_unpack(result.stdout)
    stats["references"] += 1
    for g in genes:
        paths = edge_paths(g if isinstance(g, tuple) else decode(g))
        stats["genes"] += 1
        cache = {}
        for j, colours in enumerate(groups):
            expected = brute(colours, paths, cache)
            actual = next(output)
            if actual != expected:
                raise ValueError(f"{reference_tree} edge {j}, gene {g}: {actual} != {expected}")
            stats["rows"] += 1
            stats["empty"] += not all(actual[:4])
            stats["quartets"] += prod(actual[:4])
            stats["unresolved"] += actual[7]
            stats["mixed"] += actual[7] > 0 and any(actual[4:7])


def synthetic(binary):
    stats, rng = Counter(), Random(7212026)
    for n, size in ((4, 4), (5, 26), (6, 236), (7, 2752)):
        genes = list(all_trees(n))
        check(len(genes) == len(set(genes)) == size, "tree enumeration")
        for missed in (0, 1):
            reference_tree = shuffled(rng, rng.sample(range(1, n+1), n-missed), True)
            run(binary, reference_tree, n, genes, stats)
    for _ in range(64):
        n = rng.randint(5, 17)
        labels = range(1, n+1)
        tree = shuffled(rng, rng.sample(labels, rng.randint(3, n)), True)
        genes = [tuple(labels)]
        for i in range(12):
            gene = shuffled(rng, rng.sample(labels, rng.randint(3, n)), False)
            genes.append(gene)
        run(binary, tree, n, genes, stats)
    print("synthetic", dict(stats))


def negative(binary):
    head = reference(((1, 2), 3), 4)[0]
    good = "1 (1,2,3,4);\n"
    wrong = ["", head, head+"1", head+good+good, head+"x (1,2,3);", head+"0 (1,2,3);",
             head.replace("2 2", "2 1")+good, head.replace("2 2", "1 2")+good,
             head.replace("1 3", "2 3")+good, head.replace("0 0", "1 0")+good,
             head.replace("1 3", "1 5")+good, head.replace("4 5", "70000 5")+good]
    for tree in ["(1,2);", "(1,2,(3));", "((1,2),(3,4));", "(1,1,3);", "(1,2,5);",
                 "(1,2,0);", "(1,2,03);", "1;", "(1,2,3)", "(1,2,3,);", "(1,,2,3);",
                 "((1,2),3,4;", "(1,2,3));", "(1,2,3):0;", "(1,2,3);(1,2,3);",
                 "(1,2,999999999999999999999999999);", "(1,2,3)90;"]:
        wrong.append(head+"1 "+tree)
    for text in wrong:
        result = subprocess.run([binary], input=text.encode("ascii"), capture_output=True)
        check(result.returncode == 1 and result.stderr.startswith(b"polytomy: "), f"bad input: {text}")
    print("rejected", len(wrong))


def balanced(labels):
    if len(labels) == 1:
        return labels[0]
    half = len(labels) // 2
    return balanced(labels[:half]), balanced(labels[half:])


def large_counts(binary):
    # Four sides of 256 tips give exactly 2^32 choices, just beyond uint32.
    groups = [tuple(range(i*256+1, (i+1)*256+1)) for i in range(4)]
    a, b, c, d = groups
    header, _ = reference(((balanced(a), balanced(b)), balanced(c)), 1024)
    cases = [((a,b),c,d), ((a,c),b,d), ((b,c),a,d), a+b+c+d]
    text = header + "".join(f"{i} {newick(t)};\n" for i, t in enumerate(cases, 1))
    raw = subprocess.check_output([binary], input=text.encode("ascii"))
    stride = (768-2)*ROW.size
    check(len(raw) == 4*stride, "large test length")
    for i in range(4):
        expected = (256,)*4 + tuple(2**32 if i == j else 0 for j in range(4))
        check(ROW.unpack_from(raw, i*stride) == expected, f"32-bit overflow in class {i}")
    print("wide", 4, "per class", 2**32)


def smoke(binary, folder):
    # Artificial test reference; no biological relationship is asserted.
    # External tips intentionally dominate D. Distance enumeration uses all D.
    with gzip.open(folder / "topologies.tsv.gz", "rt", newline="") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    check(len(rows) == 410, "expected 410 OneKP rows")
    selected = [rows[i]["tree"] for i in (0, 1, 2, 99, 199, 299, 399, 409)]
    stats = Counter()
    run(binary, (((1, 2), (3, 4)), ((5, 6), (7, 8))), 1178, selected, stats)
    print("OneKP", folder.name, dict(stats))


def paired(binary, folder, small, full, n, bound, expected):
    """Use a balanced numerical scaffold to stress every archived pair."""
    header, _ = reference(balanced(list(range(1, n+1))), bound)

    def score(directory):
        path = WORK / folder / directory / "topologies.tsv.gz"
        with gzip.open(path, "rt", encoding="ascii") as f:
            records = list(csv.DictReader(f, delimiter="\t"))
        ids = [r["locus"] for r in records]
        check(len(ids) == len(set(ids)) == expected, "paired coverage")
        text = header + "".join(f"{r['locus']} {r['tree']}\n" for r in records)
        raw = subprocess.check_output([binary], input=text.encode("ascii"))
        check(len(raw) == len(ids)*(n-2)*ROW.size, "paired output size")
        return ids, ROW.iter_unpack(raw)

    first, contracted = score(small)
    second, original = score(full)
    check(first == second, "different locus ordering")
    stats = Counter()
    for u, v in zip(contracted, original, strict=True):
        check(u[:4] == v[:4] and sum(u[4:]) == sum(v[4:]) == prod(u[:4]), "paired totals")
        check(not v[7] and all(u[i] <= v[i] for i in (4, 5, 6)), "invalid contraction")
        stats.update(rows=1, informative=int(all(u[:4])), unresolved=int(u[7] > 0))
    print("paired", folder, dict(stats))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path)
    parser.add_argument("--onekp", type=Path, help="OneKP directory containing topologies.tsv.gz")
    parser.add_argument("--paired", action="store_true", help="check both paired panels in .work")
    args = parser.parse_args()
    scratch = WORK / "poly"
    scratch.mkdir(exist_ok=True, parents=True)
    with TemporaryDirectory(dir=scratch) as tmp:
        binary = args.binary.resolve() if args.binary else Path(tmp) / "polytomy"
        if not args.binary:
            subprocess.run(["c++", "-std=c++17", "-O3", "-Wall", "-Wextra",
                            str(ROOT / "tools/polytomy.cpp"), "-o", binary], check=True)
        synthetic(binary)
        negative(binary)
        large_counts(binary)
        if args.onekp:
            smoke(binary, args.onekp)
        if args.paired:
            paired(binary, "chen-genes", "contracted", "extracted", 91, 95, 1005)
            paired(binary, "onekp-genes", "extracted", "raw-extracted", 692, 1178, 410)


if __name__ == "__main__":
    main()
