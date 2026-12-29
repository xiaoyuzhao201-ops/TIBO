"""G38 independent five-label dynamic program. Python 3.10+, standard library."""

import argparse
import csv
import gzip
import json
import re
from collections import defaultdict
from hashlib import sha256
from fractions import Fraction
from pathlib import Path

Z1, Z2 = 18512, 18513
TOP = "z24-loci/topologies.tsv.gz"
PINS = {
    TOP: "489927ebcd8f74e35e4e64dfb815707c797948c276437a75f96a3d0ce2402f6f",
    "g33/inputs/matrix.tsv.gz": "dd0fb877fbb9595c83cd7982afacb184f312e62bd301a1a8964028bfd933b6cd",
    "g37/results/changed_cases.tsv": "8db0aa3ca759f8f16c2e12a47fd19ba974ff5ca348278d4816e434f674cd2c5b",
    "g27/g25/inputs/matching.tsv.gz": "12fa049937e2fbdbdb79ab0b4bef2109e8754e951c360db6a1a55a7ee4417edc",
    "kew3_pair/pairs.tsv.gz": "31a5a93c06e9c9edfdccfe78e5bbf44fb44e705a29629a12c9b2d42461603b96",
    "g36/inputs/trees.tsv.gz": "f266e13a4868ebb4d48e21e283af3f4b144fe553856bee4d62d5337610b1c013",
    "g33/counts/index.json": "9c62770c9d106339e5f300d35b1272f0bfaa187f2f90555f9064e52c655f4464",
}
LABELS = ("xz", "xy", "yz", "u")
SIDES = ("3.0", "4.0", "z24")
TOKENS = re.compile(r"\d+|[()]")


def check(ok, message):
    if not ok:
        raise ValueError(message)


def lines(base, name):
    digest = sha256()
    with (gzip.open if name.endswith(".gz") else open)(base / name, "rb") as f:
        for line in f:
            digest.update(line)
            yield line.decode("ascii")
    check(digest.hexdigest() == PINS[name], "unexpected input " + name)


def rows(base, name):
    return csv.DictReader(lines(base, name), delimiter="\t")


def material(base):
    pairs = {int(r["left"]): r["runs"] for r in rows(base, "kew3_pair/pairs.tsv.gz")}
    check(len(pairs) == 7239 and (pairs[Z1], pairs[Z2]) == ("ERR4180195", "SRR11947067"), "Z")
    right = {
        int(r["right"]): int(r["left"])
        for r in rows(base, "g27/g25/inputs/matching.tsv.gz")
        if (r["peer"], r["policy"]) == ("nuclear", "literal_runs")
    }
    check(len(right) == len(set(right.values())) == 7273, "literal run mapping")
    cross = {k: v for k, v in right.items() if v in pairs}
    check(len(cross) == 6765 and (cross[1637], cross[1638]) == (Z1, Z2), "three-way crosswalk")
    requested = {
        (r["published"], r["role"], r["test"])
        for r in rows(base, "g37/results/changed_cases.tsv")
        if r["node"] == "i10-n36051"
    }
    tests = {k for _, _, k in requested}
    check(len(requested) == 12 and len(tests) == 6, "unexpected G37 contexts")
    questions = {}
    for r in rows(base, "g33/inputs/matrix.tsv.gz"):
        key = r["test"]
        if key not in tests:
            continue
        parts = [set(int(x) for x in r[c].split(",") if x) for c in "xzyd"]
        if r["mode"] == "exclude":
            parts[3] = pairs.keys() - set.union(*parts)
        check(sum(map(len, parts)) == len(set.union(*parts)) and parts[1] == {Z1, Z2}, "bad arms")
        encoding = "|".join(",".join(map(str, sorted(part))) for part in parts)
        check("g33-" + sha256(encoding.encode()).hexdigest()[:20] == key, "ordered arm digest")
        questions[key] = parts[0], parts[2], parts[3]
    check(tests == questions.keys(), "incomplete question list")
    return pairs, cross, questions


# Bits X=1, Y=2, D=4, first Z=8, second Z=16. Each real edge can
# independently exhibit one split for each of the two induced quartets.
# Signal 0 means that no 2|2 edge has been seen yet.
def split(mask, z):
    subset = mask & (7 | z)
    if subset & z:
        subset ^= 7 | z
    return {6: 1, 3: 2, 5: 3}.get(subset, 0)  # YD, XY, XD


SIGNAL = [4 * split(m, 8) + split(m, 16) for m in range(32)]


def solve(tree, index):
    """Sum all partial choices, retaining the two simultaneous split signals."""
    if isinstance(tree, tuple):
        kinds, size = tree
        bit = kinds[index]
        if not bit:
            return {(0, 0): 1}
        return {(0, 0): 1, (bit, 0): size}
    result = {(0, 0): 1}
    for child in tree:
        below = solve(child, index)
        merged = defaultdict(int)
        for (a, u), left in result.items():
            for (b, v), right in below.items():
                if not a & b:
                    merged[a | b, u | v] += left * right
        result = merged
    # No edge is introduced between siblings during a multifurcation.
    # Repeated 2|2 splits for a fixed quartet are necessarily identical.
    out = defaultdict(int)
    for (mask, signal), count in result.items():
        out[mask, signal | SIGNAL[mask]] += count
    return out


def compress(tokens, allowed):
    """Suppress empty/unary nodes and combine homogeneous pendant subtrees."""
    stack = [[]]
    for token in tokens:
        if token == "(":
            stack.append([])
        elif token == ")":
            children = stack.pop()
            if not children:
                continue
            first = children[0]
            if len(children) == 1:
                value = first
            elif isinstance(first, tuple) and all(
                isinstance(c, tuple) and c[0] == first[0] for c in children[1:]
            ):
                # No assignment can select two leaves of one and the same role.
                value = first[0], sum(c[1] for c in children)
            else:
                value = children
            stack[-1].append(value)
        elif token in allowed:
            stack[-1].append((allowed[token], 1))
    [[root]] = stack
    return root


def joint(tree, index, n):
    cells = [0] * 16
    if n:
        first, second = [0] * 4, [0] * 4
        for (mask, flags), count in solve(tree, index).items():
            i, j = (flags // 4 - 1) % 4, (flags % 4 - 1) % 4
            if mask == 31:  # All three variable roles and both mandatory Zs.
                cells[i * 4 + j] += count
            elif mask == 15:
                first[i] += count
            elif mask == 23:
                second[j] += count
        # Single-Z states are computed separately from the five-leaf states.
        check(first == [sum(cells[i:i + 4]) for i in range(0, 16, 4)], "first Z margin")
        check(second == [sum(cells[i::4]) for i in range(4)], "second Z margin")
    check(sum(cells) == n, "five-leaf conservation")
    return cells


def evaluate(base, trees):
    pairs, cross, questions = material(base)
    genes = json.loads("".join(lines(base, "g33/counts/index.json")))["loci"]
    check(len(genes) == len(set(genes)) == 353, "G10 order")
    archive = {
        (r["version"], r["gene"]): r["tree"]
        for r in rows(base, "g36/inputs/trees.tsv.gz")
        if r["version"] in SIDES[:2]
    }
    check(len(archive) == 706, "Kew tree count")
    categories = {}
    for tip in pairs:
        if tip in (Z1, Z2):
            categories[tip] = (8 if tip == Z1 else 16,) * len(questions)
        else:
            categories[tip] = tuple(
                (1 if tip in x else 2 if tip in y else 4 if tip in d else 0)
                for x, y, d in questions.values()
            )
    alias = {str(k): str(v) for k, v in cross.items()}
    for gene, row in zip(genes, rows(trees, TOP), strict=True):
        check(row["locus"] == gene, "Z24 locus order")
        parsed = [TOKENS.findall(archive[v, gene]) for v in SIDES[:2]]
        parsed.append([alias.get(k, k if k in ("(", ")") else "") for k in TOKENS.findall(row["tree"])])
        pool = set(parsed[0]) & set(parsed[1])
        for panel, count in (("34", 2), ("34z", 3)):
            if count == 3:
                pool.intersection_update(parsed[2])
            visible = {int(k) for k in pool if k.isdigit()}
            z1, z2 = int(Z1 in visible), int(Z2 in visible)
            allowed = {str(k): categories[k] for k in visible}
            reduced = [compress(t, allowed) for t in parsed[:count]] if z1 and z2 else [None] * count
            for j, (key, groups) in enumerate(questions.items()):
                x, y, d = (len(g & visible) for g in groups)
                n = x * y * d * z1 * z2
                for version, t in zip(SIDES[:count], reduced, strict=True):
                    yield (panel, gene, key, version, x, z1, z2, y, d, n, *joint(t, j, n))


HEADER = "panel gene test version x z1 z2 y d n".split() + [a + "_" + b for a in LABELS for b in LABELS]


def profile(series):
    if not series:
        return ["missing", *([""] * 7)]
    vote = "single" if len(series) == 1 else "mixed"
    values = []
    for i, label in enumerate(LABELS):
        rates = [row[i] for row in series]
        total = sum(rates)
        values.append(format(float(total / len(series)), ".17g"))
        if i < 3:
            low = ""
            if len(series) > 1:
                low = (total - max(rates)) / (len(series) - 1)
                if low > Fraction(1, 2):
                    vote = label
                low = format(float(low), ".17g")
            values.append(low)
    return [vote, *values]


def summarize(records):
    series = defaultdict(list)
    for panel, gene, key, version, *data in records:
        series[panel, key, version].append(data[5:])
    for (panel, key, version), rows in series.items():
        check(len(rows) == 353, "missing original ordinal")
        for part, segment in (("all", rows), ("half0", rows[::2]), ("half1", rows[1::2])):
            valid = [row for row in segment if row[0]]
            size = sum(row[0] for row in valid)
            rates = [[Fraction(x, n) for x in cells] for n, *cells in valid]
            first = [[sum(row[i:i + 4]) for i in range(0, 16, 4)] for row in rates]
            second = [[sum(row[i::4]) for i in range(4)] for row in rates]
            means = [format(float(sum(c) / len(valid)), ".17g") for c in zip(*rates)]
            yield (
                panel, key, version, part, len(valid), size,
                *profile(first), *profile(second), *(means or [""] * 16),
            )


def encode(rows):
    return "".join("\t".join(map(str, r)) + "\n" for r in rows).encode("ascii")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--study", type=Path, default=Path("study"))
    parser.add_argument("--trees", type=Path, required=True, help="TIBO-numeric-trees-r1/data")
    parser.add_argument("--out", type=Path, help="write new directory instead of verifying")
    args = parser.parse_args()
    csv.field_size_limit(1 << 20)
    records = list(evaluate(args.study, args.trees))
    check(len(records) == 10590, "joint grid")
    head = "panel test version part usable choices".split()
    for z in (Z1, Z2):
        head += [f"{name}_{z}" for name in "vote xz low_xz xy low_xy yz low_yz u".split()]
    head += ["mean_" + name for name in HEADER[10:]]
    if args.out:
        args.out.mkdir()
    for name, data in (
        ("joint.tsv.gz", encode([HEADER, *records])),
        ("profiles.tsv", encode([head, *summarize(records)])),
    ):
        if args.out:
            raw = gzip.compress(data, 9, mtime=0) if name.endswith(".gz") else data
            (args.out / name).write_bytes(raw)
        else:
            raw = Path(__file__).with_name(name).read_bytes()
            check(data == (gzip.decompress(raw) if name.endswith(".gz") else raw), "mismatch " + name)
        print(name, data.count(b"\n") - 1, sha256(data).hexdigest())


if __name__ == "__main__":
    main()
