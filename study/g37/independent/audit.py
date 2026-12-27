"""G37 source-only independent quartet extraction and exact scoring."""

import argparse
import csv
import gzip
import io
import mmap
import os
import re
import subprocess
from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
from math import gcd, prod
from pathlib import Path
from struct import Struct
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
PARTS = ("all", "even", "odd")
CHOICES = ("xz", "xy", "yz")
COUNTER = {"xy", "yz"}
CELL = Struct("<4H4Q")


def need(ok, detail):
    if not ok:
        raise ValueError(detail)


def raw(f):
    if f.suffix == ".gz":
        with gzip.open(f, "rb") as g:
            return g.read()
    return f.read_bytes()


def table(f):
    return list(csv.DictReader(io.StringIO(raw(f).decode()), delimiter="\t"))


def nums(row):
    return [int(s) for s in row.split(",") if s]


def sources(study):
    csv.field_size_limit(1 << 22)
    old = study / "g33/inputs"
    data = study / "g36/inputs"
    matrix = table(old / "matrix.tsv.gz")
    tests = table(old / "tests.tsv.gz")
    need(
        len(matrix) == len(tests) == 2837
        and [r["test"] for r in matrix] == [r["test"] for r in tests],
        "test ordering",
    )
    trees = table(data / "trees.tsv.gz")
    ledger = table(data / "ledger.tsv.gz")
    need(len(trees) == len(ledger) == 1412, "tree counts")
    keys = ["1.1", "2.1", "3.0", "4.0"]
    locus = [t["gene"] for t in trees if t["version"] == "1.1"]
    need(len(set(locus)) == len(locus) == 353, "loci")
    leafset = set()
    for j, (tree, info) in enumerate(zip(trees, ledger)):
        need(
            tree["gene"] == info["gene"] == locus[j // 4]
            and tree["version"] == info["version"] == keys[j % 4],
            "tree order",
        )
        text = tree["tree"]
        if info["missing_file"] == "1":
            need(
                text == "."
                and not info["original_sha256"]
                and sha256(b".").hexdigest() == info["numeric_sha256"],
                "missing",
            )
        else:
            need(sha256(text.encode()).hexdigest() == info["numeric_sha256"], info)
            if text == ".":
                need(info["version"] == "1.1" and info["gene"] == "6514", "empty")
            else:
                members = [int(t) for t in re.findall("[0-9]+", text)]
                need(
                    len(set(members)) == len(members) == int(info["used"])
                    and max(members) < 65536,
                    "members",
                )
                leafset.update(members)
    need(len(leafset) == 7239, "roster")
    lines = [f"{len(matrix)} {len(locus)}"]
    for m, q in zip(matrix, tests):
        fields = [nums(m[k]) for k in "xzyd"]
        whole = set.union(*(set(x) for x in fields))
        need(len(whole) == sum(map(len, fields)) and whole <= leafset, q)
        complement = m["mode"] == "exclude"
        areas = [len(s) for s in fields]
        if complement:
            areas[3] = len(leafset) - len(whole)
        need(
            areas == [int(q[k]) for k in "xzyd"]
            and m["mode"] in ("include", "exclude"),
            q,
        )
        lines.append(
            " ".join(
                map(str, [int(complement), *(i for v in fields for i in [len(v), *v])])
            )
        )
    return locus, [r["test"] for r in tests], lines, trees, ledger


def compute(work, source, later=False):
    locus, tests, lines, trees, _ = source
    exe = work / "paths"
    subprocess.run(
        [
            os.environ.get("CXX", "c++"),
            "-O3",
            "-std=c++17",
            str(HERE / "paths.cpp"),
            "-o",
            str(exe),
        ],
        check=True,
    )
    file = work / ("extra.bin" if later else "cells.bin")
    with (
        file.open("wb") as out,
        subprocess.Popen(
            [str(exe)] + (["--later"] if later else []),
            stdin=subprocess.PIPE,
            stdout=out,
        ) as process,
    ):
        process.stdin.write(("\n".join(lines) + "\n").encode())
        for r in trees:
            process.stdin.write((r["tree"] + "\n").encode())
        process.stdin.close()
        need(process.wait() == 0, "quartet program")
    need(file.stat().st_size == CELL.size * len(locus) * len(tests) * 4, "packed size")
    return file


MAIN = ("n1", "m134_1", "n2", "m234_2")
LATER = ("m134_3", "m134_4", "m234_3", "m234_4")


def emit(name, header, rows, write):
    buf = io.StringIO()
    w = csv.writer(buf, delimiter="\t", lineterminator="\n")
    w.writerow(header.split())
    w.writerows(rows)
    data = buf.getvalue().encode()
    f = HERE / name
    if write:
        if f.suffix == ".gz":
            with (
                f.open("wb") as dest,
                gzip.GzipFile(fileobj=dest, filename="", mtime=0, mode="wb") as z,
            ):
                z.write(data)
        else:
            f.write_bytes(data)
    else:
        need(raw(f) == data, name)


def grade(entries):
    n = len(entries)
    if n < 2:
        return n, ("missing" if n == 0 else "single"), "-", "-"
    # Common denominator over all measured loci. Removing the largest
    # per-locus fraction gives the least favourable remaining average.
    den = 1
    for d, _, _, _ in entries:
        den = den // gcd(den, d) * d
    totals = [0, 0, 0]
    highest = [0, 0, 0]
    for d, xz, xy, yz in entries:
        unit = den // d
        for index, numerator in enumerate((xz, xy, yz)):
            value = unit * numerator
            totals[index] += value
            highest[index] = max(highest[index], value)
    minimum = [a - b for a, b in zip(totals, highest)]
    cutoff = den * (n - 1)
    winners = [CHOICES[j] for j, v in enumerate(minimum) if v * 2 > cutoff]
    need(len(winners) < 2, "exclusive majority")
    return (
        n,
        (winners[0] if winners else "mixed"),
        str(Fraction(max(minimum), cutoff)),
        str(Fraction(max(totals), den * n)),
    )


def inspect(files, source, write):
    genes, tests, _, _, ledger = source
    stride = CELL.size * len(tests)
    grades = {}
    digest = []
    summed = []
    rows = []
    results = defaultdict(lambda: [0, 0, 0, 0, 0, 0])
    hashes = defaultdict(sha256)
    loci = {}
    for bandnames, stream in zip((MAIN, LATER), files):
        need(len(stream) == len(genes) * 4 * stride, "trial tape")
        for j, g in enumerate(genes):
            for slot, name in enumerate(bandnames):
                start = (4 * j + slot) * stride
                entry = stream[start : start + stride]
                hashes[name].update(entry)
                digest.append((name, g, sha256(entry).hexdigest()))
                stats = results[name]
                group = ledger[4 * j + slot // 2]
                for i, cell in enumerate(CELL.iter_unpack(entry)):
                    x, z, y, d, xz, xy, yz, u = cell
                    n = x * z * y * d
                    need(n == xz + xy + yz + u, "quartet partition")
                    if group["used"] == "0":
                        need(not any(cell), "empty projections")
                    if bandnames == LATER:
                        offset = (4 * j + 2 * (slot // 2) + 1) * stride + i * CELL.size
                        need(
                            CELL.unpack_from(files[0], offset)[:4] == cell[:4],
                            "later projection",
                        )
                    if n:
                        stats[0] += 1
                        stats[1] += n
                        stats[2] += xz
                        stats[3] += xy
                        stats[4] += yz
                        stats[5] += u
                        loci.setdefault((name, i), []).append((j, (n, xz, xy, yz)))
    for n in MAIN + LATER:
        summed.append((n, *results[n], hashes[n].hexdigest()))
    emit("counts.tsv", "panel measured quartets xz xy yz u sha256", summed, write)
    emit("digests.tsv.gz", "panel gene sha256", digest, write)
    for i, q in enumerate(tests):
        for name in MAIN + LATER:
            group = loci.get((name, i), [])
            values = tuple(
                grade([cell for g, cell in group if part == 0 or g % 2 == part - 1])
                for part in range(3)
            )
            grades[name, q] = values
            for part, detail in zip(PARTS, values):
                rows.append((name, q, part, *detail))
    emit(
        "scores.tsv.gz",
        "panel test part measured vote best_lower best_mean",
        rows,
        write,
    )
    return grades


def contrast(study, grades, write):
    cases = table(study / "g33/inputs/cases.tsv.gz")
    anchors = {r["node"]: r for r in table(study / "g33/inputs/candidates.tsv.gz")}
    base = table(study / "g35/results/decisions.tsv.gz")
    state = {r["node"]: r for r in base}
    need(
        len(anchors) == len(base) == len(state) == 11764 and len(cases) == 1064,
        "context",
    )
    observed = defaultdict(set)
    affected = defaultdict(set)
    compare = []
    witness = []
    pivots = defaultdict(set)
    for r in cases:
        node = r["node"]
        for role in ("base", "a", "b", "common"):
            q = r[role]
            if not q:
                continue
            for first, second in [("n1", "m134_1"), ("n2", "m234_2")]:
                left = grades[first, q]
                right = grades[second, q]
                a, b = left[0][1], right[0][1]
                same = a == b and a in COUNTER
                either = a in COUNTER or b in COUNTER
                mismatch = a in CHOICES and b in CHOICES and a != b
                halves = tuple(
                    g[1][1] == g[2][1] == g[0][1] and g[0][1] in CHOICES
                    for g in (left, right)
                )
                summary = (
                    node,
                    r["b_sha256"],
                    r["published"],
                    role,
                    q,
                    first[1],
                    left[0][0],
                    right[0][0],
                    a,
                    b,
                    int(same),
                    int(either),
                    int(mismatch),
                    int(all(halves)),
                )
                compare.append(summary)
                if role == "common":
                    continue
                pair = first, q
                observed[node].add(pair)
                if same:
                    affected[node].add(pair)
                if either:
                    pivots[node].add(pair)
                    witness.append(
                        (
                            *summary,
                            *[g[j][1] for g in (left, right) for j in (1, 2)],
                            state[node]["working"],
                            state[node]["strict"],
                        )
                    )
    header = "node b_sha256 published role test early n_native n_shared native shared counter either opposite stable_halves"
    emit("conditions.tsv.gz", header, compare, write)
    emit(
        "examples.tsv.gz",
        header
        + " native_even native_odd shared_even shared_odd g35_working g35_strict",
        witness,
        write,
    )
    band_summary = []
    by_early = [("n1", "m134_1"), ("n2", "m234_2")]
    for node, panels in sorted(observed.items()):
        for first, second in by_early:
            counts = Counter()
            for owner, q in sorted(panels):
                if owner != first:
                    continue
                left, right = (grades[b, q] for b in (first, second))
                a, b = left[0][1], right[0][1]
                counts["questions"] += 1
                counts["native"] += int(bool(left[0][0]))
                counts["shared"] += int(bool(right[0][0]))
                counts["both"] += int(bool(left[0][0] and right[0][0]))
                counts["one_counter"] += int((a in COUNTER) != (b in COUNTER))
                counts["mismatch"] += int(a in CHOICES and b in CHOICES and a != b)
                if a == b and a in CHOICES:
                    counts[a] += 1
                    if a in COUNTER:
                        counts["half_counter"] += int(
                            all(z[j][1] == a for z in (left, right) for j in (1, 2))
                        )
            keys = [
                "questions",
                "native",
                "shared",
                "both",
                "xz",
                "xy",
                "yz",
                "half_counter",
                "one_counter",
                "mismatch",
            ]
            band_summary.append([node, first[1], *(counts[k] for k in keys)])
    emit("scope.tsv.gz", "node early " + " ".join(keys), band_summary, write)
    kept = []
    changes = []
    strict = []
    for s in base:
        n = s["node"]
        w, h = int(s["working"]), int(s["strict"])
        disputed = bool(int(s["disputed"])) or anchors[n]["status"] == "crossing"
        need(s["id"] == anchors[n]["id"] and h <= w, n)
        block = bool(affected[n])
        alternate = bool(pivots[n])
        need(not block or alternate, "counter sensitivity")
        cells = (
            n,
            s["id"],
            s["prior"],
            s["state"],
            s["disputed"],
            anchors[n]["status"],
            w,
            h,
            len(observed[n]),
            len(affected[n]),
            len(pivots[n]),
            w * int(not block),
            h * int(not block),
            w * int(not alternate),
            h * int(not alternate),
        )
        kept.append(cells)
        if h and disputed:
            strict.append(cells)
        if w and alternate:
            changes.append(cells)
    need(len(strict) == 38, "strict challenges")
    titles = "node id prior state disputed g33_status working strict compared double either main_working main_strict any_working any_strict"
    emit("decisions.tsv.gz", titles, kept, write)
    emit("strict.tsv", titles, strict, write)
    emit("changed.tsv", titles, changes, write)
    print(
        "tested",
        sum(map(bool, observed.values())),
        "double",
        sum(map(bool, affected.values())),
    )
    print(
        "retained",
        [(titles.split()[j], sum(r[j] for r in kept)) for j in [6, 7, 11, 12, 13, 14]],
    )
    print("strict unresolved changes", [(r[0], r[9], r[10]) for r in strict if r[10]])
    print("context count", len(compare), len(witness))
    return {row[0] for row in changes if row[9]}


def adjacency(text):
    # Deliberately separate from the path-counter parser. An unweighted edge
    # is sufficient for a four-point split, including arbitrary polytomies.
    graph = []
    tips = {}
    stack = []
    for token in re.findall(r"\d+|[()]", text):
        if token == ")":
            stack.pop()
            continue
        vertex = len(graph)
        graph.append([])
        if stack:
            graph[stack[-1]].append(vertex)
            graph[vertex].append(stack[-1])
        if token == "(":
            stack.append(vertex)
        else:
            tips[int(token)] = vertex
    need(not stack, "parentheses")
    return graph, tips


def enumerate_distances(tree, eligible, matrix):
    graph, tips = adjacency(tree)
    if eligible is None:
        eligible = set(tips)
    else:
        eligible = eligible & tips.keys()
    areas = [set(nums(matrix[k])) & eligible for k in "xzyd"]
    if matrix["mode"] == "exclude":
        areas[3] = eligible - set.union(*areas)
    ids = [sorted(s) for s in areas]
    # Put the largest area in the innermost loop to reduce distance tables.
    order = sorted(range(4), key=lambda j: len(ids[j]))
    a, b, c, d = [[tips[v] for v in ids[i]] for i in order]
    distances = {}
    for leaf in a + b + c:
        values = [-1] * len(graph)
        values[leaf] = 0
        queue = [leaf]
        for node in queue:
            for nxt in graph[node]:
                if values[nxt] < 0:
                    values[nxt] = values[node] + 1
                    queue.append(nxt)
        distances[leaf] = values
    ab = ac = ad = u = 0
    for x in a:
        dx = distances[x]
        for z in b:
            dz = distances[z]
            xz = dx[z]
            for y in c:
                dy = distances[y]
                xy = dx[y]
                yz = dz[y]
                for out in d:
                    left = xz + dy[out]
                    centre = xy + dz[out]
                    right = yz + dx[out]
                    if left == centre == right:
                        u += 1
                    elif left < centre == right:
                        ab += 1
                    elif centre < left == right:
                        ac += 1
                    elif right < left == centre:
                        ad += 1
                    else:
                        raise ValueError("four-point violation")
    directions = [0, 0, 0, u]
    # Convert the three disjoint pairings without any node orientation.
    for j, count in enumerate((ab, ac, ad), 1):
        pair = {order[0], order[j]}
        if 0 not in pair:
            pair = set(range(4)) - pair
        directions[next(iter(pair - {0})) - 1] = count
    return tuple(map(len, ids)) + tuple(directions)


def smallest(study, source, stream, changed, write):
    genes, tests, _, trees, _ = source
    rows = []
    matrix = table(study / "g33/inputs/matrix.tsv.gz")
    queries = {
        r[k]
        for r in table(study / "g33/inputs/cases.tsv.gz")
        if r["node"] in changed
        for k in ("base", "a", "b")
    }
    for question in sorted(queries):
        i = tests.index(question)
        for k, panel in enumerate(MAIN):
            candidates = []
            for j, gene in enumerate(genes):
                counts = CELL.unpack_from(
                    stream, ((j * 4 + k) * len(tests) + i) * CELL.size
                )
                n = prod(counts[:4])
                if n:
                    candidates.append((n, j, counts))
            if not candidates:
                rows.append((question, panel, "-", 0, *(["-"] * 8)))
                continue
            n, j, expected = min(candidates)
            visible = None
            if k % 2 == 1:
                visible = set.intersection(
                    *(
                        set(map(int, re.findall(r"[0-9]+", trees[j * 4 + m]["tree"])))
                        for m in (2, 3)
                    )
                )
            got = enumerate_distances(trees[j * 4 + k // 2]["tree"], visible, matrix[i])
            need(got == expected, (question, panel, genes[j], expected, got))
            rows.append((question, panel, genes[j], n, *got))
    emit("four_point.tsv", "test panel gene n x z y d xz xy yz u", rows, write)
    print("four-point choices", sum(s[3] for s in rows))


def solve(study, source, folder, write):
    with (
        (folder / "cells.bin").open("rb") as f,
        (folder / "extra.bin").open("rb") as g,
        mmap.mmap(f.fileno(), 0, access=mmap.ACCESS_READ) as left,
        mmap.mmap(g.fileno(), 0, access=mmap.ACCESS_READ) as right,
    ):
        grades = inspect((left, right), source, write)
        changed = contrast(study, grades, write)
        smallest(study, source, left, changed, write)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--root", type=Path, default=Path("."), help="TIBO repository")
    cli.add_argument(
        "--temp", type=Path, help="parent directory for temporary C++ counts"
    )
    cli.add_argument(
        "--from-tapes",
        type=Path,
        help="instead of running C++ again, recheck previously computed cells.bin and extra.bin",
    )
    cli.add_argument(
        "--write", action="store_true", help="generate result tables beside this script"
    )
    cli.add_argument(
        "--compare",
        type=Path,
        help="after the independent run, optionally compare all eight primary .bin.gz digests",
    )
    args = cli.parse_args()
    study = args.root / "study"
    source = sources(study)
    if args.from_tapes:
        solve(study, source, args.from_tapes, args.write)
    else:
        with TemporaryDirectory(dir=args.temp) as folder:
            temp = Path(folder).resolve()
            compute(temp, source)
            compute(temp, source, True)
            solve(study, source, temp, args.write)

    if args.compare:
        for row in table(HERE / "counts.tsv"):
            panel = row["panel"]
            check = sha256()
            with gzip.open(args.compare / (panel + ".bin.gz"), "rb") as counter:
                for chunk in iter(lambda: counter.read(1 << 20), b""):
                    check.update(chunk)
            need(check.hexdigest() == row["sha256"], panel)
        print("All eight comparison tables agree.")


if __name__ == "__main__":
    main()
