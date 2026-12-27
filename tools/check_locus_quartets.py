"""Audit focal four-colour counts from local topology files only.

No production tree parser, projection, quartet routine or external dependencies.
By default all 353 loci and the four named focal edges are required. A smaller
staging directory can be checked explicitly with --partial --folder PATH.
"""
import argparse
import csv
from collections import defaultdict
from decimal import Decimal
from fractions import Fraction
import gzip
from itertools import product
from math import prod
from pathlib import Path
import re
import sys

DATA = Path(__file__).resolve().parents[1] / "data"
N = 20475
TOTAL = N + 10
FOCUS = ("k4-n00233", "k4-n00091", "k4-n06070", "k4-n08958")
PATH = tuple(f"k4-n{i:05d}" for i in (3, 35, 55, 8561, 8562, 8576, 8726, 8727, 8741,
                                     8742, 8746, 8748, 8750, 8752, 8754, 8756, 8758))
CONTROL = "k4-n20095"
FIELDS = ("a", "b", "c", "d", "ab", "ac", "bc")
ZERO = (0, 0, 0, 0)
UNITS = tuple(tuple(int(i == j) for j in range(4)) for i in range(4))


def check(ok, message):
    if not ok:
        raise ValueError(message)


def rows(path, fields):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        check(reader.fieldnames and set(fields) <= set(reader.fieldnames)
              and len(reader.fieldnames) == len(set(reader.fieldnames)), f"{path}: invalid header")
        for row in reader:
            check(None not in row and None not in row.values(), f"{path}:{reader.line_num}: malformed")
            yield row


def domains(folder, selected=FOCUS):
    outgroups = list(rows(folder / "outgroups.tsv", ("tip", "label")))
    labels = {int(r["tip"]): r["label"] for r in outgroups}
    check(len(outgroups) == len(labels) == len(set(labels.values())) == 10
          and set(labels) == set(range(N + 1, TOTAL + 1))
          and [labels[k] for k in sorted(labels)] == sorted(labels.values()),
          "outgroup labels/indices do not match the declared order")
    parent, tips, children = {}, {}, defaultdict(list)
    for r in rows(DATA / "kew4/kew4.tsv.gz", ("id", "parent", "sample")):
        k, p, s = r["id"], r["parent"], r["sample"]
        check(k and k not in parent and (not p or p in parent), f"invalid Kew parent at {k}")
        parent[k] = p
        children[p].append(k)
        if s:
            check(re.fullmatch(r"k4-s[0-9]{5}", s), f"invalid Kew tip {s}")
            tips[k] = int(s[4:])
    check(len(tips) == N and set(tips.values()) == set(range(1, N + 1)), "Kew sample IDs")
    check(len(children[""]) == 1 and all(len(children[k]) == (0 if k in tips else 2) for k in parent),
          "Kew tree shape")

    def below(node):
        todo, result = [node], set()
        while todo:
            k = todo.pop()
            if k in tips:
                result.add(tips[k])
            else:
                todo.extend(children[k])
        return result

    colours = {}
    for k in selected:
        a, b = children[k]
        c, = [x for x in children[parent[k]] if x != k]
        groups = [below(x) for x in (a, b, c)]
        check(sum(map(len, groups)) == len(set.union(*groups)) and set.union(*groups) == below(parent[k]),
              f"{k}: invalid colour partition")
        colour = [UNITS[3]] * (TOTAL + 1)
        for i, group in enumerate(groups):
            for x in group:
                colour[x] = UNITS[i]
        colours[k] = colour
    return colours


def parse(newick):
    """Return an append-only postorder table. Children have smaller IDs than parents."""
    stack, nodes, leaves = [], [], {}
    need_subtree = True
    check(newick.endswith(";"), "missing tree terminator")
    for token in re.findall(r"[0-9]+|[^0-9]", newick[:-1]):
        if token == "(":
            check(need_subtree, "unexpected opening parenthesis")
            stack.append([])
        elif token == ",":
            check(stack and not need_subtree, "unexpected comma")
            need_subtree = True
        elif token == ")":
            check(stack and not need_subtree, "unexpected closing parenthesis")
            kids = stack.pop()
            check(len(kids) == (2 if stack else 3), "nonbinary unrooted topology")
            if stack:
                stack[-1].append(len(nodes))
            nodes.append(tuple(kids))
        else:
            check(stack and need_subtree and token.isdigit(), "unexpected Newick token")
            x = int(token)
            check(1 <= x <= TOTAL and x not in leaves, f"invalid tip {x}")
            leaves[x] = len(nodes)
            stack[-1].append(len(nodes))
            nodes.append(x)
            need_subtree = False
    check(not stack and not need_subtree and len(nodes) == 2 * len(leaves) - 2,
          "incomplete unrooted tree")
    return nodes, leaves


def counts(nodes, colours):
    """Assign each quartet to the directed edge leaving its D-side fork."""
    below = []
    for node in nodes:
        if isinstance(node, int):
            below.append(colours[node])
        else:
            x, y = below[node[0]], below[node[1]]
            below.append((x[0]+y[0], x[1]+y[1], x[2]+y[2], x[3]+y[3]))
    # The Newick root is a degree-three vertex, not a fourth direction.
    x, y = below[-1], below[nodes[-1][2]]
    totals = (x[0]+y[0], x[1]+y[1], x[2]+y[2], x[3]+y[3])
    ab = ac = bc = 0
    for i, node in enumerate(nodes):
        if isinstance(node, int):
            continue
        x, y = below[node[0]], below[node[1]]
        z = below[i]
        other = (totals[0]-z[0], totals[1]-z[1], totals[2]-z[2], totals[3]-z[3])
        for l, r, far in ((x, y, other), (x, other, y), (other, y, x)):
            # l and r separate D and its partner. far contains both remaining colours.
            if far[0]:
                ab += far[0] * far[1] * (l[2]*r[3] + r[2]*l[3])
                ac += far[0] * far[2] * (l[1]*r[3] + r[1]*l[3])
            if far[1]:
                bc += far[1] * far[2] * (l[0]*r[3] + r[0]*l[3])
    check(ab + ac + bc == prod(totals), "four-colour sum identity failed")
    return totals + (ab, ac, bc)


def distances(nodes, leaves, selected):
    """Unweighted pair distances by symmetric differences of root-edge paths."""
    parent = {}
    for i, node in enumerate(nodes):
        if isinstance(node, tuple):
            for child in node:
                parent[child] = i
    paths = {}
    for x in selected:
        node = leaves[x]
        edges = set()
        while node in parent:
            edges.add(node)
            node = parent[node]
        paths[x] = edges
    return {(x, y): len(paths[x] ^ paths[y]) for x in selected for y in selected}


def brute(groups, dist):
    result = [0, 0, 0]
    for a, b, c, d in product(*groups):
        costs = (dist[a,b] + dist[c,d], dist[a,c] + dist[b,d], dist[b,c] + dist[a,d])
        best, second, last = sorted(costs)
        check(best < second == last, "four-point condition failed")
        result[costs.index(best)] += 1
    return tuple(map(len, groups)) + tuple(result)


def sample(nodes, leaves, ordered, colours):
    groups = [[] for _ in range(4)]
    for tip in ordered:
        groups[colours[tip].index(1)].append(tip)
    # Include both ends, and thus an outgroup when one is present in D.
    groups = [sorted({g[0], g[len(g)//2], g[-1]}) if g else [] for g in groups]
    selected = {x: UNITS[i] for i, group in enumerate(groups) for x in group}
    dist = distances(nodes, leaves, selected)
    exact = brute(groups, dist)
    observed = counts(nodes, defaultdict(lambda: ZERO, selected))
    check(observed == exact, f"distance audit failed: {observed} != {exact}")
    return sum(exact[4:])


def topologies(n):
    """Generate all small labelled unrooted binary trees by splitting edges."""
    if n == 3:
        yield "(1,2,3)"
        return
    for tree in topologies(n - 1):
        for pos, ch in enumerate(tree):
            if not pos or ch not in "(123456":
                continue
            end = pos + 1
            if ch == "(":
                depth = 1
                while depth:
                    depth += (tree[end] == "(") - (tree[end] == ")")
                    end += 1
            yield tree[:pos] + "(" + tree[pos:end] + "," + str(n) + ")" + tree[end:]


def self_test():
    trees = tests = total = 0
    for n, expected in ((4, 3), (5, 15), (6, 105)):
        cases = list(topologies(n))
        check(len(cases) == len(set(cases)) == expected, "small-tree generator")
        assignments = [xs for xs in product(range(4), repeat=n) if len(set(xs)) == 4
                       and (n == 4 or [xs.index(i) for i in range(4)] == sorted(xs.index(i) for i in range(4)))]
        for case in cases:
            nodes, leaves = parse(case + ";")
            dist = distances(nodes, leaves, leaves)
            trees += 1
            for xs in assignments:
                groups = [[i for i, x in enumerate(xs, 1) if x == g] for g in range(4)]
                direct = brute(groups, dist)
                check(counts(nodes, [ZERO] + [UNITS[i] for i in xs]) == direct, "small-tree audit")
                tests += 1
                total += sum(direct[4:])
    print(f"synthetic trees={trees} assignments={tests} quartets={total}")


def audit(folder, partial):
    expected = (DATA / "loci/genes.txt").read_text().splitlines()
    check(len(expected) == len(set(expected)) == 353, "expected 353 distinct loci")
    expected = set(expected)
    colours = domains(folder)
    focus = {}
    for r in rows(folder / "focus.tsv.gz", ("locus", "node", *FIELDS)):
        if r["node"] not in colours:
            continue
        key = (r["locus"], r["node"])
        check(key not in focus and key[0] in expected, f"unexpected focus row: {key}")
        focus[key] = tuple(int(r[k]) for k in FIELDS)
    seen = set()
    totals = {k: [0] * len(FIELDS) for k in FOCUS}
    informative = defaultdict(int)
    direct = mismatches = 0
    for row in rows(folder / "topologies.tsv.gz", ("locus", "tree")):
        locus = row["locus"]
        check(locus not in seen and locus in expected, f"unexpected locus {locus}")
        seen.add(locus)
        nodes, leaves = parse(row["tree"])
        ordered = sorted(leaves)
        for k in FOCUS:
            key = (locus, k)
            check(key in focus, f"missing focus row {key}")
            answer = counts(nodes, colours[k])
            recorded = focus.pop(key)
            if answer != recorded:
                mismatches += 1
                if mismatches <= 10:
                    print(f"{key}: recomputed {answer} != recorded {recorded}", file=sys.stderr)
            direct += sample(nodes, leaves, ordered, colours[k])
            informative[k] += all(answer[:4])
            for i, value in enumerate(answer):
                totals[k][i] += value
    check(seen and not focus, "missing tree or unused focus record")
    check(partial or seen == expected, f"incomplete coverage: {len(seen)}/353")
    print("PARTIAL" if partial else "COMPLETE", f"loci={len(seen)} rows={len(seen)*len(FOCUS)}",
          f"informative={sum(informative.values())} direct_quartets={direct} mismatches={mismatches}")
    print("node", "informative", *FIELDS, "total", sep="\t")
    for k, values in totals.items():
        print(k, informative[k], *values, sum(values[4:]), sep="\t")
    check(not mismatches, f"{mismatches} focal rows with mismatched integer counts")


def path_cells(folder, selected):
    order = [r["locus"] for r in rows(folder / "manifest.tsv", ("locus",))]
    check(len(order) == len(set(order)) == 353 and set(order) ==
          set((DATA / "loci/genes.txt").read_text().splitlines()), "manifest coverage")
    cells = {}
    for r in rows(folder / "quartets.tsv.gz", ("node", "ordered_counts")):
        node = r["node"]
        if node in selected:
            packed = r["ordered_counts"].split(";")
            check(len(packed) == len(order) and node not in cells, f"{node}: bad packed row")
            cells[node] = {k: tuple(map(int, cell.split(","))) for k, cell in zip(order, packed)}
    check(cells.keys() == set(selected), "incomplete path coverage")
    return cells, set(order)


def six(value):
    """Round a nonnegative rational to six significant figures, with exact ties to even."""
    if not value:
        return Decimal(0)
    power = len(str(value.numerator)) - len(str(value.denominator))
    if value < Fraction(10) ** power:
        power -= 1
    return Decimal(round(value / Fraction(10) ** (power - 5))).scaleb(power - 5)


def matching(row, f, q):
    if not all(row[f"{field}{i}"] for field in ("f", "q") for i in (1, 2, 3)):
        return "missing"
    modes = []
    for perm, tag in (((0, 1, 2), "AB,AC,BC"), ((0, 2, 1), "AB,BC,AC")):
        if all(values[j] == Decimal(row[field + str(i + 1)])
               for field, values in (("f", f), ("q", q)) for i, j in enumerate(perm)):
            modes.append(tag)
    return "/".join(modes) or "-"


def audit_path(folder):
    selected = PATH + (CONTROL,)
    colours = domains(folder, selected)
    cells, remaining = path_cells(folder, selected)
    kew = {r["id"]: r for r in rows(DATA / "kew4/kew4.tsv.gz", ("id", "parent"))
           if not r["sample"]}
    check(all(kew[b]["parent"] == a for a, b in zip(PATH, PATH[1:])), "not a continuous path")
    informative = defaultdict(int)
    sums = {k: [Fraction(0) for _ in range(3)] for k in selected}
    mismatches = 0
    for row in rows(folder / "topologies.tsv.gz", ("locus", "tree")):
        locus = row["locus"]
        check(locus in remaining, f"unexpected or duplicate locus {locus}")
        remaining.remove(locus)
        nodes, _ = parse(row["tree"])
        for k in selected:
            answer = counts(nodes, colours[k])
            recorded = cells[k].pop(locus)
            if answer != recorded:
                mismatches += 1
                if mismatches <= 10:
                    print(f"{locus}/{k}: {answer} != {recorded}", file=sys.stderr)
            denom = prod(answer[:4])
            if denom:
                informative[k] += 1
                for i, value in enumerate(answer[4:]):
                    sums[k][i] += Fraction(value, denom)
    check(not remaining and not any(cells.values()), "missing topology or unused cells")
    print(f"PATH loci=353 nodes={len(selected)} cells={353*len(selected)}",
          f"informative={sum(informative.values())} mismatches={mismatches}")
    print("node", "parent", "n", "F_ab", "F_ac", "F_bc", "Q_ab", "Q_ac", "Q_bc",
          "parent_match", "own_match", sep="\t")
    for k in selected:
        parent = kew[k]["parent"]
        n = informative[k]
        check(n and sum(sums[k]) == n, f"{k}: invalid exact score sum")
        f = tuple(map(six, sums[k]))
        q = tuple(six(value / n) for value in sums[k])
        print(k, parent, n, *f, *q, matching(kew[parent], f, q), matching(kew[k], f, q), sep="\t")
    check(not mismatches, f"{mismatches} path cells with mismatched integer counts")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--folder", type=Path, default=DATA / "loci")
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument("--partial", action="store_true")
    modes.add_argument("--path", action="store_true", help="check the 17-edge path and one control")
    modes.add_argument("--self-test", action="store_true", help="run the synthetic check only")
    args = parser.parse_args()
    csv.field_size_limit(sys.maxsize)
    self_test()
    if args.path:
        audit_path(args.folder)
    elif not args.self_test:
        audit(args.folder, args.partial)
