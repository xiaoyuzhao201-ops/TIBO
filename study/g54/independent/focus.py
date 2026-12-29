"""G54 selected counterexample. Reroot at e and count leaf pairs at each common ancestor."""

import argparse
import re
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

from study.g40.constraints.history import Universe, check, read
from study.g40.constraints.provenance import decide
from study.g40.constraints.storage import Tables, destination
from study.g49.independent.merge import order
from tibo.published_panels import numerical

from .audit import HERE
from .merge import registration, role

PANEL = "z24-loci"
ANCHOR = "tbuf8473715781a38cf67ec"
UNIT = "tbubbdab3d5f01568cf441b"
NODES = ("i10-n00468", "i10-n00474", "i10-n00496")
HEAD = "x z y d A B C U"
ARMS = {"O": ("A", "C", "D"), "I": ("C", "L", "R")}


def setup(study):
    u = Universe(study)
    refs, extra, paths, children, parent = registration(u)
    lookup = {r["record"]: r for r in read(study / "voucher2/incidence.tsv.gz")}
    complete = [a for a in paths if all(a in v for v in refs.values())]
    check(complete == [ANCHOR], "unexpected three-study anchor")
    raw = []
    for unit in (UNIT, ANCHOR):
        for record in sorted(u.records[unit]):
            r = lookup[record]
            raw.append((unit, record, r["study"], r["sample"], r["tip"]))
    numbers = {
        u.unit[key]: int(row["tip"])
        for key, row in lookup.items()
        if row["study"] == "nuclear" and u.unit[key] in refs[PANEL]
    }
    e = int(extra[UNIT, PANEL][1])
    victim = numbers[ANCHOR]
    check((e, victim) == (9131, 9134), "leaf registration")
    arms = {}
    for k in NODES:
        groups = defaultdict(set)
        for x, t in numbers.items():
            z = role(paths[x], k, "O", children, parent)
            groups[z].add(t)
            if z == "A":
                groups[role(paths[x], k, "I", children, parent)].add(t)
        for q, v in ARMS.items():
            before = tuple(groups[g] for g in v)
            after = tuple(arm - {victim} for arm in before)
            check(sum(map(len, before)) - sum(map(len, after)) == 1, "not in query")
            arms[k, q] = before, after
    return raw, arms, e, victim


class AtLeaf:
    """Tips are positive, unnamed internal vertices negative. Do not resolve multifurcations."""

    def __init__(self, tree, e):
        edges = defaultdict(list)
        self.tips = set()
        stack = []
        next_id = 0
        for x in re.findall(rb"[0-9]+|[()]", tree):
            if x == b")":
                stack.pop()
                continue
            if x == b"(":
                next_id -= 1
                k = next_id
            else:
                k = int(x)
                check(k > 0 and k not in self.tips, "duplicate tip")
                self.tips.add(k)
            if stack:
                p = stack[-1]
                edges[p].append(k)
                edges[k].append(p)
            if k < 0:
                stack.append(k)
        check(not stack and tree.endswith(b";"), "unbalanced tree")
        self.e = e
        if e not in self.tips:
            return
        self.parent = {e: None}
        self.order = [e]
        for k in self.order:
            for child in edges[k]:
                if child != self.parent[k]:
                    self.parent[child] = k
                    self.order.append(child)
        check(len(self.order) == len(edges), "disconnected tree")

    def result(self, groups, q):
        a, b, c = tuple(g & self.tips for g in groups)
        h = int(self.e in self.tips)
        widths = (
            (h, len(a), len(b), len(c)) if q == "O" else (len(b), len(c), h, len(a))
        )
        if not (h and a and b and c):
            return (*widths, 0, 0, 0, 0)
        # The first pair that merges in a tree rooted at e determines
        # the tip paired with e. Count all possible third tips by subtrees.
        nc = defaultdict(int, dict.fromkeys(c, 1))
        for k in reversed(self.order[1:]):
            nc[self.parent[k]] += nc[k]
        check(nc[self.e] == len(c), "third-colour coverage")
        A = B = C = U = 0
        for x in a:
            branch = {}
            t = x
            while t != self.e:
                branch[self.parent[t]] = t
                t = self.parent[t]
            for y in b:
                t = y
                while self.parent[t] not in branch:
                    t = self.parent[t]
                common = self.parent[t]
                under_x, under_y = nc[branch[common]], nc[t]
                A += under_y
                B += under_x
                C += len(c) - nc[common]
                U += nc[common] - under_x - under_y
        check(
            min(A, B, C, U) >= 0 and A + B + C + U == len(a) * len(b) * len(c),
            "three-colour sum",
        )
        return *widths, A, B, C, U


def grades(study):
    old = {}
    for file in ("g40/scores/profiles.tsv.gz", "g54/scores/changes.tsv.gz"):
        after = int(file.startswith("g54"))
        for r in read(study / file):
            k, q = r["node"], r["question"]
            if (
                k in NODES
                and r["panel"] == PANEL
                and r["unit"] == UNIT
                and r.get("anchor", ANCHOR) == ANCHOR
            ):
                old[k, q, after] = tuple(
                    r[h] for h in ["n", "vote", "n0", "half0", "n1", "half1"]
                )
    check(len(old) == 12, "missing source profile")
    return old


def score(observations):
    rows = []
    for group, parity in (("all", None), ("even", 0), ("odd", 1)):
        votes = [
            v for i, v in observations.items() if parity is None or i % 2 == parity
        ]
        c = [Fraction(v[2], sum(v)) for v in votes]
        avg = sum(c) / len(c) if c else ""
        floor = (sum(c) - max(c)) / (len(c) - 1) if len(c) >= 2 else ""
        rows.append((group, len(c), decide(votes), avg, floor))
    return rows


def compare(study, history):
    for r in read(study / "g49/independent/profiles.tsv"):
        if r["panel"] != PANEL or r["node"] not in NODES:
            continue
        for x in read(study / "g49/independent/cells.tsv.gz"):
            if x["profile"] != r["profile"]:
                continue
            key = r["node"], r["question"], int(x["position"]), 0
            check(history[key] == tuple(int(x[h]) for h in HEAD.split()), "G49 cell")


def run(study, out, trees):
    destination(out)
    files = Tables(HERE, out)
    raw, arms, e, victim = setup(study)
    files.table("records.tsv", "unit record study sample tip", raw)
    files.table(
        "roles.tsv",
        "node question affected first second third",
        [
            (
                k,
                q,
                ARMS[q][next(i for i, v in enumerate(a) if victim in v)],
                *map(len, a),
            )
            for (k, q), (a, b) in arms.items()
        ],
    )
    markers = order(study)[PANEL]
    expected = grades(study)
    values = {}
    if trees:
        for i, (gene, tree) in enumerate(numerical(trees, PANEL)):
            check(gene == markers[i], "marker order")
            t = AtLeaf(tree, e)
            for (k, q), versions in arms.items():
                for j, sets in enumerate(versions):
                    values[k, q, i, j] = t.result(sets, q)
    else:
        for r in read(HERE / "focus_cells.tsv.gz"):
            i = int(r["position"])
            check(markers[i] == r["locus"], "marker order")
            key = r["node"], r["question"], i, int(r["removed"])
            check(key not in values, "duplicate cell")
            values[key] = tuple(int(r[h]) for h in HEAD.split())
    check(len(values) == len(markers) * len(arms) * 2, "cell coverage")
    compare(study, values)
    counts = []
    rows = []
    for k, q in arms:
        original, revised = {}, {}
        for i, gene in enumerate(markers):
            first, second = [values[k, q, i, j] for j in range(2)]
            check(
                all(0 <= y <= x for x, y in zip(first, second)), "removal added counts"
            )
            for j, x in enumerate((first, second)):
                a, b, c, d, *g = x
                check(a * b * c * d == sum(g), "bad denominator")
                counts.append((k, q, i, gene, j, *x))
                if sum(g):
                    (original if not j else revised)[i] = g
        kept = {i: original[i] for i in revised}
        absent = {i: g for i, g in original.items() if i not in revised}
        for name, registry in (
            ("original", original),
            ("retained", kept),
            ("lost", absent),
            ("revised", revised),
        ):
            scored = score(registry)
            if name in ("original", "revised"):
                observed = tuple(str(a) for row in scored for a in row[1:3])
                check(
                    observed == expected[k, q, int(name == "revised")],
                    ("reported grades", k, q, name, observed),
                )
            rows.extend((k, q, name, *s) for s in scored)
    files.table(
        "focus_cells.tsv.gz", "node question position locus removed " + HEAD, counts
    )
    files.table("focus.tsv", "node question cohort half n vote meanC minC", rows)
    files.table("focus_manifest.tsv", "file rows sha256", files.manifest.copy())


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--study", type=Path, default=HERE.parents[1])
    p.add_argument("--out", type=Path)
    p.add_argument("--trees", type=Path)
    a = p.parse_args()
    run(a.study, a.out, a.trees)
