"""G32. Exchange two sampled records while fixing all three reference tips."""

from collections import defaultdict
from itertools import product
from math import comb

from .kew3 import INPUTS, META, ROOT, SAMPLES, E, S, bridge, catalog, kew4, release_rows
from .quartet_rows import direction, encode, integers, leaves
from .systematics import check_file, dump, ensure, rows, tsv
from .systematics.tree import Index

PANEL = ROOT / "study/kew3/numeric"
PRIOR = ROOT / "study/pair_scope"
Q1 = "i10-n00092"
Q2 = "i10-n00094"
NODES = (Q1, Q2)
FOCI = {"S": S, "E": E}
DIR = ("AB", "AC", "AD", "U")
TABLE = tuple(f"{a}_{b}" for a in DIR for b in DIR)
SPLITS = ("together", "split", "unresolved")
REFERENCE = {"B1": (44, 53), "B2": (54, 67), "B": (44, 67), "C": (37, 42), "D": (36, 36)}
ARMS = {Q1: ("B", "C", "D"), Q2: ("B1", "B2", "C")}
DUAL = {"B_C": ("B", "C"), "B1_B2": ("B1", "B2")}


class Regions:
    def __init__(self):
        self.g10 = bridge()
        self.inverse = {n: k for k, n in self.g10.items()}
        scaffold = Index(
            {"id": r["node"], "parent": r["parent"], "sample": r["left"]}
            for r in rows(ROOT / "study/g27/g23/inputs/scaffold.tsv.gz")
        )

        # Work with descendant sets from actual edges, then compare the reported
        # consecutive ranges. The sample identifiers are never parsed as names.
        def two(k):
            u, v = scaffold.children[k]
            return u, v

        def tips(k):
            return {int(v) for v in scaffold.descendants(k)}

        f, b = two(Q1)
        b1, b2 = two(Q2)
        c1, larger = two(scaffold.parent[Q1])
        d, top = two(scaffold.parent[scaffold.parent[larger]])
        ensure(
            b == Q2 and larger == Q1 and tips(f) == {43} and top == scaffold.parent[Q1],
            "wrong reference split",
        )
        self.zones = {}
        for label, key in zip(("B1", "B2", "B", "C", "D"), (b1, b2, b, c1, d), strict=True):
            left, right = REFERENCE[label]
            members = tips(key)
            ensure(members == set(range(left, right + 1)), "reference interval")
            self.zones[label] = tuple(self.inverse[i] for i in sorted(members & self.inverse.keys()))
        assure = {"B1": 6, "B2": 4, "B": 10, "C": 3, "D": 1}
        ensure({k: len(v) for k, v in self.zones.items()} == assure, "registration coverage")
        self.reference = frozenset(self.g10) - {S}
        self.local = frozenset().union(*self.zones.values())
        ensure(
            len(self.local) == 14
            and self.local <= self.reference
            and S not in self.local
            and E not in self.reference,
            "incorrect focus",
        )
        self.full = {n: self.reference.difference(*(self.zones[s] for s in ARMS[n][:2])) for n in NODES}
        self.lookup = {str(i).encode(): i for i in (self.reference | {S, E})}
        self.small = {str(i).encode(): i for i in (self.local | {S, E})}
        self.age4 = {str(self.g10[i]).encode(): i for i in (self.local | {S})}

    def restrict(self, key, visible):
        return tuple(x for x in self.zones[key] if x in visible)

    def arms(self, node, visible, broad=False):
        a, b, c = ARMS[node]
        return (
            self.restrict(a, visible),
            self.restrict(b, visible),
            tuple(sorted(self.full[node] & visible)) if broad else self.restrict(c, visible),
        )

    def ordinal(self, members):
        return tuple(self.g10[q] for q in members)


def inputs(directory, plan=None):
    plan = plan or Regions()
    panel = kew4(directory)
    numbered = []
    for i, key in catalog()[1:]:
        tree = integers(panel[key], plan.age4)
        numbered.append({"gene": key, "ordinal": i, "leaves": len(leaves(tree)), "tree": encode(tree)})
    refs = [
        {"key": k, "k3": ",".join(map(str, g)), "left": ",".join(map(str, plan.ordinal(g)))}
        for k, g in plan.zones.items()
    ]
    origin = {
        k: check_file(p)
        for k, p in {
            "k3": PANEL / "manifest.json",
            "bridge": META / "pairs.tsv.gz",
            "k4": ROOT / "study/topologies/sources.jsonl",
            "k3_loci": SAMPLES / "loci.tsv",
            "registration": PRIOR / "runs.tsv",
        }.items()
    }
    return {"kew4": numbered, "regions.tsv": tsv(refs), "sources.json": dump(origin)}


def local_views(plan):
    """Numerical K3 trees and exact-matched K4 local projections in K3 row codes."""
    four = list(rows(INPUTS / "kew4.tsv.gz"))
    arrival = list(rows(PRIOR / "arrival.tsv"))
    seen = 0
    for i, gene, raw in release_rows(PANEL):
        if i:
            r = four[i - 1]
            prior = arrival[i - 1]
            ensure(
                gene == r["gene"] == prior["gene"] and int(r["ordinal"]) == i, "different gene order"
            )
            b = integers(r["tree"].encode())
            here = leaves(b)
            ensure(
                here <= plan.local | {S} and len(here) == int(r["leaves"]), "nonlocal Kew projection"
            )
            broad = prior["srr"] == prior["err"] == "1"
        else:
            b = None
            broad = True
        tree = integers(raw, plan.lookup if broad else plan.small)
        present = leaves(tree)
        if i:
            ensure(
                (S in present) == bool(int(prior["srr"])) and (E in present) == bool(int(prior["err"])),
                "source visibility",
            )
        else:
            ensure(present == plan.reference | {S, E}, "aggregate coverage")
        seen += 1
        yield i, gene, tree, present, b
    ensure(seen == len(four) + 1 == len(arrival) + 1 == 354, "ledger length")


class Metric:
    """Unrooted unit distances from a small set of endpoints, even on large trees."""

    def __init__(self, tree, starts):
        self.graph = defaultdict(list)
        next_id = 0

        def attach(t):
            nonlocal next_id
            if isinstance(t, int):
                ensure(t > 0 and t not in self.graph, "repeated or invalid terminal")
                self.graph[t] = []
                return t
            next_id -= 1
            n = next_id
            for branch in t:
                v = attach(branch)
                self.graph[n].append(v)
                self.graph[v].append(n)
            return n

        if tree is not None:
            attach(tree)
        self.present = {k for k in self.graph if k > 0}
        self.d = {}
        for k in set(starts) & self.present:
            dist = {k: 0}
            stack = [k]
            while stack:
                v = stack.pop()
                for u in self.graph[v]:
                    if u not in dist:
                        dist[u] = dist[v] + 1
                        stack.append(u)
            ensure(len(dist) == len(self.graph), "unconnected graph")
            self.d[k] = dist

    def focal_pairs(self, s=S, e=E):
        """Use the two-focal path. Same arm gives the pair; two arms at one vertex are unresolved."""
        d = self.d
        ensure(s != e and s in d and e in d, "missing focal")
        refs = self.present - {s, e}
        total = len(refs)
        segments = defaultdict(int)
        for x in refs:
            segments[d[s][x] - d[e][x]] += 1
        different = comb(total, 2) - sum(comb(c, 2) for c in segments.values())
        together = 0
        visits = set()
        v = s
        while v != e:
            following = None
            for u in self.graph[v]:
                if d[e][u] < d[e][v]:
                    ensure(following is None, "ambiguous path")
                    following = u
                elif d[s][u] > d[s][v]:
                    stack = [(v, u)]
                    n = 0
                    while stack:
                        prev, x = stack.pop()
                        if x > 0:
                            ensure(
                                x in refs
                                and x not in visits
                                and d[s][x] - d[e][x] == d[s][v] - d[e][v],
                                "invalid off-path arm",
                            )
                            n += 1
                            visits.add(x)
                        stack.extend((x, y) for y in self.graph[x] if y != prev)
                    together += comb(n, 2)
            ensure(following is not None, "truncated path")
            v = following
        unresolved = comb(total, 2) - different - together
        ensure(visits == refs and unresolved >= 0, "pair decomposition")
        return {
            "visible": total,
            "pairs": comb(total, 2),
            "together": together,
            "split": different,
            "unresolved": unresolved,
        }


def panel(d, node, f, a, b, c):
    return direction(d, f, a, b, c) if node == Q1 else direction(d, a, b, f, c)


def transition(d1, d2, node, f1, f2, groups):
    """Enumerate each matched reference triple once, including unresolved cases."""
    counted = [0] * 16
    aa, bb, cc = groups
    for a, b in product(aa, bb):
        i, j, k = (f1, a, b) if node == Q1 else (a, b, f1)
        l, m, n = (f2, a, b) if node == Q1 else (a, b, f2)
        for c in cc:
            x = direction(d1, i, j, k, c)
            y = direction(d2, l, m, n, c)
            counted[x * 4 + y] += 1
    ensure(sum(counted) == len(aa) * len(bb) * len(cc), "incorrect triple denominator")
    return counted


def marginals(counted):
    return tuple(sum(counted[k : k + 4]) for k in range(0, 16, 4)), tuple(
        sum(counted[k::4]) for k in range(4)
    )
