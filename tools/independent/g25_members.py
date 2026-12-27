"""Independent G25 membership reconstruction from public G23/G24 records.

Find nearest exterior donors via the LCA with the nearest occupied leaf to
either side in tip order. No G25 output or project package is read by build().
"""

import argparse
import gzip
import json
import sys
from collections import defaultdict
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import itertools

from g24_votes import (
    ALL,
    F,
    N,
    bitmask,
    check,
    group,
    index,
    records,
    registration,
    scopes,
    sizes,
)

SOURCES = ("origin", "node", "branch", "test")
ARM_NAMES = ("d", "da", "db", "shared", "retry_a", "retry_b")


@dataclass(slots=True)
class Case:
    source: tuple
    registry: tuple
    chain: tuple
    x: int
    z: int
    y: int
    d: int
    da: int
    db: int
    shared: int
    retry_a: int
    retry_b: int
    anc_a: str
    anc_b: str
    retry_anc_a: str
    retry_anc_b: str

    def query(self, field):
        return self.registry, self.x, self.z, self.y, getattr(self, field)


class TipOrder:
    def __init__(self, parent, values):
        self.parent = parent
        self.depth = {}
        self.cache = {}
        self.tips = []
        self.ids = []
        self.start = {}
        self.stop = {}
        self.children = defaultdict(list)
        for k, p in parent.items():
            check((p in self.depth if p else not self.depth), "root and parent order")
            self.depth[k] = (self.depth[p] + 1) if p else 0
            self.children[p].append(k)
            if k in values:
                self.start[k] = self.stop[k] = len(self.tips)
                self.tips.append(k)
                self.ids.append(values[k])
        for k in reversed(parent):
            c = self.children[k]
            if k in values:
                check(not c, "terminal has children")
                continue
            check(
                len(c) >= 2
                and all(self.stop[u] + 1 == self.start[v] for u, v in itertools.pairwise(c)),
                "noncontiguous descendants",
            )
            self.start[k] = self.start[c[0]]
            self.stop[k] = self.stop[c[-1]]

    def region(self, k):
        # Unregistered leaves use zero and are never eligible.
        if k not in self.cache:
            self.cache[k] = bitmask(self.ids[self.start[k] : self.stop[k] + 1]) & ~1
        return self.cache[k]

    def lca(self, a, b):
        while self.depth[a] > self.depth[b]:
            a = self.parent[a]
        while self.depth[b] > self.depth[a]:
            b = self.parent[b]
        while a != b:
            a, b = self.parent[a], self.parent[b]
        return a

    def near(self, k, d):
        check(d and not (d & self.region(k)), "exterior definition")
        # Ancestors occupy intervals. Any ancestor admitting a donor must
        # contain the first external donor in at least one direction.
        choices = []
        for seq in (
            range(self.start[k] - 1, -1, -1),
            range(self.stop[k] + 1, len(self.ids)),
        ):
            for j in seq:
                if (d >> self.ids[j]) & 1:
                    choices.append(self.lca(k, self.tips[j]))
                    break
        check(bool(choices), "no exterior tip")
        anc = max(choices, key=self.depth.__getitem__)
        want = self.region(anc) & d
        check(
            want
            and all(
                not (self.region(u) & d)
                for u in self.children[anc]
                if self.start[u] <= self.start[k] <= self.stop[u]
            ),
            "nonminimal ancestor",
        )
        return anc, want

    def equivalents(self, b):
        targets = self.region(b)
        k = b
        while self.parent[k] and self.region(self.parent[k]) == targets:
            k = self.parent[k]
        result = []
        while k:
            result.append(k)
            k = next((c for c in self.children[k] if self.region(c) == targets), "")
        return set(result)


def peer_orders(root, old, reg):
    topo = {}
    labels = {
        (group(r), int(r["right"])): r["peer_sample"]
        for r in records(old, "matching")
        if group(r) in ALL
    }
    for k in ALL[1:]:
        src = json.loads(gzip.decompress((root / "site/data" / (k[0] + ".json.gz")).read_bytes()))[
            "rows"
        ]
        reverse = {j: i for i, j in reg[k].items()}
        tips = {}
        parent = {}
        for i, (p, b, s, *_) in enumerate(src):
            check((p == -1 if not i else 0 <= p < i) and b not in parent, "peer keys")
            parent[b] = src[p][1] if i else ""
            if s:
                ordinal = len(tips) + 1
                tips[b] = reverse.get(ordinal, 0)
                if tips[b]:
                    check(labels[k, ordinal] == s, "wrong matched leaf")
        tree = TipOrder(parent, tips)
        check(tree.region(src[0][1]) == bitmask(reg[k]), "peer mapping incomplete")
        topo[k] = tree
    return topo


def projected_parts(reg, a, node, b, branch):
    first = a.region(node) & reg
    other = b.region(branch) & reg
    return first & other, first & ~other, other & ~first, reg & ~(first | other)


def old_queries(folder, universes, origin):
    comparison = index(records(folder, "comparisons"), "test")
    out = {}
    for row in records(folder, "matrix"):
        t = row["test"]
        c = comparison.pop(t)
        k = group(c)
        if origin == "g23" and (k not in ALL or c["kind"] != "all"):
            continue
        check(not row["exclude"], "unexpected exclusions")
        x, z, y = [bitmask(map(int, row[key].split(","))) for key in "xzy"]
        d = universes[k] & ~(x | z | y)
        parts = x, z, y, d
        nums = tuple(map(int.bit_count, parts))
        check(
            all(parts) and nums == sizes(c) and sum(nums) == int(c["n"]) == universes[k].bit_count(),
            "wrong test sizes",
        )
        out[t] = c, parts
    check(not comparison, "unvisited original comparisons")
    return out


def build(root):
    old = root / "study/g23/inputs"
    new = root / "study/g24/inputs"
    reg = registration(old, new)
    worlds = {k: bitmask(ids) for k, ids in reg.items()}
    g, ref, *_ = scopes.inputs(root)
    a = TipOrder(g.parent, g.tip)
    b = TipOrder(ref.parent, ref.tip)
    peers = peer_orders(root, old, reg)
    sources = {}
    for t, (r, parts) in old_queries(old, worlds, "g23").items():
        k = group(r)
        node, branch = r["node"], r["branch"]
        peer = peers[k]
        chain = tuple(r["projected"].split(","))
        check(
            len(chain) == len(set(chain)) and set(chain) == peer.equivalents(branch),
            "incomplete chain",
        )
        check(
            projected_parts(worlds[k], a, node, peer, branch) == parts,
            ("G23 original grouping", t),
        )
        x, z, y, d = parts
        na, da = a.near(node, d)
        nb, db = peer.near(branch, d)
        for q in chain:
            check(
                peer.near(q, d) == (nb, db),
                ("different nearest among collapsed branches", q),
            )
        key = "g23", node, branch, t
        sources[key] = Case(key, k, chain, x, z, y, d, da, db, da & db, da, db, na, nb, na, nb)
    check(len(sources) == 2220, "wrong G23 source count")
    tests = old_queries(new, worlds, "g24")
    projections = index(records(new, "projections"), "node", "branch", "peer", "policy")
    used = set()
    for row in records(new, "crossings"):
        node, branch = row["node"], row["branch"]
        x, z, y, d = projected_parts(worlds[F], a, node, b, branch)
        check(
            all((x, z, y, d)) and tuple(map(int.bit_count, (x, z, y, d))) == sizes(row),
            "Kew crossing",
        )
        na, da = a.near(node, d)
        nb, db = b.near(branch, d)
        for k in ALL:
            w = worlds[k]
            src = projections.pop((node, branch, *k))
            t = src["test"]
            parts = x & w, z & w, y & w, d & w
            check(
                bool(t) == all(parts) and sizes(src) == tuple(map(int.bit_count, parts)),
                "G24 scope",
            )
            if not t:
                continue
            check(
                group(tests[t][0]) == k and tests[t][1] == parts,
                "G24 original grouping",
            )
            used.add(t)
            pa, pb = da & w, db & w
            ra, rb = da, db
            ua, ub = na, nb
            if k != F:
                ua, ra = a.near(node, d & w)
                ub, rb = b.near(branch, d & w)
                check(not pa or (ua, ra) == (na, pa), "unexpected research on nonempty A")
                check(not pb or (ub, rb) == (nb, pb), "unexpected research on nonempty B")
            key = "g24", node, branch, t
            check(key not in sources, "duplicate context")
            sources[key] = Case(key, k, (branch,), *parts, pa, pb, pa & pb, ra, rb, na, nb, ua, ub)
    check(
        not projections and set(tests) == used and len(sources) == 3580,
        "wrong overall scope",
    )
    return sources


COLS = ("base", "a", "b", "common", "fresh_a", "fresh_b")
TOKENS = tuple(str(i).encode("ascii") for i in range(N + 1))
BITS = tuple(tuple(i for i in range(8) if b & (1 << i)) for b in range(256))
FULL = tuple(b",".join(TOKENS[p : p + 8]) for p in range(0, N + 1, 8))


@lru_cache(maxsize=384)
def encoded(m):
    items = []
    for j, b in enumerate(m.to_bytes((m.bit_length() + 7) // 8, "little")):
        if b == 255:
            items.append(FULL[j])
        elif b:
            items.extend(TOKENS[8 * j + offset] for offset in BITS[b])
    return b",".join(items)


def signature(query):
    return scopes.sha(b"|".join(encoded(m) for m in query[1:]))


def tally(subset):
    return {
        "contexts": len(subset),
        "original_branches": sum(len(s.chain) for s in subset),
        "no_a": sum(not s.da for s in subset),
        "no_b": sum(not s.db for s in subset),
        "both_missing": sum(not (s.da | s.db) for s in subset),
        "a_unchanged": sum(s.da == s.d for s in subset),
        "b_unchanged": sum(s.db == s.d for s in subset),
        "both_unchanged": sum(s.da == s.db == s.d for s in subset),
        "same_nonempty": sum(s.da == s.db and bool(s.da) for s in subset),
        "disjoint_nonempty": sum(bool(s.da) and bool(s.db) and not s.shared for s in subset),
        "empty_intersection": sum(not s.shared for s in subset),
        "a_refound": sum(s.da != s.retry_a for s in subset),
        "b_refound": sum(s.db != s.retry_b for s in subset),
    }


def summarize(cases):
    queries = {s.query(f) for s in cases.values() for f in ARM_NAMES}
    stats = {
        "contexts": len(cases),
        "unique_queries": len(queries),
        "empty_queries": sum(not q[-1] for q in queries),
    }
    for origin in ("g23", "g24"):
        stats[origin] = tally([s for key, s in cases.items() if key[0] == origin])
    stats["by_panel"] = {"/".join(k): sum(q[0] == k for q in queries) for k in ALL}
    return stats


def ledger(cases):
    sig = {}
    out = []
    for key, case in sorted(cases.items()):
        row = dict(zip(SOURCES, key))
        row.update(
            peer=case.registry[0],
            policy=case.registry[1],
            chain=",".join(case.chain),
            ancestor_a=case.anc_a,
            ancestor_b=case.anc_b,
            ancestor_fresh_a=case.retry_anc_a,
            ancestor_fresh_b=case.retry_anc_b,
        )
        for k in "xzy":
            row[k] = getattr(case, k).bit_count()
        for label, f in zip(COLS, ARM_NAMES):
            q = case.query(f)
            if q not in sig:
                sig[q] = signature(q)
            row[label] = q[-1].bit_count()
            row[label + "_signature"] = sig[q]
        out.append(row)
    return scopes.tsv(out)


def shape(c):
    if not (c.da | c.db):
        return "both_empty"
    if not c.da:
        return "empty_a"
    if not c.db:
        return "empty_b"
    if c.da == c.db:
        return "unchanged" if c.da == c.d else "same"
    if not c.shared:
        return "disjoint"
    if c.shared in (c.da, c.db):
        return "nested"
    return "partial"


def check_inputs(root, cases):
    folder = root / "study/g25/inputs"
    manifest = json.loads((folder / "manifest.json").read_text())
    names = {n + ".tsv.gz" for n in ("matching", "contexts", "comparisons", "matrix")}
    check(names == set(manifest), "incomplete input ledger")
    for name, meta in manifest.items():
        buf = gzip.decompress((folder / name).read_bytes())
        check(meta == {"sha256": scopes.sha(buf), "bytes": len(buf)}, ("digest", name))
    del buf
    previous = index(
        (r for r in records(root / "study/g23/inputs", "matching") if group(r) in ALL),
        "peer",
        "policy",
        "left",
    )
    previous.update(
        index(
            (r for r in records(root / "study/g24/inputs", "matching") if group(r) == F),
            "peer",
            "policy",
            "left",
        )
    )
    check(
        index(records(folder, "matching"), "peer", "policy", "left") == previous,
        "G25 registration",
    )
    del previous
    expected = defaultdict(set)
    for s in cases.values():
        for f in ARM_NAMES:
            expected[s.query(f)].add(s.source)
    saved = index(records(folder, "contexts"), *SOURCES)
    check(set(saved) == set(cases), "G25 source roster")
    tests = {}
    refs = {}
    for key, case in cases.items():
        r = saved[key]
        check(group(r) == case.registry, ("mapping", key))
        check(r["projected"].split(",") == list(case.chain), ("collapsed branches", key))
        check(
            (
                r["ancestor_a"],
                r["ancestor_b"],
                r["fresh_ancestor_a"],
                r["fresh_ancestor_b"],
            )
            == (case.anc_a, case.anc_b, case.retry_anc_a, case.retry_anc_b),
            ("ancestors", key),
        )
        counts = (case.d, case.da, case.db, case.shared, case.d & ~(case.da | case.db))
        check(
            tuple(int(r[k]) for k in ("d", "da", "db", "overlap", "remaining"))
            == tuple(map(int.bit_count, counts)),
            ("D sizes", key),
        )
        check(r["shape"] == shape(case), ("D relationship", key))
        for label, f in zip(COLS, ARM_NAMES):
            t = r[label]
            q = case.query(f)
            check(
                t and tests.setdefault(t, q) == q and refs.setdefault(q, t) == t,
                ("inconsistent query deduplication", key, f, t),
            )
    check(set(expected) == set(refs), "query coverage")
    worlds = {
        k: bitmask(d)
        for k, d in registration(root / "study/g23/inputs", root / "study/g24/inputs").items()
    }
    details = index(records(folder, "comparisons"), "test")
    check(set(details) == set(tests), "query keys")
    for row in records(folder, "matrix"):
        t = row["test"]
        r = details.pop(t)
        query = tests[t]
        k, x, z, y, d = query
        nums = tuple(m.bit_count() for m in (x, z, y, d))
        check(
            group(r) == k and sizes(r) == nums and r["signature"] == signature(query),
            ("query signature", t),
        )
        check(int(r["n"]) == worlds[k].bit_count(), ("registry size", t, r["n"]))
        check(row["mode"] in ("exclude", "include"), ("unknown D mode", t))
        last = worlds[k] & ~(x | z | y | d) if row["mode"] == "exclude" else d
        for field, m in zip("xzyd", (x, z, y, last)):
            check(row[field].encode("ascii") == encoded(m), ("matrix member", t, field))
    check(not details, "missing matrices")
    return tests, saved


def main(a):
    cases = build(a.root)
    if a.out:
        with a.out.open("xb") as f:
            f.write(ledger(cases))
    if a.verify:
        check_inputs(a.root, cases)
    print(json.dumps(summarize(cases), indent=2, sort_keys=True))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path.cwd())
    parser.add_argument("--out", type=Path, help="write a new standalone context signature table")
    parser.add_argument(
        "--verify",
        action="store_true",
        help="also verify G25 inputs against reconstruction",
    )
    main(parser.parse_args())
