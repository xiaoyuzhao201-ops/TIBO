"""G33. Project original branches onto an exact, common set of run records."""

from collections import Counter, defaultdict
from hashlib import sha256

from . import ROOT
from .benchmark import deliver
from .exterior import Layers, listed
from .kew3 import META, bridge, release_rows
from .paired_trees import PANEL
from .quartet_rows import integers
from .systematics import check_file, dump, ensure, rows
from .window_counts import RESULTS as G31

HOME = ROOT / "study/g33"
INPUTS = HOME / "inputs"
COUNTS = HOME / "counts"
RESULTS = HOME / "results"
VERSION = "g20261227.33"
SCAFFOLD = ROOT / "study/g27/g23/inputs/scaffold.tsv.gz"
COLUMNS = ("x", "z", "y", "d")
ZONES = ("base", "a", "b", "common")
CANDIDATES = G31 / "N_working.tsv.gz"
STRICT = G31 / "N_strict.tsv.gz"


def sha(s):
    return sha256(s.encode("ascii")).hexdigest()


def first(bits):
    return (bits & -bits).bit_length() or ""


def species_tree(raw, paired):
    """Number original branches by opening parenthesis, including the root."""
    stack = [(integers(raw), "")]
    internal = 0
    tips = {}

    def walk():
        nonlocal internal
        while stack:
            t, parent = stack.pop()
            if isinstance(t, int):
                key = f"r3-l{t:05}"
                ensure(t not in tips, "duplicate species tip")
                tips[t] = key
                yield key, parent, 1 << (paired[t] - 1) if t in paired else 0
            else:
                internal += 1
                key = f"r3-n{internal:05}"
                ensure(t and len(t) > 1, "invalid species tree")
                yield key, parent, 0
                stack.extend((v, key) for v in reversed(t))

    tree = Layers(walk())
    ensure(set(paired) <= tips.keys(), "registration absent from tree")
    return (
        tree,
        {v: tips[k] for k, v in paired.items()},
        [n for n in tree.names if n.startswith("r3-n")],
    )


def crossing_masks(a, tree, tips):
    """A crossing B contains a tip of A, but no ancestor containing all of A can cross."""
    found = set()
    seen = set()
    rem = a
    while rem:
        tip = rem & -rem
        rem ^= tip
        p = tree.parents[tips[tip.bit_length()]]
        while p and p not in seen:
            seen.add(p)
            b = tree.members[p]
            if a & b == a:
                break
            if b & ~a:
                found.add(b)
            p = tree.parents[p]
    return found


def extent(k, tree, names):
    """Each group includes its original ancestors, even after a repeated projection."""
    counts = {n: int(n not in names) for n in tree.names}
    for n in reversed(tree.names[1:]):
        counts[tree.parents[n]] += counts[n]
    ensure(counts[tree.names[0]] == k, "source tip count")
    return counts


class Tests:
    """Store test identity on the expanded arms. Compress D only when storing it."""

    def __init__(self, u):
        self.u = u
        self.index = {}
        self.tests = []
        self.matrix = []

    def add(self, x, z, y, d):
        if not d:
            return ""
        tag = (x, z, y, d)
        if tag in self.index:
            return self.index[tag]
        total = x | z | y | d
        ensure(
            all(tag) and not total & ~self.u and total.bit_count() == sum(i.bit_count() for i in tag),
            "invalid arms",
        )
        full = [listed(i) for i in tag]
        sig = sha("|".join(full))
        key = "g33-" + sig[:20]
        self.index[tag] = key
        self.tests.append(
            dict(
                test=key,
                **{c: i.bit_count() for c, i in zip(COLUMNS, tag, strict=True)},
                sha256=sig,
                **{"min_" + c: first(i) for c, i in zip(COLUMNS, tag, strict=True)},
            )
        )
        outside = self.u ^ total
        include = d.bit_count() < outside.bit_count()
        self.matrix.append(
            {
                "test": key,
                "mode": "include" if include else "exclude",
                "x": full[0],
                "z": full[1],
                "y": full[2],
                "d": full[3] if include else listed(outside),
            }
        )
        return key


def scoped_rows(file):
    return {r["source"]: r["id"] for r in rows(file) if r["parent"] and not r["sample"]}


def produce(folder=INPUTS, verify=True):
    links = bridge()
    u = sum(1 << (i - 1) for i in links.values())
    work, strict = scoped_rows(CANDIDATES), scoped_rows(STRICT)
    ensure(
        len(work) == 11764 and len(strict) == 2788 and strict.items() <= work.items(), "wrong N layers"
    )
    scaffold = list(rows(SCAFFOLD))
    leafid = {r["node"] for r in scaffold if r["sample"]}
    left = Layers(
        (r["node"], r["parent"], (1 << (int(r["left"]) - 1)) & u if r["left"] else 0) for r in scaffold
    )
    ensure(
        {r["node"]: r["id"] for r in scaffold if r["node"] in work} == work
        and not work.keys() & leafid,
        "changed scaffold",
    )
    orig_a = extent(20475, left, set(left.names) - leafid)
    _, name, raw = next(release_rows(PANEL))
    right, tips, branches = species_tree(raw, links)
    orig_b = extent(10709, right, set(branches))
    ensure(
        name == "species" and u == left.members[left.names[0]] == right.members[right.names[0]],
        "different registration",
    )
    h = {}

    def code(m):
        if m not in h:
            h[m] = sha(listed(m))
        return h[m]

    def position(n, tree, m, count):
        size = m.bit_count()
        return {
            "node": n,
            "parent": tree.parents[n],
            "full": count[n],
            "projected": size,
            "sha256": code(m),
        }

    pubs = []
    by_b = defaultdict(list)
    for n in branches[1:]:
        m = right.members[n]
        by_b[m].append(n)
        pubs.append(position(n, right, m, orig_b))
    by_a = defaultdict(list)
    for n in left.names:
        if n in work:
            by_a[left.members[n]].append(n)
    plan = Tests(u)
    cases = []
    outcomes = []
    for a, sources in by_a.items():
        same = by_b.get(a, [])
        selected = []
        if a.bit_count() < 2:
            label = "singleton" if a else "empty"
        elif a == u:
            label = "universe"
        else:
            selected = sorted(crossing_masks(a, right, tips), key=code)
            label = "displayed" if same else "crossing" if selected else "compatible"
            ensure(not (same and selected), "crossing a displayed clade")
        for n in sources:
            outcomes.append(
                dict(
                    **position(n, left, a, orig_a),
                    id=work[n],
                    strict=int(n in strict),
                    status=label,
                    equal_sources=len(same) if label == "displayed" else 0,
                    opponents=len(selected),
                    source_opponents=sum(len(by_b[b]) for b in selected),
                )
            )
        for b in selected:
            x, z, y, d = a & b, a & ~b, b & ~a, u & ~(a | b)
            ensure(x and z and y, "no crossing")
            pairs_a = [left.nearest(n, d) for n in sources]
            pairs_b = [right.nearest(t, d) for t in by_b[b]]
            pa, da = pairs_a[0]
            pb, db = pairs_b[0]
            ensure(len(set(pairs_a)) == len(set(pairs_b)) == 1, "projection-dependent exterior")
            both = da & db
            record = {
                "b_sha256": code(b),
                "a_sha256": code(a),
                "published": ",".join(by_b[b]),
                "a_ancestor": pa,
                "b_ancestor": pb,
                "x": x.bit_count(),
                "z": z.bit_count(),
                "y": y.bit_count(),
                "d": d.bit_count(),
                "da": da.bit_count(),
                "db": db.bit_count(),
                "c": both.bit_count(),
                "rest": (d & ~(da | db)).bit_count(),
            }
            for zone, outer in zip(ZONES, (d, da, db, both), strict=True):
                record[zone] = plan.add(x, z, y, outer)
            for n in sources:
                cases.append(dict(node=n, id=work[n], strict=int(n in strict), **record))
    ensure(
        len(h) == len(set(h.values())) and len(plan.tests) == len({r["test"] for r in plan.tests}),
        "digest collision",
    )
    ensure(
        len(outcomes) == len(work) and len(cases) == sum(r["opponents"] for r in outcomes),
        "missed cases",
    )
    dual = {(r["a_sha256"], r["b_sha256"]) for r in cases}
    summary = {
        "version": VERSION,
        "paired": u.bit_count(),
        "universe": code(u),
        "published": len(pubs),
        "by_projection": len(by_b),
        "working": dict(Counter(r["status"] for r in outcomes)),
        "strict": dict(Counter(r["status"] for r in outcomes if r["strict"])),
        "candidates": len(by_a),
        "cases": len(cases),
        "unique": len(dual),
        "edges": sum(r["source_opponents"] for r in outcomes),
        "no_exterior": sum(not r["d"] for r in cases),
        "no_common": sum(not r["c"] for r in cases),
        "identical_near": sum(r["a"] == r["b"] != "" for r in cases),
        "identical_all": sum(r["base"] == r["a"] == r["b"] != "" for r in cases),
        "queries": len(plan.tests),
    }
    files = [SCAFFOLD, CANDIDATES, STRICT, META / "pairs.tsv.gz", PANEL / "manifest.json"]
    sources = {str(p.relative_to(ROOT)): check_file(p) for p in files}
    deliver(
        folder,
        dict(
            published=pubs,
            candidates=outcomes,
            cases=cases,
            tests=plan.tests,
            matrix=plan.matrix,
            **{"summary.json": dump(summary), "source.json": dump(sources)},
        ),
        verify,
    )
    return summary


def expand(r, u):
    """Read a compact include/exclude record without altering the visible pool."""
    ensure(r["mode"] in ("include", "exclude"), "unrecognised encoding")
    arms = {k: {int(i) for i in r[k].split(",") if i} for k in COLUMNS}
    all_used = set().union(*arms.values())
    ensure(
        all_used <= u
        and len(all_used) == sum(map(len, arms.values()))
        and all(arms[k] for k in COLUMNS[:3]),
        "non-disjoint arms",
    )
    if r["mode"] == "exclude":
        arms["d"] = u - all_used
    return arms
