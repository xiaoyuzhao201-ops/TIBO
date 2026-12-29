"""Rebuild G28 projected intervals from record-level data, before applying G37."""

import csv
import gzip
import json
from collections import Counter, defaultdict
from dataclasses import dataclass
from hashlib import sha256
from pathlib import Path

HERE = Path(__file__).resolve().parent
LAYERS = ("working", "strict")


def read(path):
    old = csv.field_size_limit()
    try:
        csv.field_size_limit(max(old, 2_000_000))
        with (
            gzip.open(path, "rt", encoding="ascii")
            if path.suffix == ".gz"
            else path.open(encoding="ascii")
        ) as f:
            yield from csv.DictReader(f, delimiter="\t")
    finally:
        csv.field_size_limit(old)


def verified(folder, *names):
    manifest = json.loads((folder / "manifest.json").read_text(encoding="utf8"))
    for name in names:
        data = gzip.decompress((folder / name).read_bytes())
        check(
            len(data) == manifest[name]["bytes"]
            and sha256(data).hexdigest() == manifest[name]["sha256"],
            ("input digest", folder / name),
        )


def check(test, detail):
    if not test:
        raise ValueError(detail)


def sign(prefix, ids):
    return prefix + sha256("\0".join(sorted(ids)).encode("ascii")).hexdigest()[:20]


def items(s):
    return s.split(",") if s else []


class Union:
    def __init__(self, values):
        self.root = {k: k for k in values}

    def find(self, k):
        while self.root[k] != k:
            self.root[k] = self.root[self.root[k]]
            k = self.root[k]
        return k

    def join(self, members):
        i = self.find(members[0])
        for r in members[1:]:
            self.root[self.find(r)] = i

    def parts(self):
        d = defaultdict(list)
        for r in self.root:
            d[self.find(r)].append(r)
        return d.values()


class Universe:
    def __init__(self, study):
        self.study = study
        d = study / "registry/inputs"
        verified(d, "records.tsv.gz", "clades.tsv.gz")
        verified(study / "g28/results", "units.tsv.gz", "sets.tsv.gz", "claims.tsv.gz")
        raw = {}
        groups = defaultdict(list)
        self.focal = set()
        for row in read(d / "records.tsv.gz"):
            rec = row["record"]
            if row["study"] == "kew4":
                self.focal.add(rec)
            check(rec == f"tbm{int(rec[3:]):06d}" and int(rec[3:]) not in raw, rec)
            for p in ("previous", "expanded"):
                groups[p, row[p]].append(rec)
            raw[int(rec[3:])] = rec
        check(len(raw) == 30770 and len(self.focal) == 20475, "population")
        reg = Union(raw.values())
        for (_, k), m in groups.items():
            check(sign("tbu", m) == k, k)
            reg.join(m)
        self.records = {sign("tbu", m): tuple(m) for m in reg.parts()}
        self.unit = {r: k for k, m in self.records.items() for r in m}
        self.all = set(self.records)
        check(
            len(self.records) == 22005
            and all(
                len(self.focal.intersection(m)) <= 1 for m in self.records.values()
            ),
            "units",
        )
        # Keep *single*-anchor historical edges separate: they restrict a
        # non-trivial target through inclusion/disjointness, not block identity.
        # Pure historical edges do act as indivisible units on the raw records.
        cuts = []
        views = set()
        pure = {}

        for row in read(d / "clades.tsv.gz"):
            rr = [raw[int(i)] for i in row["records"].split(",")]
            check(len(rr) == len(set(rr)) and sign("tbg", rr) == row["id"], row["id"])
            views.update(items(row["views"]))
            ix = self.focal.intersection(rr)
            if not ix:
                reg.join(rr)
                pure[row["id"]] = rr
            else:
                cuts.append((row["id"], tuple(ix), rr))
        check(len(views) == 18, "historical sources")
        self.atom = {}
        self.size = []
        self.anchor_mask = 0
        self.blocks = {}
        self.bbit = {}
        self.components = []
        self.multi = {}
        # A registration unit contains at most one anchor. An equivalence
        # component here can contain many anchors and several extra units.

        which = {}
        for j, m in enumerate(reg.parts()):
            bit = 1 << j
            self.size.append(len(m))
            for r in m:
                self.atom[r] = j
            centers = self.focal.intersection(m)

            attached = {self.unit[r] for r in centers}
            if centers:
                self.anchor_mask |= bit
            bs = frozenset(self.unit[r] for r in m) - attached
            if len(centers) > 1 or (centers and bs):
                code = sign("atom", m)
                if len(centers) > 1:
                    self.multi[code] = tuple(sorted(centers))
                edges = sorted(
                    label for label, subset in pure.items() if subset[0] in m
                )
                self.components.append(
                    (
                        code,
                        len(centers),
                        ",".join(sorted(centers)),
                        ",".join(sorted(bs)),
                        ",".join(sorted(attached | bs)),
                        ",".join(sorted(m)),
                        ",".join(edges),
                    )
                )
            if bs:
                code = sign("b", bs)
                check(code not in self.blocks, code)
                self.blocks[code] = bs
                self.bbit[code] = bit
                for u in bs:
                    which[u] = code
        self.full = (1 << len(self.size)) - 1
        self.extra_mask = sum(self.bbit.values())
        check(self.anchor_mask | self.extra_mask == self.full, "atom cover")
        units = set()
        for row in read(study / "g28/results/units.tsv.gz"):
            k = row["unit"]
            members = items(row["records"])
            check(k not in units and sorted(members) == sorted(self.records[k]), k)
            units.add(k)
            check(
                row["block"] == which.get(k, "")
                and self.focal.intersection(members) == set(items(row["anchor"])),
                k,
            )
        check(units == self.all, "G28 unit cover")
        self.sets = {}
        self.bits = {}
        for row in read(study / "g28/results/sets.tsv.gz"):
            k = row["key"]
            e = items(row["units"])
            check(
                k not in self.sets
                and sign("e", e) == k
                and len(e) == int(row["n"]) == len(set(e)),
                k,
            )
            b = frozenset(which[u] for u in e)
            check(sum(len(self.blocks[x]) for x in b) == len(e), ("split", k))
            self.sets[k] = b
            self.bits[k] = sum(self.bbit[x] for x in b)
        self.cuts = []
        for k, ix, rr in cuts:
            coverage = Counter(self.atom[r] for r in rr)
            touched = sum(1 << a for a in coverage)
            inside = sum(1 << a for a, n in coverage.items() if self.size[a] == n)
            self.cuts.append((k, ix, touched, inside))

    def units(self, anchors, blocks):
        return {self.unit[r] for r in anchors}.union(*(self.blocks[b] for b in blocks))

    def identity(self, units):
        records = [r for k in units for r in self.records[k]]
        return sign("tbg", records), len(records)


class AnchorTree:
    def __init__(self, u, path):
        self.child = defaultdict(list)
        self.parent = {}
        self.keys = {}
        self.order = []
        self.term = {}
        names = {}
        for row in read(path):
            k = row["source"]
            a = row["id"]
            p = row["parent"]
            check(
                a not in names
                and k not in self.parent
                and (p in names if p else not names),
                k,
            )
            names[a] = k
            self.keys[k] = a
            self.parent[k] = names[p] if p else None
            if p:
                self.child[names[p]].append(k)
            else:
                self.root = k
            if row["sample"]:
                check(row["sample"] == a and a in u.focal, k)
                self.term[k] = a
        self.leaves = []
        self.span = {}

        def visit(k):
            start = len(self.leaves)
            self.order.append(k)
            if k in self.term:
                check(not self.child[k], ("leaf with children", k))
                self.leaves.append(self.term[k])
            else:
                check(len(self.child[k]) >= 2, k)
                for j in self.child[k]:
                    visit(j)
                check(sign("tbc", self.leaves[start:]) == self.keys[k], k)
            self.span[k] = (start, len(self.leaves))

        visit(self.root)
        check(
            len(self.order) == len(self.parent)
            and len(self.leaves) == len(u.focal)
            and set(self.leaves) == u.focal,
            "focal leaves",
        )
        self.inside = [k for k in self.order if k not in self.term]

    def anchors(self, k):
        a, b = self.span[k]
        return self.leaves[a:b]


def valid(m, cuts):
    return all(not m & ~inside or not hit & ~m for _, hit, inside in cuts)


def exact(lo, hi, cuts):
    """Branch on comparability with each equal-projection historical edge.
    Count the overlap once. Any overlap must equal that entire raw edge."""
    if lo & ~hi:
        return 0, 0, 0
    for idx, (_, hit, inside) in enumerate(cuts):
        if not hi & ~inside or not hit & ~lo:
            continue
        tail = cuts[idx + 1 :]
        a, left, h = exact(lo, hi & inside, tail)
        b, x, y = exact(lo | hit, hi, tail)
        if not a:
            return b, x, y
        if not b:
            return a, left, h
        check(not h & ~x, "non-monotone comparability")
        return a + b - int(h == x), left, y
    return 1 << (hi ^ lo).bit_count(), lo, hi


@dataclass(slots=True)
class Target:
    node: str
    key: str
    low: frozenset
    high: frozenset
    bands: tuple
    ways: int
    lo_id: str
    hi_id: str


def resolve(u, t, k, row, lo, hi, cuts, anchor_bits):
    ways, bottom, top = exact(lo, hi, cuts)
    check(
        int(row["ways"]) == ways and int(row["anchors"]) == len(t.anchors(k)),
        ("count", k, ways),
    )
    check(
        row["target"] == t.keys[k]
        and row["status"] == ("none" if ways == 0 else "one" if ways == 1 else "many"),
        k,
    )
    if not ways:
        check(
            not any(row[f] for f in ("bands", "low", "high", "historical"))
            and int(row["shown"]) == 0,
            k,
        )
        return None
    hist = {
        label
        for label, hit, cap in cuts
        if hit == cap and not bottom & ~hit and not hit & ~top and valid(hit, cuts)
    }
    check(
        hist == set(items(row["historical"])) and len(hist) == int(row["shown"]),
        ("historical", k),
    )
    core = bottom & u.anchor_mask
    check(core == top & u.anchor_mask == anchor_bits, ("anchor projection", k))
    check(row["bands"], ("missing bands", k))
    chain = []
    prev = None
    total = 1
    for number, pair in enumerate(items(row["bands"]), 1):
        a, b = pair.split("/")
        left = u.sets[a]
        right = u.sets[b]
        check(left <= right and (prev is None or prev == left), ("chain", k))
        x = core | u.bits[a]
        y = core | u.bits[b]
        check(
            not x & ~y
            and not bottom & ~x
            and not y & ~top
            and x & u.extra_mask == u.bits[a]
            and y & u.extra_mask == u.bits[b],
            ("band extrema", k),
        )
        # Every selection in [x,y] respects every equal edge. An omitted hit
        # and a chosen outsider must be two different atoms to give a crossing.
        for label, hit, cap in cuts:
            missing, outsider = hit & ~x, y & ~cap
            check(
                not missing or not outsider or (missing | outsider).bit_count() == 1,
                ("crossing", k, label),
            )
        blocks = right - left
        check((y ^ x).bit_count() == len(blocks), ("band dimension", k))
        if prev is None:
            check(x == bottom, ("minimum", k))
            low = left
        prev = right
        total += (1 << len(blocks)) - 1
        chain.append((number, tuple(sorted(blocks))))
    check(y == top and total == ways, ("exact cover", k))
    for mark, extra, side in [("low", low, "min"), ("high", prev, "max")]:
        members = u.units(t.anchors(k), extra)
        name, n = u.identity(members)
        check(
            row[mark] == name
            and (len(members), n)
            == (int(row[side + "_units"]), int(row[side + "_records"])),
            ("membership", k, mark),
        )
    return Target(
        k, row["target"], low, prev, tuple(chain), ways, row["low"], row["high"]
    )


def reconstruct(u, layer):
    d = u.study
    for folder in ("g27/g25", "g37"):
        verified(d / f"{folder}/results", f"{layer}.tsv.gz")
    verified(d / "g37/results", f"whole_{layer}.tsv.gz")
    old = AnchorTree(u, d / f"g27/g25/results/{layer}.tsv.gz")
    new = AnchorTree(u, d / f"g37/results/{layer}.tsv.gz")
    check(
        new.root == old.root and all(old.keys[k] == v for k, v in new.keys.items()),
        "G37 target mismatch",
    )
    for k in new.order[1:]:
        ancestor = old.parent[k]
        while ancestor not in new.keys:
            ancestor = old.parent[ancestor]
        check(ancestor == new.parent[k], ("G37 parent", k))
    claims = {
        r["node"]: r
        for r in read(d / "g28/results/claims.tsv.gz")
        if r["layer"] == layer
    }
    check(claims.keys() == set(old.inside[1:]), "G28 targets")
    rank = {r: i for i, r in enumerate(old.leaves)}
    interval = {v: k for k, v in old.span.items()}
    n = len(rank)
    ending = [0] * (n + 1)
    starting = [0] * (n + 1)
    eq = defaultdict(list)
    aggregate = defaultdict(int)
    cap = defaultdict(lambda: u.full)
    anchors = {}
    for k, raw in old.term.items():
        aggregate[k] = anchors[k] = 1 << u.atom[raw]
    for label, ix, hit, inside in u.cuts:
        start = min(rank[r] for r in ix)
        h = max(rank[r] for r in ix) + 1
        if h - start != len(ix) or (start, h) not in interval:
            continue
        k = interval[start, h]
        eq[k].append((label, hit, inside))
        aggregate[k] |= hit
        cap[k] &= inside
    # Prefix by end and suffix by start see all and only incomparable anchor groups.
    below = {}
    for k in reversed(old.order):
        a, b = old.span[k]
        ending[b] |= aggregate[k]
        starting[a] |= aggregate[k]
        if k in old.term:
            continue
        touched = 0
        core = 0
        for c in old.child[k]:
            touched |= aggregate.pop(c)
            core |= anchors[c]
        below[k] = touched
        aggregate[k] |= touched
        anchors[k] = core
    for i in range(1, n + 1):
        ending[i] |= ending[i - 1]
        starting[n - i] |= starting[n - i + 1]
    found = {}
    census = Counter()
    failures = []
    multi = [
        (name, sorted((rank[r], r) for r in rr)) for name, rr in sorted(u.multi.items())
    ]

    for k in old.inside[1:]:
        a, b = old.span[k]
        p = old.parent[k]
        upper = cap[p] & ~(ending[a] | starting[b])
        cap[k] &= cap[p]
        x = resolve(u, old, k, claims[k], below[k], upper, eq[k], anchors[k])
        # A target splitting even one equivalence component is impossible.
        # Save a witness per split and an explicit residual for other failures.
        split = []
        for name, members in multi:
            if (
                members[0][0] >= b
                or members[-1][0] < a
                or (a <= members[0][0] and members[-1][0] < b)
            ):
                continue
            included = [r for i, r in members if a <= i < b]
            excluded = [r for i, r in members if not a <= i < b]
            if included and excluded:
                split.append((name, min(included), min(excluded)))
        check(x is None or not split, ("multi-anchor component split", k))
        if x is None:
            for witness in split or [("", "", "")]:
                failures.append((layer, k, *witness))
        retained = k in new.keys
        census["kept" if retained else "removed", claims[k]["status"]] += 1
        if retained and x is not None:
            found[k] = x
    return new, found, census, failures
