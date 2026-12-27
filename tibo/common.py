"""G28. One raw set per anchor clade across several historical conditions.

Sort equal-projection branches by size and try every position of the unknown
set in that order. Each position becomes one interval of whole blocks. This
approach never needs to combine different old topologies into a single tree.
"""

from collections import defaultdict
from dataclasses import dataclass
from functools import lru_cache
from hashlib import sha256

from . import ROOT
from .extensions import LAYERS, POLICIES, Context, Target, decimal
from .registry import FITS, REGISTRATIONS, VIEWS
from .systematics import ensure, rows
from .systematics.compare import signature
from .systematics.tree import Index

ARCHIVE = ROOT / "study/g28"
VERSION = "g20261227.28"
DEFAULT = "all18"
LAYERS27 = ROOT / "study/g27/g25/results"
NONCORE = {"previous_extent", "expanded_extent", "expanded_stable", "expanded_tested"}


def indices(mask):
    while mask:
        x = mask & -mask
        yield x.bit_length() - 1
        mask -= x


def tiers():
    values = {DEFAULT: (VIEWS, True), "core14": (tuple(v for v in VIEWS if v not in NONCORE), True)}
    for name in FITS:
        values[name] = (tuple(f"{p}_{name}" for p in REGISTRATIONS), True)
    for old in REGISTRATIONS:
        for n in (8, 7):
            group = tuple(f"{old}_{k}" for k in FITS[-n:])
            key = f"{old}{n}"
            values[key] = (group, False)
            values[key + "_both"] = (group, True)
    for view in VIEWS:
        values["omit_" + view] = (tuple(x for x in VIEWS if x != view), True)
    return values


SCOPES = tiers()


def anchors(layer):
    ensure(layer in LAYERS, "unknown layer")
    h = Target(Index(rows(LAYERS27 / (layer + ".tsv.gz"))))
    ensure(all(k == "tbc" + signature(g) for k, g in h.groups.items()), "G27 group ID")
    ensure(len(h.groups) == {"working": 11782, "strict": 2795}[layer], "G27 version")
    return h


class Blocks:
    """Partition optional records by closure of the required indivisible sets."""

    def __init__(self, size, links):
        owner = list(range(size))

        def top(i):
            while owner[i] != i:
                owner[i] = owner[owner[i]]
                i = owner[i]
            return i

        for pair in links:
            ensure(0 < pair < (1 << size), "invalid block")
            it = indices(pair)
            root = top(next(it))
            for i in it:
                j = top(i)
                if root != j:
                    a, b = sorted((root, j))
                    owner[b] = root = a
        parts = defaultdict(int)
        for i in range(size):
            parts[top(i)] |= 1 << i
        self.parts = tuple(parts.values())
        self.full = (1 << size) - 1
        self.all = (1 << len(parts)) - 1
        lookup = [0] * size
        for j, mask in enumerate(self.parts):
            for i in indices(mask):
                lookup[i] = 1 << j
        self.lookup = tuple(lookup)
        # Both functions are used for many repeated intervals. Bound cache
        # retention per partition and never share masks between partitions.
        self.touched = lru_cache(maxsize=32768)(self._touched)
        self.whole = lru_cache(maxsize=32768)(self._whole)
        self.unpack = lru_cache(maxsize=32768)(self._unpack)

    def _touched(self, raw):
        result = 0
        for i in indices(raw):
            result |= self.lookup[i]
        return result

    def _whole(self, raw):
        if raw.bit_count() * 2 > self.full.bit_count():
            return self.all ^ self.touched(self.full ^ raw)
        result = 0
        for k in indices(self.touched(raw)):
            if not (self.parts[k] & ~raw):
                result |= 1 << k
        return result

    def _unpack(self, mask):
        return sum(self.parts[k] for k in indices(mask))


@dataclass(frozen=True, slots=True)
class Answer:
    # masks are in the block coordinates of the specified scope
    bands: tuple
    ways: int
    shown: tuple
    failed: tuple

    @property
    def status(self):
        return "none" if not self.ways else "one" if self.ways == 1 else "many"

    def ends(self):
        ensure(self.ways, "no common expression")
        return self.bands[0][0], self.bands[-1][1]

    def accepts(self, mask):
        return any(not (lo & ~mask or mask & ~hi) for lo, hi in self.bands)


def solve(partition, low, high, equal):
    """All exact solutions, as a chain of Boolean intervals on complete blocks.

    E in equal all have the same anchor projection. If |E| <= |S| then E
    must be a subset of S. If |E| >= |S| then it must contain S. Enumerate
    cut points, allowing ties in both adjacent intervals. A meeting point is
    counted only once. The E need not be compatible with one another.
    """
    order = sorted(equal, key=lambda k: (equal[k].bit_count(), k))
    suffix = [high]
    for k in reversed(order):
        suffix.append(suffix[-1] & equal[k])
    before = low
    bands = []
    bad = []
    ways = 0
    for j in range(len(order) + 1):
        a = partition.touched(before)
        z = partition.whole(suffix.pop())
        conflict = a & ~z
        if conflict:
            bad.append((j, (conflict & -conflict).bit_length() - 1))
        else:
            w = 1 << (a ^ z).bit_count()
            if bands:
                prev = bands[-1][1]
                ensure(not prev & ~a, "overlapping size intervals")
                w -= int(prev == a)
            if w:
                bands.append((a, z))
            ways += w
        if j < len(order):
            before |= equal[order[j]]
    actual = []
    for name, value in equal.items():
        mask = partition.touched(value)
        if mask == partition.whole(value) and any(not (a & ~mask or mask & ~z) for a, z in bands):
            actual.append(name)
    ensure(len(actual) <= ways, "unexpected old display")
    return Answer(tuple(bands), ways, tuple(sorted(actual)), tuple(bad) if not ways else ())


class Universe:
    def __init__(self, db):
        self.db = db
        # Variable records include *every* record without a Kew anchor in
        # either registration. All others have one fixed owner in both.
        self.variable = frozenset().union(*(r.expand(r.extra) for r in db.registrations.values()))
        self.labels = tuple(sorted(self.variable))
        self.index = {k: 1 << i for i, k in enumerate(self.labels)}
        self.all = (1 << len(self.labels)) - 1
        self.links = {}
        self.attached = {}
        self.bases = {}
        for name, r in db.registrations.items():
            self.links[name] = frozenset(self.mask(r.units[u]) for u in r.extra if len(r.units[u]) > 1)
            added = self.attached[name] = {}
            for u, k in r.anchor.items():
                base = r.units[u] - self.variable
                ensure(self.bases.setdefault(k, base) == base, "different invariant anchor")
                if variants := r.units[u] & self.variable:
                    added[k] = self.mask(variants)
        ensure(
            len(self.variable) == 2457
            and frozenset().union(*self.bases.values(), self.variable) == db.records.keys(),
            "G28 coverage",
        )
        self.branch = {k: self.mask(raw) for k, raw in db.groups.items()}
        self.pure = {
            v: frozenset(self.branch[k] for k in db.views[v] if not db.groups[k] & db.anchors)
            for v in VIEWS
        }
        self.single = {}
        for k, raw in db.groups.items():
            focal = raw & db.anchors
            if len(focal) == 1 and self.branch[k]:
                self.single[k] = (next(iter(focal)), self.branch[k])
        self.partitions = {}
        self.check_registration()

    def mask(self, keys):
        return sum(self.index[x] for x in keys if x in self.variable)

    def raw(self, mask):
        return frozenset(self.labels[i] for i in indices(mask))

    def registration(self, group, both):
        return REGISTRATIONS if both else (group[0].split("_")[0],)

    def blocked(self, group, both):
        regs = self.registration(group, both)
        links = frozenset().union(*(self.pure[k] for k in group), *(self.links[n] for n in regs))
        if links not in self.partitions:
            self.partitions[links] = Blocks(len(self.labels), links)
        return self.partitions[links]

    def check_registration(self):
        from .registry import Registration

        # Recover the same complete scoped partition in two ways.
        raw = self.db.records
        a, b = "tbm019281", "tbm009489"
        key = "tbu" + signature([a, b])
        changed = {i: key if i in (a, b) else row["expanded"] for i, row in raw.items()}
        self.current = Registration("scoped", [dict(row, scoped=changed[i]) for i, row in raw.items()])
        old = self.db.registrations["previous"]
        expanded = self.db.registrations["expanded"]
        expected = sha256("\0".join(sorted(self.current.units)).encode("ascii")).hexdigest()
        ensure(
            len(self.current.units) == 22005
            and expected == "9a5d99d90d9d5d015ceff1eeae4acd49528c6e2b6c59ac6c2b575c1081c6d7aa",
            "incorrect revised partition",
        )
        for unit, records in self.current.units.items():
            # Every old unit is contained whole. Connectivity by old unit
            # membership proves minimality of this common coarsening.
            start = next(iter(records))
            got = {start}
            queue = [start]
            while queue:
                r = queue.pop()
                for registry in (old, expanded):
                    for k in registry.units[registry.unit[r]]:
                        ensure(changed[k] == unit, "historical unit split")
                        if k not in got:
                            got.add(k)
                            queue.append(k)
            ensure(got == records, "extra merger")


def collapse_masks(units, mapping):
    """Compose unit masks without enumerating whole clades in every scenario."""
    table = [mapping[u] for u in units]

    @lru_cache(maxsize=20000)
    def expand(value):
        return sum(table[i] for i in indices(value))

    return expand


class Analysis:
    """Keep condition-specific envelopes in the same raw coordinates throughout."""

    def __init__(self, universe, layer, scopes=(DEFAULT,), policies=POLICIES):
        self.u = universe
        self.layer = layer
        self.h = h = anchors(layer)
        self.names = tuple(sorted(h.groups))
        self.bundles = {
            k: frozenset().union(*(universe.bases[i] for i in sorted(h.groups[k]))) for k in h.groups
        }
        self.attached = {}
        self.required = {}
        for name, setup in universe.attached.items():
            self.attached[name] = sum(setup.values())
            self.required[name] = {
                k: sum(setup.get(r, 0) for r in tips) for k, tips in h.groups.items()
            }
        self.limits = {}
        self.display = defaultdict(dict)
        wanted = set().union(*(SCOPES[s][0] for s in scopes))
        self.kept = {}
        self.gaps = {}
        self.policy = tuple(policies)
        self.mapping = {}
        # View masks let the same retained historical set count only once.
        for j, view in enumerate(VIEWS):
            if view not in wanted:
                continue
            ctx = Context(self.u.db, view, h)
            for k, shown in ctx.display.items():
                for old in shown:
                    self.display[k][old] = self.display[k].get(old, 0) | (1 << j)
                    ensure(
                        (self.u.db.groups[old] - self.u.variable) == self.bundles[k],
                        "different invariant core",
                    )
            reg = ctx.reg
            mapping = {u: self.u.mask(reg.units[u]) for u in reg.extra}
            encode = collapse_masks(ctx.leaves, mapping)
            for policy in self.policy:
                condition = ctx.condition(policy)
                self.kept[policy, view] = frozenset(ctx.kept(policy))
                self.gaps[policy, view] = len(ctx.block)
                required = self.required[reg.name]
                value = self.limits[policy, view] = {}
                for k, bound in condition.bounds.items():
                    base = required[k]
                    value[k] = base | encode(bound.low), base | encode(bound.high)
                    if bound.ways == 1:
                        lo, hi = value[k]
                        ensure(lo == hi, "unique expression has different endpoints")
                del condition
            encode.cache_clear()
        self._identity = lru_cache(maxsize=90000)(self._name)

    def _name(self, k, raw):
        records = self.bundles[k] | self.u.raw(raw)
        code = "tbg" + signature(records)
        if code in self.u.db.groups:
            ensure(self.u.db.groups[code] == records, "historical collision")
        ensure(self.mapping.setdefault(code, (k, raw)) == (k, raw), "common expression ID collision")
        return code

    def scenario(self, scope="all18", policy="projected"):
        return Scenario(self, scope, policy)


class Scenario:
    def __init__(self, analysis, scope, policy):
        self.a, self.u, self.h = analysis, analysis.u, analysis.h
        self.name, self.policy = scope, policy
        self.views, self.both = SCOPES[scope]
        self.keep = [analysis.limits[policy, v] for v in self.views]
        self.view_bits = sum(1 << VIEWS.index(v) for v in self.views)
        self.regs = self.u.registration(self.views, self.both)
        self.p = self.u.blocked(self.views, self.both)
        self.attach = [(analysis.required[r], analysis.attached[r]) for r in self.regs]
        self.atoms = self.count_atoms()

    def count_atoms(self):
        # Every anchored factor is fixed. Two such factors belong to the
        # same component when one merged block links their records.
        reached = defaultdict(set)
        for r in self.regs:
            for k, mask in self.u.attached[r].items():
                reached[k].update(indices(self.p.touched(mask)))
        # For comparing block counts with the independent check, also count
        # the implicit equalities imposed by single-anchor retained clades.
        # In the actual solver these are already in the single-tree bounds.
        for name, (k, mask) in self.u.single.items():
            if any(name in self.a.kept[self.policy, v] for v in self.views):
                reached[k].update(indices(self.p.touched(mask)))
        size = len(self.p.parts) + len(self.u.db.anchors)
        master = list(range(len(self.p.parts)))

        def top(k):
            while master[k] != k:
                k = master[k]
            return k

        for choices in reached.values():
            it = iter(choices)
            a = top(next(it))
            size -= 1
            for i in it:
                b = top(i)
                if a != b:
                    master[b] = a
                    size -= 1
        return size

    def limits(self, k):
        low = 0
        high = self.u.all
        for lo, active in self.attach:
            low |= lo[k]
            high &= ~(active ^ lo[k])
        for table in self.keep:
            lo, hi = table[k]
            low |= lo
            high &= hi
        equal = {
            t: self.u.branch[t]
            for t, mask in self.a.display.get(k, {}).items()
            if mask & self.view_bits
        }
        return low, high, equal

    def classify(self, k):
        return solve(self.p, *self.limits(k))

    def ends(self, answer):
        lo, hi = answer.ends()
        return self.p.unpack(lo), self.p.unpack(hi)

    def identity(self, k, mask):
        return self.a._identity(k, self.p.unpack(mask))

    def canonical(self, k, answer):
        a, b = (self.identity(k, v) for v in answer.ends()) if answer.ways else ("", "")
        return {
            "target": k,
            "node": self.h.source[k],
            "status": answer.status,
            "ways": decimal(answer.ways),
            "low": a,
            "high": b,
            "shown": len(answer.shown),
        }
