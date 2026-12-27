"""G26. Exact expression of partial clades under conditional full-sample hierarchies.

All queries and comparisons are in sets of original record IDs or complete
registration units. Proofs and the two retention policies are in study/g26.
"""

import itertools
from collections import defaultdict
from dataclasses import dataclass
from math import prod

from . import ROOT
from .registry import hierarchy
from .systematics import ensure, rows
from .systematics.compare import signature
from .systematics.tree import Index

ARCHIVE = ROOT / "study/g26"
LAYERS = ("working", "strict")
POLICIES = ("compatible", "projected")
TRIVIAL = ("empty", "single", "full")
VERSION = "g20261227.26"


def decimal(n):
    """An exact unsigned count as text, including counts longer than 4300 digits."""
    ensure(isinstance(n, int) and n >= 0, "expected a non-negative count")
    chunks = []
    while n >= 10**400:
        n, r = divmod(n, 10**400)
        chunks.append(f"{r:0400d}")
    return str(n) + "".join(reversed(chunks))


class Target:
    def __init__(self, tree):
        self.tree = tree
        self.groups = {u: frozenset(tree.descendants(u)) for u in tree.pre[1:] if tree.children[u]}
        self.by_tips = {v: k for k, v in self.groups.items()}
        ensure(len(self.groups) == len(self.by_tips), "non-unique target")
        self.source = {u: tree.records[u].get("source", u) for u in self.groups}
        self.parents = {}
        for u in tree.pre[1:]:
            if tree.children[u]:
                self.parents[u] = tree.parent[u] if tree.parent[u] != tree.root else ""

    @classmethod
    def load(cls, layer):
        ensure(layer in LAYERS, "unknown target layer")
        obj = cls(Index(rows(ROOT / "study/g25/results" / (layer + ".tsv.gz"))))
        ensure(all(k == "tbc" + signature(v) for k, v in obj.groups.items()), "G25 target ID differs")
        return obj

    def classify(self, tips):
        """All proper subclades of the LCA touched on only part of their leaves cross."""
        n = len(tips)
        if n < 2 or n == len(self.tree.leaf):
            return ("empty" if not n else "single" if n == 1 else "full"), "", ()
        if tips in self.by_tips:
            return "exact", self.by_tips[tips], ()
        root = self.tree.mrca(tips)
        touched = set()
        for leaf in tips:
            u = self.tree.parent[self.tree.leaf[leaf]]
            while u != root and u not in touched:
                touched.add(u)
                u = self.tree.parent[u]
        crossing = tuple(sorted(k for k in touched if not self.groups[k] <= tips))
        return ("crossing" if crossing else "compatible"), "", crossing


def choose_blocks(free, blocks, dependent):
    """Pure subtrees are distinct and indivisible. Count the gated colours used.

    Hitting a target at the entrance to a child requires that child's chosen
    expression to cover it. The coefficient for a subset weighs every child by
    its covering count when hit and its unrestricted count otherwise. Forward
    differences count assignments onto precisely those required colours.
    """
    ensure(free >= 0 and blocks >= 0, "invalid number of available choices")
    if not dependent or not blocks:
        return free**blocks * prod(t for t, _ in dependent)
    terms = [1]
    for total, cover in dependent:
        ensure(0 < cover <= total, "impossible child condition")
        if len(terms) <= blocks:
            terms.append(0)
        for j in range(len(terms) - 1, 0, -1):
            terms[j] = terms[j] * total + terms[j - 1] * cover
        terms[0] *= total
    counts = [(free + j) ** blocks for j in range(len(terms))]
    result = 0
    for weight in terms:
        result += weight * counts[0]
        counts = [b - a for a, b in itertools.pairwise(counts)]
    return result


@dataclass(frozen=True, slots=True)
class Bound:
    first: str
    last: str
    low: int
    high: int
    ways: int
    sizes: int

    def __post_init__(self):
        ensure(self.low & ~self.high == 0 and self.high >= 0, "invalid interval")
        ensure(
            0 < self.sizes <= self.ways and self.sizes <= (self.high ^ self.low).bit_count() + 1,
            "invalid count",
        )
        ensure(
            (self.sizes == 1) == (self.low == self.high) == (self.ways == 1),
            "ambiguity without a choice",
        )

    def within(self, other):
        return (
            not (other.low & ~self.low)
            and not (self.high & ~other.high)
            and self.ways <= other.ways
            and self.sizes <= other.sizes
        )


class TreeCondition:
    """Evaluate all target projections on one compatible, possibly multifurcating tree."""

    def __init__(self, tree, registration, h, extra_index):
        self.tree, self.reg, self.h = tree, registration, h
        self.side, self.subsets, self.n, self.extra, self.hit = {}, {}, {}, {}, {}
        self.pure_children = {}
        self.endings = defaultdict(list)
        self.bounds = {}
        # n is the number of Kew anchors, extra encodes supplemental units only.
        for v in reversed(tree.pre):
            children = tree.children[v]
            if not children:
                unit = tree.records[v]["sample"]
                anchored = unit in registration.anchor
                self.n[v] = int(anchored)
                self.extra[v] = 0 if anchored else 1 << extra_index[unit]
                continue
            anchored = [u for u in children if self.n[u]]
            self.n[v] = sum(self.n[u] for u in anchored)
            self.extra[v] = sum(self.extra[u] for u in children)
            pure = [u for u in children if not self.n[u]]
            self.pure_children[v] = pure
            self.side[v] = sum(self.extra[u] for u in pure)
            # Bit s marks that some subset has s leaves. Equal sizes are not equal sets.
            bits = 1
            for u in pure:
                bits |= bits << tree.n(u)
            self.subsets[v] = bits
            if self.n[v] >= 2:
                tips = frozenset(
                    registration.anchor[x] for x in tree.descendants(v) if x in registration.anchor
                )
                self.hit[v] = h.by_tips.get(tips)
        ensure(
            self.n[tree.root] == len(h.tree.leaf)
            and self.extra[tree.root].bit_count() == len(registration.extra),
            "registration bounds",
        )
        for k, tips in h.groups.items():
            bound = self.single(tips)
            self.bounds[k] = bound
            self.endings[bound.last].append(k)

    def single(self, tips):
        tree = self.tree
        units = [self.reg.unit[r] for r in tips]
        v = tree.mrca(units)
        # At the LCA the selected anchored children must be taken whole.
        if self.n[v] == len(tips):
            lo = self.extra[v] ^ self.side[v]
        else:
            selected = set()
            for u in units:
                k = tree.leaf[u]
                while tree.parent[k] != v:
                    k = tree.parent[k]
                selected.add(k)
            ensure(sum(self.n[k] for k in selected) == len(tips), "partially intersected old child")
            lo = sum(self.extra[k] for k in selected)
        hi = lo
        ways = 1
        sizes = 1
        w = v
        while True:
            hi |= self.side[w]
            ways += (1 << len(self.pure_children[w])) - 1
            sizes += self.subsets[w].bit_count() - 1
            if self.n[w] > len(tips):
                break
            ensure(self.n[w] == len(tips) and tree.parent[w], "missing external anchor at root")
            w = tree.parent[w]
        return Bound(v, w, lo, hi, ways, sizes)

    def path(self, bound):
        v = bound.first
        while True:
            yield v
            if v == bound.last:
                break
            v = self.tree.parent[v]

    def details(self, key):
        b = self.bounds[key]
        bits = 1
        offset = 0
        steps = []
        for v in self.path(b):
            bits |= self.subsets[v] << offset
            offset += self.side[v].bit_count()
            steps.append(
                {
                    "node": v,
                    "blocks": [{"root": u, "units": self.tree.n(u)} for u in self.pure_children[v]],
                }
            )
        ensure(bits.bit_count() == b.sizes, "reachable sizes")
        sizes = [n + b.low.bit_count() for n in range(bits.bit_length()) if bits >> n & 1]
        return steps, sizes

    def count(self):
        values = {}
        for u in reversed(self.tree.pre):
            children = [c for c in self.tree.children[u] if self.n[c]]
            if not children:
                values[u] = (1, 1)
                continue
            e = len(self.pure_children[u])
            exact = bool(self.hit.get(u))
            if len(children) == 1:
                total, all_in = values[children[0]]
                if exact:
                    values[u] = (total + ((1 << e) - 1) * all_in, all_in)
                else:
                    values[u] = (total, total)
                continue
            independent, dependent = 1, []
            for child in children:
                total, cover = values[child]
                if total == cover:
                    independent *= total
                else:
                    ensure(self.hit.get(child) in self.endings[u], "conditional child has no target")
                    dependent.append((total, cover))
            # One extra choice leaves a block outside all targets ending here.
            free = len(self.endings[u]) + 1 - len(dependent)
            covering = independent * choose_blocks(free, e, dependent)
            total = independent * choose_blocks(free + 1, e, dependent) if exact else covering
            values[u] = (total, covering)
        return values[self.tree.root][0]

    def colliding_maxima(self):
        """Count incomparable targets competing for one or more of the same blocks."""
        number = 0
        first = None
        for v, targets in self.endings.items():
            if not self.side[v] or len(targets) < 2:
                continue
            seen = set(targets)
            pairs = len(seen) * (len(seen) - 1) // 2
            for k in targets:
                u = self.h.parents[k]
                while u and u in seen:
                    pairs -= 1
                    u = self.h.parents[u]
            ensure(pairs >= 0, "inconsistent target chains")
            number += pairs
            if pairs and not first:
                a = min(targets, key=lambda k: (len(self.h.groups[k]), k))
                b = min(k for k in targets if not self.h.groups[k] & self.h.groups[a])
                first = (v, a, b, self.pure_children[v][0])
        return number, first


class Context:
    def __init__(self, db, view, h):
        self.db, self.view, self.h = db, view, h
        reg = self.reg = db.registration(view)
        self.leaves = tuple(sorted(reg.extra))
        self.ordinals = {v: i for i, v in enumerate(self.leaves)}
        self.existing = {}
        self.assess = {}
        self.display = defaultdict(list)
        self.block = defaultdict(list)
        self.cross = []
        ensure(reg.base == h.tree.leaf.keys(), "different anchor universe")
        for key in db.views[view]:
            records = db.groups[key]
            focal = records & reg.base
            units = reg.exact(records)
            self.existing[key] = units
            state, match, blocked = h.classify(focal)
            self.assess[key] = (state, match, len(focal))
            if match:
                self.display[match].append(key)
            for code in blocked:
                self.block[code].append(key)
                other = h.groups[code]
                self.cross.append(
                    (
                        key,
                        code,
                        len(focal & other),
                        len(focal - other),
                        len(other - focal),
                        min(focal & other),
                        min(focal - other),
                        min(other - focal),
                    )
                )

    def kept(self, policy):
        ensure(policy in POLICIES, "unknown condition")
        accepted = (*TRIVIAL, "exact", *(("compatible",) if policy == "compatible" else ()))
        return {k: v for k, v in self.existing.items() if self.assess[k][0] in accepted}

    def condition(self, policy):
        groups = self.kept(policy)
        tree = Index(hierarchy(self.reg.root, self.reg.units, groups))
        return TreeCondition(tree, self.reg, self.h, self.ordinals)

    def extra_units(self, bits):
        while bits:
            v = bits & -bits
            yield self.leaves[v.bit_length() - 1]
            bits -= v

    def units(self, k, mask):
        return self.reg.touched(self.h.groups[k]).union(self.extra_units(mask))

    def consensus(self, condition):
        """Full-record groups mandatory in every simultaneous implementation of condition 2."""
        groups = self.kept("projected")
        added = {}
        for k, q in condition.bounds.items():
            if q.ways == 1 and k not in self.display:
                members = self.units(k, q.low)
                code = "tbg" + signature(self.reg.expand(members))
                ensure(code not in groups, "repeated forced group")
                groups[code] = members
                added[code] = k
        tree = Index(hierarchy(self.reg.root, self.reg.units, groups))
        visible = set()
        for k, units in groups.items():
            ensure(units == frozenset(tree.descendants(k)), "invalid full-sample tree")
            focal = frozenset(self.reg.anchor[u] for u in units if u in self.reg.anchor)
            if 1 < len(focal) < len(self.reg.base):
                code = self.h.by_tips[focal]
                ensure(
                    code == added.get(k) or k in self.display.get(code, ()), "additional anchor claim"
                )
                visible.add(code)
        ensure(len(visible) == len(self.display) + len(added), "incomplete mandatory projection")
        return tree, added

    def lookup(self, k, policy, members=False):
        result = self.condition(policy)
        b = result.bounds[k]
        lo = self.units(k, b.low)
        hi = self.units(k, b.high)
        steps, sizes = result.details(k)

        def identify(u):
            records = self.reg.expand(u)
            ans = {"id": "tbg" + signature(records), "units": len(u), "records": len(records)}
            if members:
                ans.update(unit_ids=sorted(u), record_ids=sorted(records))
            return ans

        actual = self.display.get(k, [])
        answer = {
            "version": VERSION,
            "historical_view": self.view,
            "condition": policy,
            "node": self.h.source[k],
            "id": k,
            "anchors": len(self.h.groups[k]),
            "old_displays": sorted(actual),
            "old_crossings": sorted(self.block.get(k, [])),
            "unique": b.ways == 1,
            "ways": decimal(b.ways),
            "minimum": identify(lo),
            "maximum": identify(hi),
            "extra_count_min": b.low.bit_count(),
            "extra_count_max": b.high.bit_count(),
            "possible_extra_counts": sizes if members or len(sizes) <= 20 else None,
            "extra_count_options": len(sizes),
            "first": b.first,
            "last": b.last,
        }
        if members:
            for step in steps:
                for group in step["blocks"]:
                    group["unit_ids"] = sorted(result.tree.descendants(group["root"]))
            answer.update(
                choice_levels=steps,
                optional_units=sorted(hi - lo),
                forced_extras=sorted(lo & self.reg.extra),
                anchor_records=sorted(self.h.groups[k]),
            )
        elif len(sizes) > 20:
            answer["truncated"] = "Use --members for the reachable counts and exact choices."
        if policy == "projected":
            answer["full_tree"] = (
                "historical" if actual else "forced" if b.ways == 1 else "partial_only"
            )
        return answer

    def summary(self, policy, result, consensus=None):
        from hashlib import sha256

        bounds = result.bounds
        forced = {k for k, b in bounds.items() if b.ways == 1}
        available = set(self.display)
        unsupported = set(bounds) - available
        conflicts, example = result.colliding_maxima()
        counts = {
            "kept": len(self.kept(policy)),
            "displayed": len(available),
            "multiple_old": sum(len(v) > 1 for v in self.display.values()),
            "forced": len(forced),
            "underdetermined": len(bounds) - len(forced),
            "no_display_unique": len(unsupported & forced),
            "no_display_ambiguous": len(unsupported - forced),
            "nonempty_min": sum(b.low != 0 for b in bounds.values()),
            "nonempty_max": sum(b.high != 0 for b in bounds.values()),
            "max_single": decimal(max(b.ways for b in bounds.values())),
            "max_optional": max((b.low ^ b.high).bit_count() for b in bounds.values()),
            "noncontiguous_possible_counts": sum(
                b.sizes != (b.low ^ b.high).bit_count() + 1 for b in bounds.values()
            ),
            "joint": decimal(result.count()),
            "all_max_possible": not conflicts,
            "conflicting_max_pairs": conflicts,
            "example": example,
            "same_raw_as_anchor": sum(
                any(self.db.groups[u] == self.h.groups[k] for u in keys)
                for k, keys in self.display.items()
            ),
            "same_unit_set_as_anchor": sum(
                any(len(self.existing[u]) == len(self.h.groups[k]) for u in keys)
                for k, keys in self.display.items()
            ),
        }
        if consensus:
            tree, added = consensus
            groups = sorted(k for k in tree.pre[1:] if tree.children[k])
            ensure(len(added) == counts["no_display_unique"], "mandatory membership difference")
            counts.update(
                full_branches=len(groups),
                projected_groups=len(self.display) + len(added),
                joint_hash=sha256("\0".join(groups).encode()).hexdigest(),
                root_fan=len(tree.children[tree.root]),
                largest_fan=max(map(len, tree.children.values())),
            )
        return counts
