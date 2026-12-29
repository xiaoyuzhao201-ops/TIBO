"""Reconstruct exact marginal membership for all G44 repairs of one layer."""

from collections import Counter, defaultdict
from dataclasses import dataclass
from hashlib import sha256

from study.g40.constraints.history import check
from study.g40.constraints.solver import Outcome
from study.g41.constraints.audit import FOCUS

from .conflict_choices import MAXIMAL, MAXIMUM, Partition, Plans, add, histogram, names


def marker(frame, result, k, b):
    return "I" if b in result.lower[k] else "O" if b not in result.upper[k] else "?"


def first(mask):
    check(mask > 0, "no witness in empty family")
    return (mask & -mask).bit_length() - 1


def signature(rows):
    h = sha256()
    for r in rows:
        h.update(("\t".join(map(str, r)) + "\n").encode("ascii"))
    return h.hexdigest()


def metrics(frame, result):
    unique = sum(result.lower[k] == result.upper[k] for k in frame.order)
    added = unique - sum(t.ways == 1 for t in frame.targets.values())
    inside = sum(len(result.lower[k]) - len(t.low) for k, t in frame.targets.items())
    outside = sum(len(t.high) - len(result.upper[k]) for k, t in frame.targets.items())
    unresolved = sum(len(result.upper[k]) - len(result.lower[k]) for k in frame.order)
    check(
        inside + outside + unresolved == sum(map(len, frame.choices.values())),
        "incomplete variable counts",
    )
    return unique, added, inside, outside, unresolved


class Case:
    def __init__(self, whole, panel, layer, scope, demands):
        self.whole = whole
        self.frame = frame = whole.frame
        self.tag = panel, layer, scope
        full = frame.solve(demands)
        self.pairs = full.conflicts
        self.partition = graph = Partition(full.active, self.pairs)
        self.base = frame.solve(graph.fixed)
        check(not self.base.conflicts, "deferred conflict")
        self.baseline = metrics(frame, self.base)
        self.focus = set()
        for k in frame.order:
            if k == FOCUS or frame.parent[k] in self.focus:
                self.focus.add(k)
        self.delta = {}
        self.causes = defaultdict(list)
        self.changed = defaultdict(set)
        self.variables = tuple(frame.variables())
        self.groups = tuple(sorted(frame.targets))
        for j, part in enumerate(graph.parts):
            for selected in part.choices:
                trial = frame.solve(graph.fixed | selected)
                check(not trial.conflicts, "component choice infeasible")
                delta = {}
                for k in frame.order:
                    lower, upper = trial.lower[k], trial.upper[k]
                    check(
                        self.base.lower[k] <= lower <= upper <= self.base.upper[k],
                        "component relaxed deferred solution",
                    )
                    for b in (lower - self.base.lower[k]) | (
                        self.base.upper[k] - upper
                    ):
                        value = marker(frame, trial, k, b)
                        check(value != "?", "spurious delta")
                        delta[k, b] = value
                        self.causes[k, b].append((j, selected, value))
                        self.changed[k].add(b)
                self.delta[j, selected] = delta
        # A residual free literal is a globally exact certificate: augmenting
        # the original layer by that literal cannot conflict with a combination
        # if it conflicts with none of the single-component choices.
        self.free = {}
        for k in frame.order:
            stable = (
                self.base.upper[k] - self.base.lower[k] - self.changed.get(k, set())
            )
            if stable:
                self.free[k] = min(stable)
        self.unaffected = {
            k for k in frame.order if self.base.lower[k] == self.base.upper[k]
        }
        self.locked = frozenset(k for k, t in frame.targets.items() if t.ways == 1)
        check(self.locked <= self.unaffected, "lost G37 group")

    def realize(self, plans, index, resolve=False):
        """Union of forced truths and union of forbidden truths; never choose peers independently."""
        lower = self.base.lower.copy()
        upper = self.base.upper.copy()
        chosen = plans.chosen(index)
        for i, selected in enumerate(chosen):
            for (k, b), value in self.delta[i, selected].items():
                if value == "I":
                    lower[k] = lower[k] | {b}
                else:
                    upper[k] = upper[k] - {b}
        self.frame.verify_bounds(lower, upper)
        active = plans.kept(index)
        for k, b, a in active:
            check(
                (b in lower[k]) if a == "in" else (b not in upper[k]),
                "unmet retained requirement",
            )
        for x in self.partition.demands - active:
            check(self.partition.neighbors[x] & active, "compatible request dropped")
        if resolve:
            direct = self.frame.solve(active)
            check(
                not direct.conflicts
                and direct.lower == lower
                and direct.upper == upper,
                "whole solver mismatch",
            )
        return Outcome(active, {}, lower, upper)

    def variables_sha(self, result):
        return signature(
            (k, b, int(b in result.upper[k]), int(b not in result.lower[k]))
            for k, b in self.variables
        )

    def groups_sha(self, result):
        return signature(
            (
                k,
                self.whole.members(k, result.lower[k])[0],
                self.whole.members(k, result.upper[k])[0],
            )
            for k in self.groups
        )

    def exchange(self, plans, index, resolve=False):
        panel, layer, _scope = self.tag
        result = self.realize(plans, index, resolve=resolve)
        dropped = names(self.partition.demands - result.active)
        numbers = metrics(self.frame, result)
        return (
            panel,
            layer,
            dropped,
            int(len(result.active) == plans.high),
            len(result.active),
            *numbers,
            self.variables_sha(result),
            self.groups_sha(result),
        )

    def masks(self, plans, k, b):
        """Bit masks of plans forcing membership and forcing exclusion."""
        check((k, b) in self.causes, "unchanged variable")
        inside = outside = 0
        for j, selected, value in self.causes[k, b]:
            mask = plans.masks[j].get(selected, 0)
            if value == "I":
                inside |= mask
            else:
                outside |= mask
        check(not inside & outside, ("unrecorded simultaneous conflict", k, b))
        return inside, outside


def classify(n, unique, common):
    if unique == n:
        return "fixed_same" if common else "fixed_changed"
    return "some" if unique else "never"


@dataclass(frozen=True)
class Group:
    node: str
    count: int
    category: str
    intersection: frozenset
    union: frozenset
    witness: int | str
    counterexample: int | str


class Results:
    """Exact plan totals and marginal counts. No multiplication across targets."""

    def __init__(self, case, family):
        self.case = case
        self.plans = plans = Plans(case.partition, family)
        self.counts = {}
        self.groups = {}
        self.family = family
        self.tag = (*case.tag, family)
        # Only changed variables need masks. Untouched choices inherit their
        # deferred state. Their count may itself certify non-uniqueness.
        unique_bits = []
        for k in case.groups:
            forced = case.base.lower[k]
            possible = case.base.upper[k]
            unique = 0 if k in case.free else plans.all
            for b in sorted(case.changed.get(k, ())):
                inside, outside = case.masks(plans, k, b)
                free = plans.all ^ (inside | outside)
                self.counts[k, b] = (
                    inside.bit_count(),
                    outside.bit_count(),
                    free.bit_count(),
                )
                if inside == plans.all:
                    forced = forced | {b}
                if outside == plans.all:
                    possible = possible - {b}
                if unique:
                    unique &= inside | outside
            if k in case.unaffected:
                check(
                    unique == plans.all and forced == possible,
                    "lost deferred member set",
                )
            elif unique:
                add(unique_bits, unique)
            if unique == plans.all:
                size = plans.n
            elif unique:
                size = unique.bit_count()
            else:
                size = 0
            category = classify(plans.n, size, forced == possible)
            witness = 0 if unique == plans.all else first(unique) if unique else ""
            counter = (
                0
                if not unique
                else ""
                if unique == plans.all
                else first(plans.all ^ unique)
            )
            self.groups[k] = Group(
                k, size, category, forced, possible, witness, counter
            )
        self.stats = Counter(x.category for x in self.groups.values())
        self.gains = {
            case.baseline[1] + v: mask
            for v, mask in histogram(unique_bits, plans.all).items()
        }

    def summary(self):
        p = self.plans
        return (
            *self.tag,
            p.n,
            p.low,
            p.high,
            min(self.gains),
            max(self.gains),
            *(self.stats[k] for k in ("fixed_same", "fixed_changed", "some", "never")),
        )


def analyze(case):
    """Keep families separate when a maximum-cardinality set is not unique."""
    for family in (MAXIMAL, MAXIMUM):
        yield Results(case, family)
