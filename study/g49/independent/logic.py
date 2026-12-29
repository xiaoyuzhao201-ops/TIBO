"""G49. Separate permanent and mutable requirements; overlay individual closures."""

from collections import defaultdict
from hashlib import sha256

from study.g40.constraints.history import check
from study.g40.constraints.solver import admissible
from study.g41.constraints.audit import FOCUS
from tibo.study_removal_witness import spread

ZERO = ("g40", -1, "")
YES, NO, OPEN = map(ord, "+-?")


def digest(identities):
    data = "".join(f"{node}\t{name}\n" for node, name in sorted(identities.items()))
    return sha256(data.encode("ascii")).hexdigest()


def requests(bits):
    return frozenset(
        (*pair, action)
        for pair, value in bits.items()
        for i, action in ((1, "in"), (2, "out"))
        if value & i
    )


class Family:
    def __init__(self, whole, original, edits):
        self.whole = whole
        self.frame = f = whole.frame
        self.variables = tuple(f.variables())
        self.rank = {key: i for i, key in enumerate(self.variables)}
        check(original.keys() == self.rank.keys(), "missing variable")
        self.by_node = defaultdict(list)
        for i, (k, b) in enumerate(self.variables):
            self.by_node[k].append((i, b))
        # G47 used the original G10 traversal and band order. The G49 table
        # uses sorted (node,block), with this permutation for the older check.
        self.order = [
            self.rank[k, b]
            for k in f.order
            for _, band in f.targets[k].bands
            for b in sorted(band)
        ]
        check(
            sorted(self.order) == list(range(len(original))), "G47 variable permutation"
        )
        self.raw = requests(original)
        changing = set().union(*(set(v) for v in edits.values()))
        self.possible = self.raw | changing
        self.edges = f.solve(self.possible).conflicts
        self.fixed = self.raw - changing - set().union(*self.edges)
        self.live = self.raw - self.fixed
        base = f.solve(self.fixed)
        check(not base.conflicts, "unconditional core conflict")
        self.core = self.vector(base)
        self.consequence = {}
        for term in sorted(self.possible - self.fixed):
            additions = [set(), set()]
            for k, b, action in spread(f, [term]):
                i = self.rank[k, b]
                if self.core[i] == OPEN:
                    additions[int(action == "out")].add(i)
                else:
                    check(
                        self.core[i] == (YES if action == "in" else NO),
                        "clash with fixed core",
                    )
            check(additions[0].isdisjoint(additions[1]), "unary conflict")
            self.consequence[term] = tuple(map(frozenset, additions))
        # The union graph can contain edges that are never simultaneously
        # active. Filter both endpoints for the current intervention.
        self.fixed_unique = {
            k: id_ for k in self.by_node if (id_ := self.group(k, self.core))
        }
        self.memo = {}

    def vector(self, solution):
        return bytearray(
            YES
            if b in solution.lower[k]
            else NO
            if b not in solution.upper[k]
            else OPEN
            for k, b in self.variables
        )

    def group(self, k, raw):
        indices = self.by_node[k]
        if any(raw[i] == OPEN for i, b in indices):
            return ""
        selected = self.frame.targets[k].low.union(
            b for i, b in indices if raw[i] == YES
        )
        check(
            admissible(self.frame.targets[k], selected),
            ("band under fully decided target", k),
        )
        return self.whole.members(k, selected)[0]

    def active(self, flips):
        selected = self.live ^ flips
        check(selected <= self.consequence.keys(), "unregistered change")
        conflicts = {
            edge for edge in self.edges if edge[0] in selected and edge[1] in selected
        }
        suspended = set().union(*conflicts)
        return selected - suspended, conflicts, suspended

    def solve(self, flips):
        useful, conflicts, blocked = self.active(flips)
        components = [self.consequence[x] for x in useful]
        include = set().union(*(x[0] for x in components))
        exclude = set().union(*(x[1] for x in components))
        check(include.isdisjoint(exclude), "contradiction after deferral")
        raw = self.core.copy()
        for i in include:
            raw[i] = YES
        for i in exclude:
            raw[i] = NO
        unchanged = self.fixed_unique
        newly = unchanged.copy()
        for k in {self.variables[i][0] for i in include | exclude}:
            id_ = self.group(k, raw)
            if id_:
                newly[k] = id_
        summary = (
            len(self.fixed) + len(useful) + len(blocked),
            len(conflicts),
            len(blocked),
            raw.count(YES),
            raw.count(NO),
            raw.count(OPEN),
            len(newly),
            sha256(raw).hexdigest(),
            digest(newly),
        )
        return summary, raw, newly

    def explicit(self, flips, raw, new):
        """Re-solve the original layer, ignoring the permanent/mutable split."""
        selected = self.raw ^ flips
        hard = self.frame.solve(selected)
        retained, edges, blocked = self.active(flips)
        check(
            hard.conflicts.keys() == edges
            and selected - blocked == self.fixed | retained,
            "mutual incompatibility",
        )
        result = self.frame.solve(selected - blocked)
        check(
            not result.conflicts and self.vector(result) == raw, "fresh layer mismatch"
        )
        complete = {
            k: self.whole.members(k, result.lower[k])[0]
            for k in self.by_node
            if result.lower[k] == result.upper[k]
        }
        check(complete == new, "identity replay")
        return result

    def report(self, edits, point, replay=False):
        changes = edits.get(point, ())
        flips = frozenset(changes)
        check(len(flips) == len(changes), "duplicate perturbation")
        if flips not in self.memo or replay:
            summary, raw, added = self.solve(flips)
            if replay:
                self.explicit(flips, raw, added)
            legacy = sha256(bytearray(raw[i] for i in self.order)).hexdigest()
            check(all(raw[i] != YES for i, b in self.by_node[FOCUS]), "original root")
            self.memo[flips] = summary, added, legacy
        return self.memo[flips]
