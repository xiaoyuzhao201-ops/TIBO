"""Update propagated signed support sets from the original no-removal solution."""

from collections import Counter
from hashlib import sha256

from study.g40.constraints.history import check
from study.g49.independent.logic import NO, OPEN, YES, Family, digest


class Series:
    def __init__(self, whole, before, edits, scope):
        masks = {v: (n if scope == "split" else n >> 2) for v, n in before.items()}
        f = self.family = Family(whole, masks, edits)
        self.variables = f.variables
        self.index = f.by_node
        self.retained, _, self.blocked = f.active(frozenset())
        self.counts = [Counter(), Counter()]
        for term in self.retained:
            for support, targets in zip(self.counts, f.consequence[term]):
                support.update(targets)
        self.zero, self.raw, self.added = f.solve(frozenset())
        check(
            self.counts[0].keys().isdisjoint(self.counts[1]),
            "unresolved reference conflict",
        )

    def derive(self, flips):
        f = self.family
        conflicts = {
            pair for pair in f.edges if all((v in f.raw) ^ (v in flips) for v in pair)
        }
        blocked = set().union(*conflicts)
        # R' xor R = (A' xor A) xor (B' xor B), for raw A and blocked B.
        changed = flips ^ self.blocked ^ blocked
        delta = [Counter(), Counter()]
        for term in changed:
            for evidence, targets in zip(delta, f.consequence[term]):
                if term in self.retained:
                    evidence.subtract(targets)
                else:
                    evidence.update(targets)
        raw = self.raw.copy()
        nodes = set()
        for i in delta[0].keys() | delta[1].keys():
            pos, neg = (self.counts[j][i] + delta[j][i] for j in (0, 1))
            check(pos >= 0 and neg >= 0 and not (pos and neg), "impossible support")
            raw[i] = YES if pos else NO if neg else OPEN
            if raw[i] != self.raw[i]:
                nodes.add(self.variables[i][0])
        unique = self.added.copy()
        for k in nodes:
            name = f.group(k, raw)
            if name:
                unique[k] = name
            else:
                unique.pop(k, None)
        row = (
            len(f.raw) + sum(-1 if v in f.raw else 1 for v in flips),
            len(conflicts),
            len(blocked),
            raw.count(YES),
            raw.count(NO),
            raw.count(OPEN),
            len(unique),
            sha256(raw).hexdigest(),
            digest(unique),
        )
        return row, raw, unique, conflicts
