"""G44. Exact positions under the fixed G29 root, grouped without scoring traits."""

from collections import defaultdict
from math import prod

from study.g40.constraints.history import check, read, sign
from study.g41.constraints.audit import FOCUS

from .conflict_choices import names
from .conflict_choices_layer import first


def paths(case):
    chain = {}
    for k in case.frame.order:
        if k in case.focus:
            p = case.frame.parent[k]
            chain[k] = frozenset({k}) if k == FOCUS else chain[p] | {k}
    return chain


def domains(case, rooted, chain):
    """Each residual variable lies in one band; each block selects one path."""
    frame = case.frame
    blocks = frame.targets[FOCUS].low
    check(
        not rooted.conflicts and rooted.lower[FOCUS] == rooted.upper[FOCUS] == blocks,
        "noncanonical root",
    )
    for k in chain:
        free = rooted.upper[k] - rooted.lower[k]
        check(
            rooted.upper[k] <= blocks
            and sum(not free.isdisjoint(band) for _, band in frame.targets[k].bands)
            <= 1,
            ("dependent focus blocks", k),
        )
    out = {}
    for b in sorted(blocks):
        mandatory = {k for k in chain if b in rooted.lower[k]}
        allowed = {k for k in chain if b in rooted.upper[k]}
        values = tuple(
            sorted(k for k, path in chain.items() if mandatory <= path <= allowed)
        )
        check(
            values
            and set.union(*(set(chain[x]) for x in values)) == allowed
            and set.intersection(*(set(chain[x]) for x in values)) == mandatory,
            "incomplete locations",
        )
        out[b] = values
    return out


class Focus:
    def __init__(self, case):
        self.case = case
        frame = case.frame
        root = frame.targets[FOCUS]
        self.off = frozenset((FOCUS, b, "out") for b in frame.choices[FOCUS])
        # If the fixed root adds no edge, every maximal choice remains feasible.
        all_fixed = frame.solve(case.partition.demands | self.off)
        check(all_fixed.conflicts == case.pairs, "extra incompatibility at fixed root")
        self.chain = paths(case)
        rooted = frame.solve(case.partition.fixed | self.off)
        self.initial = domains(case, rooted, self.chain)
        check(
            root.lo_id == "tbg9001cf3c9c7a34b7321b" and len(self.initial) == 48,
            "G29 scope",
        )
        panel, layer, scope = case.tag
        if scope == "split":
            archived = {
                r["block"]: tuple(sorted(r["locations"].split(",")))
                for r in read(
                    case.whole.u.study / "g42/independent/structure/blocks.tsv.gz"
                )
                if r["panel"] == panel and r["layer"] == layer
            }
            check(self.initial == archived, "G42 domain baseline")
        self.impacted = defaultdict(list)
        for k, b in sorted(case.causes):
            if k in case.focus:
                self.impacted[b].append(k)

    def classes(self, res):
        """Intersect demands with paths, retaining joint constraints across all blocks."""
        case = self.case
        plans = res.plans
        states = {(): plans.all}
        for b in sorted(self.initial):
            points = self.initial[b]
            variants = {(): plans.all}
            tests = [(k, *case.masks(plans, k, b)) for k in self.impacted.get(b, ())]
            for p in points:
                allowed = plans.all
                for k, yes, no in tests:
                    allowed &= ~(no if k in self.chain[p] else yes)
                if allowed == plans.all:
                    variants = {s + (p,): m for s, m in variants.items()}
                    continue
                altered = {}
                for s, m in variants.items():
                    if m & allowed:
                        altered[s + (p,)] = m & allowed
                    if m & ~allowed:
                        altered[s] = m & ~allowed
                variants = altered
            check(() not in variants, "block lost all positions")
            states = {
                (*seq, (b, points)): (m if v == plans.all else m & v)
                for seq, m in states.items()
                for points, v in variants.items()
                if v == plans.all or m & v
            }
        check(sum(states.values()) == plans.all, "joint positions missing")
        for state, mask in sorted(states.items()):
            plan = first(mask)
            explicit = case.frame.solve(plans.kept(plan) | self.off)
            located = dict(state)
            check(domains(case, explicit, self.chain) == located, "fixed-root witness")
            code = sign("f44-", [b + "=" + ",".join(v) for b, v in state])
            count = prod(map(len, located.values()))
            yield code, mask, plan, names(plans.dropped(plan)), count, located
