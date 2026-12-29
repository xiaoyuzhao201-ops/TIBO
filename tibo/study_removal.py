"""G46. Vary only the G40 block requests while retaining all upstream constraints."""

from collections import Counter, defaultdict
from dataclasses import dataclass
from functools import reduce
from operator import and_

from study.g40.constraints.history import check, read

from .conflict_choices_layer import metrics, signature
from .conflict_choices_results import tree_sha
from .study_removal_sources import WEIGHTS

POLICIES = ("split", "split_deferred", "split_frozen")
MASKS = range(8)


def describe(masks):
    return ",".join(map(str, sorted(masks)))


def types(masks):
    s = set(masks)
    check(s, "no realization")
    minimal = {x for x in s if not any(y != x and x & y == y for y in s)}
    necessary = reduce(and_, s)
    alone = s.intersection(WEIGHTS)
    return (
        describe(s),
        describe(minimal),
        necessary,
        describe(alone),
        int(set(WEIGHTS) <= s),
        int({3, 5, 6} <= s),
        int(s == {7}),
    )


def endpoints(pairs):
    return set().union(*pairs)


def settings(frame, selected, conflicts, full):
    """Freeze the *full* endpoint set before removing a study for the third policy."""
    missing = endpoints(conflicts)
    now = selected - missing
    frozen = selected - full
    check(frozen <= now, "new pair after taking a subset")
    return (selected, now, frozen)


@dataclass(slots=True)
class State:
    stats: tuple
    evidence: tuple
    flags: str
    newly: dict | None
    focus: tuple


class Series:
    def __init__(self, model, layer):
        self.whole = model
        self.layer = layer
        self.frame = model.frame
        self.variables = tuple(self.frame.variables())
        self.order = tuple(sorted(self.frame.targets))
        self.free = {k for k, t in self.frame.targets.items() if t.ways > 1}
        self.census = Counter()
        self.status = {}
        for r in read(model.u.study / "g28/results/claims.tsv.gz"):
            if r["layer"] != layer:
                continue
            k = r["node"]
            tag = "retained" if k in model.anchors else "contracted"
            self.census[tag, r["status"]] += 1
            self.status[k] = (
                r["target"],
                tag,
                r["status"],
                r["low"] if r["status"] == "one" else "",
            )
        check(
            self.census["retained", "one"] + self.census["retained", "many"]
            == len(self.order),
            "target count",
        )

    def summarize(self, result, control, panel, mask):
        n, m = len(result.active), len(result.conflicts)
        if m:
            return State(
                (n, m, 0, "", "", "", ""), (), "!" * len(self.variables), None, ()
            )
        whole = self.whole
        frame = self.frame
        unique, new, inside, outside, open_ = metrics(frame, result)
        # I/O/? is the compact state of each initial variable, in the same
        # order as the digest rows. A free variable is attainable both ways.
        flags = "".join(
            "I" if b in result.lower[k] else "O" if b not in result.upper[k] else "?"
            for k, b in self.variables
        )
        check(
            (flags.count("I"), flags.count("O"), flags.count("?"))
            == (inside, outside, open_),
            "variable totals",
        )
        var_hash = signature(
            (k, b, int(v != "O"), int(v != "I"))
            for (k, b), v in zip(self.variables, flags)
        )
        groups_hash = signature(
            (
                k,
                whole.members(k, result.lower[k])[0],
                whole.members(k, result.upper[k])[0],
            )
            for k in self.order
        )
        shown, groups = whole.make(result.lower, result.upper, True)
        tree, _ = whole.make(result.lower, result.upper, False)
        if mask == 0:
            check(
                not n and shown == whole.baseline,
                "no-study reconstruction differs from G37",
            )
        added = {k: name for k, (name, _) in groups.items() if k in self.free}
        check(len(added) == new and len(groups) == unique, "unique count")
        focus = control.audit(whole, self.layer, panel, mask, result, groups)
        return State(
            (n, 0, 1, unique, new, var_hash, groups_hash),
            (
                inside,
                outside,
                open_,
                len(frame.order) - unique,
                tree_sha(shown),
                tree_sha(tree),
            ),
            flags,
            added,
            focus,
        )

    def trial(self, table, panel, codes, control, reference):
        tag = (panel, self.layer)
        full = self.frame.solve(codes)
        suspension = endpoints(full.conflicts)
        states = {}
        for mask in MASKS:
            active = frozenset(x for x, v in codes.items() if mask & v)
            raw = full if mask == 7 else self.frame.solve(active)
            check(
                set(raw.conflicts) == {p for p in full.conflicts if set(p) <= active},
                "subset edge mismatch",
            )
            for (a, b), trace in sorted(raw.conflicts.items()):
                table["conflicts.tsv.gz"].append((*tag, mask, *a, *b, *trace))
            chosen = settings(self.frame, active, raw.conflicts, suspension)
            for x in sorted(active & suspension):
                table["deferred.tsv.gz"].append(
                    (
                        *tag,
                        mask,
                        *x,
                        codes[x],
                        int(x not in chosen[1]),
                        int(x not in chosen[2]),
                    )
                )
            unique_sets = {}
            for policy, available in zip(POLICIES, chosen):
                key = (*tag, mask, policy)
                if available not in unique_sets:
                    result = raw if available == active else self.frame.solve(available)
                    unique_sets[available] = self.summarize(
                        result, control, panel, mask
                    )
                state = unique_sets[available]
                states[mask, policy] = state
                table["summary.tsv"].append((*key, *state.stats))
                if state.newly is not None:
                    table["evidence.tsv.gz"].append((*key, *state.evidence))
                    table["focus.tsv"].append((*key, *state.focus))
                else:
                    check(policy == "split", "deferred infeasible")
                if mask == 7:
                    before = reference[
                        panel,
                        self.layer,
                        "split" if policy == "split" else "split_deferred",
                    ]
                    check(state.newly == before, "full-on member IDs differ from G41")
            dynamic = states[mask, "split_deferred"]
            frozen = states[mask, "split_frozen"]
            check(
                frozen.newly.items() <= dynamic.newly.items(),
                "frozen/dynamic nonnested",
            )
            delta = sum(a != b for a, b in zip(dynamic.flags, frozen.flags))
            table["contrast.tsv"].append(
                (
                    *tag,
                    mask,
                    len(chosen[1] - chosen[2]),
                    delta,
                    len(dynamic.newly) - len(frozen.newly),
                )
            )
        self.changes(table, panel, states, codes)
        self.whole.cache.clear()
        return states

    def changes(self, table, panel, states, codes):
        tag = (panel, self.layer)
        for policy in POLICIES:
            outcomes = {mask: states[mask, policy].newly for mask in MASKS}
            feasible = {mask: d for mask, d in outcomes.items() if d is not None}
            complete = outcomes[7]
            successes = defaultdict(set)
            for mask, now in feasible.items():
                for k, v in now.items():
                    successes[k, v].add(mask)
            for (k, v), wins in sorted(successes.items()):
                status = (
                    "unavailable"
                    if complete is None
                    else "full"
                    if complete.get(k) == v
                    else "other_id"
                    if k in complete
                    else "subset_only"
                )
                table["recovery.tsv.gz"].append(
                    (*tag, policy, k, v, status, *types(wins))
                )
            for mask, values in feasible.items():
                other = (0, 0, 0, 0) if complete is not None else ("", "", "", "")
                if complete is not None:
                    same = len(values.items() & complete.items())
                    lost = len(complete.keys() - values.keys())
                    gained = len(values.keys() - complete.keys())
                    changed = len(values) - same - gained
                    other = (same, lost, gained, changed)
                table["compare.tsv"].append((*tag, mask, policy, len(values), *other))
            for x, a in feasible.items():
                for y, b in feasible.items():
                    if x == y or x & y != x:
                        continue
                    for k, v in sorted(a.items() - b.items()):
                        check(
                            policy == "split_deferred",
                            "loss under increasing frozen inputs",
                        )
                        table["exceptions.tsv.gz"].append(
                            (*tag, policy, x, y, k, v, b.get(k, ""))
                        )
        for k in sorted(self.frame.targets):
            if k not in self.free:
                continue
            collected = {
                state.newly[k]
                for state in states.values()
                if state.newly is not None and k in state.newly
            }
            if not collected:
                continue
            for b in sorted(self.frame.choices[k]):
                table["direct.tsv.gz"].append(
                    (
                        *tag,
                        k,
                        b,
                        codes.get((k, b, "in"), 0),
                        codes.get((k, b, "out"), 0),
                    )
                )


def full_reference(study):
    d = {
        (r["panel"], r["layer"], r["policy"]): ({} if r["feasible"] == "1" else None)
        for r in read(study / "g41/results/summary.tsv")
        if r["policy"] in POLICIES
    }
    for r in read(study / "g41/results/new.tsv.gz"):
        if r["policy"] in POLICIES:
            d[r["panel"], r["layer"], r["policy"]][r["node"]] = r["id"]
    return d
