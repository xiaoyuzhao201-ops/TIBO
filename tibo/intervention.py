"""Replay membership requests and give explicit implication paths for a single intervention."""

from .boundary_logic import requirements
from .sensitivity_results import block_source
from .systematics import ensure

ACTIONS = ("in", "out")
EDGE_FIELDS = (
    "node block action other_node other_block other_action kind first_path second_path".split()
)


def hard_requests(frame, panel):
    return frozenset(frame.demands(requirements(block_source(panel))[frame.layer])["split"])


def status(case, i):
    if not case.feasible:
        return "infeasible"
    return "in" if i in case.yes else "out" if i in case.no else "open"


def edge_map(frame, case):
    labels = {}
    for view in frame.conflicts(case):
        pair = (view[:3], view[3:6])
        ensure(pair not in labels, "duplicate conflict")
        labels[pair] = dict(zip(EDGE_FIELDS, view, strict=True))
    return labels


def extrema(frame, node, case):
    if not case.feasible:
        return None
    c = frame.d.core(node)
    lo, hi, ways = frame.bounds(node, case)
    name = frame.d.group(c | lo)
    return dict(
        low=name,
        high=name if lo == hi else frame.d.group(c | hi),
        min_units=len(c | lo),
        max_units=len(c | hi),
        ways=ways,
    )


def flags_at(terms, i):
    return sum(1 << k for k, t in enumerate(ACTIONS) if (i, t) in terms)


def replace(terms, changes):
    """Update only local requests. Bit 1 means include, bit 2 means exclude."""
    removed = set()
    added = set()
    for i, bits in changes.items():
        ensure(0 <= bits <= 3, "invalid split flags")
        for j, sign in enumerate(ACTIONS):
            pair = i, sign
            if bits & (1 << j):
                if pair not in terms:
                    added.add(pair)
            elif pair in terms:
                removed.add(pair)
    return frozenset(removed), frozenset(added)


def shifted(frame, terms, change):
    removed, added = change
    hard = frame.closure.solve((terms - removed) | added)
    partial = frame.closure.solve(hard.requirements, defer=True) if not hard.feasible else hard
    return hard, partial


def changed(a, b):
    ensure(a.feasible and b.feasible, "no forced memberships for unsatisfiable requests")
    return (a.yes ^ b.yes) | (a.no ^ b.no)


def changes_for(frame, a, b):
    ids = changed(a, b)
    nodes = sorted({frame.key[i][0] for i in ids})
    shifts = []
    for node in nodes:
        old = extrema(frame, node, a)
        current = extrema(frame, node, b)
        ensure(current != old, "invisible changed membership")
        shifts.append(dict(node=node, **{"old_" + k: v for k, v in old.items()}, **current))
    variables = [
        dict(node=frame.key[i][0], block=frame.key[i][1], before=status(a, i), after=status(b, i))
        for i in sorted(ids, key=frame.key.__getitem__)
    ]
    return variables, shifts


def answers(frame, case, node, with_members=False):
    if node not in frame.nodes:
        if node not in frame.d.claims[frame.layer]:
            raise ValueError("unknown G10 internal target")
        group = frame.d.claims[frame.layer][node]
        return dict(status="excluded" if not group.kept else "no_G28_set")
    if not case.feasible:
        return dict(status="infeasible")
    info = extrema(frame, node, case)
    info["status"] = "unique" if info["ways"] == 1 else "ambiguous"
    if with_members:
        a, b, _ = frame.bounds(node, case)
        core = frame.d.core(node)
        info.update(required=sorted(core | a), optional=sorted(b - a))
    return info
