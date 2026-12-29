"""Trace individual G46 membership fixes to a sufficient original request."""

from collections import defaultdict, deque

from study.g40.constraints.history import check

from .conflict_choices import label
from .study_removal_sources import WEIGHTS


def spread(frame, active):
    """Breadth-first closure. Store one shortest path, without claiming uniqueness."""
    pending = deque(sorted(active))
    previous = dict.fromkeys(pending)
    while pending:
        k, b, a = x = pending.popleft()
        p = frame.parent[k]
        candidates = []
        if a == "in":
            if p is not None and b in frame.choices[p]:
                candidates.append((p, b, "in"))
            candidates.extend(
                (c, b, "out")
                for c in frame.children[p]
                if c != k and b in frame.choices[c]
            )
        else:
            candidates.extend(
                (c, b, "out") for c in frame.children[k] if b in frame.choices[c]
            )
        bands = frame.targets[k].bands
        if len(bands) > 1:
            j = next(i for i, (_, v) in enumerate(bands) if b in v)
            before = bands[:j] if a == "in" else bands[j + 1 :]
            candidates.extend((k, v, a) for _, band in before for v in band)
        for y in candidates:
            if y not in previous:
                previous[y] = x
                pending.append(y)
    return previous


def trace(previous, demand):
    path = [demand]
    while previous[path[-1]] is not None:
        path.append(previous[path[-1]])
    return tuple(reversed(path))


def audit(series, table, panel, codes, blocked, states):
    """On these treatments conflict deferral also commutes with every study subset.

    Explicit checks below guard against extending this empirical result to a
    changed graph. The main solver always calculates each condition separately.
    """
    added = set().union(*(r.newly for r in states.values() if r.newly is not None))
    positions = {v: i for i, v in enumerate(series.variables)}
    support = defaultdict(int)
    signs = {}
    for w in WEIGHTS:
        starting = {x for x, code in codes.items() if code & w and x not in blocked}
        parents = spread(series.frame, starting)
        forced = states[w, "split_frozen"].flags
        check(
            len(parents) == len(forced) - forced.count("?"),
            "unexplained forced variable",
        )
        for x in sorted(parents):
            k, b, a = x
            sign = "I" if a == "in" else "O"
            check(
                forced[positions[k, b]] == sign
                and signs.setdefault((k, b), sign) == sign,
                "opposing singleton evidence",
            )
            support[k, b] |= w
            if k in added:
                route = trace(parents, x)
                check(route[0] in starting, "missing original demand")
                table["paths.tsv.gz"].append(
                    (
                        panel,
                        series.layer,
                        w,
                        *x,
                        *route[0],
                        len(route) - 1,
                        ",".join(map(label, route)),
                    )
                )
    compact = tuple(
        (signs.get(key, "?"), support.get(key, 0)) for key in series.variables
    )
    for mask in range(8):
        expected = "".join(s if w & mask else "?" for s, w in compact)
        for policy in ("split", "split_deferred", "split_frozen"):
            state = states[mask, policy]
            if state.newly is not None:
                check(
                    state.flags == expected,
                    (
                        "joint effect requires additional traces",
                        panel,
                        series.layer,
                        mask,
                        policy,
                    ),
                )
    return tuple((s + str(w) if w else "-") for s, w in compact)
