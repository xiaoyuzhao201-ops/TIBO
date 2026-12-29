"""Independent G62 tree weights by recursive placement selection and Pareto convolution."""

from __future__ import annotations

import sys
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import product
from math import comb, prod
from pathlib import Path

HERE = Path(__file__).resolve().parent
STUDY = HERE.parents[1]
sys.path.insert(0, str(STUDY.parent))
from study.g40.constraints.history import check, read
from study.g42.independent.scores import frontier, select

ORIGIN = ((0, 0),)
BLANK = (ORIGIN, ORIGIN)
EDGE = {None: BLANK, 0: (ORIGIN, ((0, 1),)), 1: (((1, 0),), ORIGIN)}
# Single-process memoized solver. Change only inside slices.restrict, which
# clears every dependent cache both on entry and on exit.
WINDOW = None


@lru_cache(None)
def count(d):
    if d <= 2:
        return 1
    return count(d - 1) * (2 * d - 3)


def supported(values):
    """Lower convex boundary, retaining collinear points for ties."""
    if WINDOW and WINDOW[2]:
        a, b, _ = WINDOW
        terms = set(values)
        best = min(a * g + b * l for g, l in terms)
        return tuple(sorted((g, l) for g, l in terms if a * g + b * l == best))
    out = []
    for point in frontier(values):
        x, y = point
        while len(out) > 1:
            (a, b), (c, d) = out[-2:]
            if (d - b) * (x - c) <= (y - d) * (c - a):
                break
            out.pop()
        out.append(point)
    if WINDOW:
        a, b, _ = WINDOW
        # Slopes increase along 'out'. At the lower endpoint remove
        # increasing costs only, so collinear ties on this face survive.
        while len(out) > 1:
            (g, l), (h, m) = out[-2:]
            if a * (h - g) <= b * (l - m):
                break
            out.pop()
    return tuple(out)


@lru_cache(maxsize=131072)
def attach(u, v, external=True):
    sides = [supported((g + p, l + q) for g, l in u[i] for p, q in v[i]) for i in range(2)]
    if not external:
        return tuple(sides)
    a, b = sides
    x = supported(a + tuple((g + 1, l) for g, l in b))
    y = supported(b + tuple((g, l + 1) for g, l in a))
    return x, y


def halves(family):
    """Enumerate unordered splits of a multiset. Halve equal multiplicities once."""
    states, sizes = zip(*sorted(Counter(family).items()))
    for x in product(*(range(n + 1) for n in sizes)):
        if not any(x):
            continue
        y = tuple(a - b for a, b in zip(sizes, x, strict=True))
        if x > y:
            continue
        factor = prod(comb(i, k) for i, k in zip(sizes, x, strict=True))
        if x == y:
            check(factor % 2 == 0, "unlabeled terminal")
            factor //= 2
        take = lambda a: tuple(s for s, n in zip(states, a, strict=True) for _ in range(n))
        yield take(x), take(y), factor


@lru_cache(maxsize=50000)
def refinements(family, external=True):
    n = len(family)
    if n == 1:
        return ((family[0], 1),)
    check(n >= 2, "nonbranching vertex")
    if external:
        if family[0] == family[-1] and family[0] in EDGE.values():
            return ((family[0], count(n)),)
        informative = tuple(t for t in family if t != BLANK)
        if len(informative) < n:
            supply = count(n) // count(len(informative))
            return tuple((r, num * supply) for r, num in refinements(informative))
    table = Counter()
    for a, b, w in halves(family):
        for x, p in refinements(a):
            for y, q in refinements(b):
                table[attach(x, y, external)] += p * q * w
    check(sum(table.values()) == count(n), "local degree census")
    return tuple(table.items())


def data():
    base = STUDY / "g42/independent/structure"
    targets = defaultdict(dict)
    residents = defaultdict(lambda: defaultdict(list))
    blocks = defaultdict(dict)
    choices = defaultdict(lambda: defaultdict(dict))

    def key(r):
        return r["panel"], r["layer"]

    for r in read(base / "targets.tsv.gz"):
        targets[key(r)][r["node"]] = r["parent"]
    for r in read(base / "anchors.tsv.gz"):
        residents[key(r)][r["parent"]].append(r["unit"])
    for r in read(base / "blocks.tsv.gz"):
        blocks[key(r)][r["block"]] = tuple(r["units"].split(","))
        choices[(*key(r), "")][0][r["block"]] = frozenset(r["locations"].split(","))
    # The independent G57 subdivision has 74 rectangles, distinct from
    # the main program's 68. Baseline rows have already been included.
    for r in read(STUDY / "g57/independent/domains.tsv.gz"):
        if r["representative"]:
            choices["g40", r["layer"], r["representative"]][int(r["part"])][r["block"]] = frozenset(
                r["owners"].split(",")
            )
    check(len(choices) == 74, "study coverage")
    for case, domains in choices.items():
        p = case[:2]
        yield case, (targets[p], residents[p], blocks[p], domains)


def solve(parent, anchors, blocks, opts, obs, filter_local=None):
    """Pass each mobile block down to exactly one child, or keep it here.

    The state is the subset sent to this subtree, not an upgoing bit set.
    A certain block has one admissible owner. Blocks are passed along
    a unique descending chain or, if necessary, split into sibling choices.
    """
    check(opts.keys() == blocks.keys(), "incomplete locations")
    (root,) = [k for k, v in parent.items() if not v]
    children = defaultdict(list)
    for v, p in parent.items():
        children[p].append(v)
    # Topmost owner, also an ancestor of every possible attachment.
    allow = defaultdict(set)
    start = defaultdict(set)
    down = defaultdict(lambda: defaultdict(set))
    for b, locations in opts.items():
        (top,) = [n for n in locations if parent[n] not in locations]
        start[top].add(b)
        for x in locations:
            allow[x].add(b)
            if x != top:
                down[parent[x]][b].add(x)

    def terms(units):
        return tuple(EDGE[obs.get(x)] for x in units)

    fixed = {k: terms(anchors[k]) for k in parent}
    payload = {b: terms(us) for b, us in blocks.items()}
    peak = 0

    @lru_cache(maxsize=32768)
    def route(n, j, available):
        """Distribute a subset to daughter j, pass the rest to later daughters.

        With k available blocks and d daughters this avoids listing (d+1)^k
        owner tuples. The multiplicity of equal sibling histograms is kept.
        """
        if j == len(children[n]):
            return (((available, ()), 1),)
        daughter = children[n][j]
        can = tuple(b for b in available if daughter in down[n][b])
        rows = Counter()
        for take in product((False, True), repeat=len(can)):
            sent = tuple(b for b, flag in zip(can, take, strict=True) if flag)
            remaining = tuple(b for b in available if b not in sent)
            rest = route(n, j + 1, remaining)
            for edge, count in visit(daughter, sent):
                for (selected, terms), number in rest:
                    rows[selected, tuple(sorted((*terms, edge)))] += count * number
        return tuple(rows.items())

    @lru_cache(None)
    def visit(n, incoming):
        nonlocal peak
        table = Counter()
        blocklist = tuple(sorted(start[n] | set(incoming)))
        check(set(blocklist) <= allow[n], "wrong incoming domain")
        for (attached, terms), coefficient in route(n, 0, blocklist):
            direct = fixed[n] + terms
            if filter_local:
                selected = filter_local(n, attached, payload, direct)
            else:
                others = tuple(w for b in attached for w in payload[b])
                selected = refinements(tuple(sorted(direct + others)), n != root)
            for vector, ways in selected:
                table[vector] += ways * coefficient
        peak = max(peak, len(table))
        return tuple(table.items())

    main = visit(root, ())
    size = visit.cache_info().currsize
    visit.cache_clear()
    route.cache_clear()
    return main, peak, size


def result(structure, obs):
    parent, anchors, blocks, domains = structure
    mixed = Counter()
    for rect in domains.values():
        table, peak, calls = solve(parent, anchors, blocks, rect, obs)
        mixed.update(dict(table))
    return mixed


def spectra(table):
    dist = defaultdict(Counter)
    for state, p in table.items():
        for pair, key in select(state).items():
            dist[pair][key] += p
    return dist
