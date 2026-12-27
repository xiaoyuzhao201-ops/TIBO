"""Finite-character inference conditional on one rooted tree. See docs/theory/ancestry.md."""
from collections.abc import Mapping
from math import exp, fsum, inf, isclose, log

from .graph import Tree
from .validate import require


def tree_inputs(doc, tree_id):
    """Extract a tree from validated TEL, refusing to discard additional ancestry."""
    require(any(t["id"] == tree_id for t in doc["trees"]), "unknown tree")
    require(not any(r["tree"] == tree_id for r in doc.get("reticulations", ())),
            "cannot use a reticulation network as a tree")
    tree = Tree(doc, tree_id)
    return {x: list(tree.children[x]) for x in tree.order}, tree.root


def _order(children, root, reticulations):
    require(not reticulations, "cannot use a reticulation network as a tree")
    require(isinstance(children, Mapping), "expected child lists")
    require(isinstance(root, str) and root, "expected nonempty root ID")
    seen = {root}
    for x, group in children.items():
        require(isinstance(group, (list, tuple)), "expected child list")
        if x is None:  # Tree.children includes the virtual parent of the root.
            require(list(group) == [root], "expected one root")
            continue
        require(isinstance(x, str) and x, "invalid parent ID")
        for y in group:
            require(isinstance(y, str) and y, "invalid child ID")
            require(y not in seen, "multiple parents, duplicate edge or cycle")
            seen.add(y)
    order = [root]
    for x in order:
        order.extend(children.get(x, ()))
    require(set(order) == seen | (children.keys() - {None}), "disconnected tree or cycle")
    return order


def _label(x):
    return type(x) is int or (isinstance(x, str) and x != "")


def _inputs(children, root, observations, states, reticulations):
    order = _order(children, root, reticulations)
    require(isinstance(states, (list, tuple)) and states and all(map(_label, states))
            and len(set(states)) == len(states), "expected unique ordered state labels")
    require(isinstance(observations, Mapping) and observations.keys() <= set(order),
            "observation outside tree")
    indices = {s: i for i, s in enumerate(states)}
    allowed = dict.fromkeys(order, tuple(range(len(states))))
    for x, value in observations.items():
        if value is None:
            continue
        choices = value if isinstance(value, (list, tuple, set, frozenset)) else [value]
        require(choices and all(_label(v) and v in indices for v in choices)
                and len(set(choices)) == len(choices), f"invalid observation at {x}")
        allowed[x] = tuple(sorted(indices[v] for v in choices))
    return order, allowed


def _vector(row, size):
    require(isinstance(row, (list, tuple)) and len(row) == size, "wrong matrix/vector shape")


def _log_probs(row):
    require(all(type(p) in (int, float) and 0 <= p <= 1 for p in row)
            and isclose(fsum(row), 1, rel_tol=0, abs_tol=1e-12),
            "expected finite probabilities summing to one")
    return tuple(log(p) if p else -inf for p in row)


def _costs(row):
    require(all(type(v) is int and v >= 0 for v in row), "expected nonnegative integer costs")
    return tuple(row)


def _matrices(raw, order, size, convert):
    def matrix(rows):
        _vector(rows, size)
        for row in rows:
            _vector(row, size)
        return tuple(convert(row) for row in rows)

    if isinstance(raw, Mapping):
        require(raw.keys() == set(order[1:]), "expected one matrix per non-root node")
        return {x: matrix(raw[x]) for x in order[1:]}
    return dict.fromkeys(order[1:], matrix(raw))


def _status(flags):
    flags = set(flags)
    return "possible" if len(flags) > 1 else "necessary" if True in flags else "impossible"


def sankoff(children, root, observations, states, costs=None, *, reticulations=()):
    """Count minimizing assignments and return their exact node and edge supports."""
    order, allowed = _inputs(children, root, observations, states, reticulations)
    if costs is None:
        costs = [[int(a != b) for b in states] for a in states]
    matrices = _matrices(costs, order, len(states), _costs)
    scores, ways, choices = {}, {}, {}
    for x in reversed(order):
        scores[x] = dict.fromkeys(allowed[x], 0)
        ways[x] = dict.fromkeys(allowed[x], 1)
        for y in children.get(x, ()):
            choices[y] = {}
            for a in allowed[x]:
                values = {b: scores[y][b] + matrices[y][a][b] for b in allowed[y]}
                best = min(values.values())
                opts = tuple(b for b in allowed[y] if values[b] == best)
                choices[y][a] = opts
                scores[x][a] += best
                ways[x][a] *= sum(ways[y][b] for b in opts)

    cost = min(scores[root].values())
    support = {root: [a for a in allowed[root] if scores[root][a] == cost]}
    count = sum(ways[root][a] for a in support[root])
    edges = {}
    for x in order:
        for y in children.get(x, ()):
            pairs = [(a, b) for a in support[x] for b in choices[y][a]]
            support[y] = sorted({b for a, b in pairs})
            edges[y] = dict(parent=x, pairs=[[states[a], states[b]] for a, b in pairs],
                            change=_status(a != b for a, b in pairs))
    nodes = {x: [states[a] for a in support[x]] for x in order}
    return dict(cost=cost, count=count, nodes=nodes, edges=edges)


def origins(result, state):
    """Range of entries across optimal assignments. A focal root is not an entry."""
    require(_label(state), "invalid focal state")
    nodes = result["nodes"]
    kids = {x: [] for x in nodes}
    for y, edge in result["edges"].items():
        kids[edge["parent"]].append(y)
    root, = nodes.keys() - result["edges"].keys()
    order = _order(kids, root, ())
    bounds, edges = {}, {}
    for x in reversed(order):
        bounds[x] = {a: (0, 0) for a in nodes[x]}
        for y in kids[x]:
            pairs = result["edges"][y]["pairs"]
            edges[y] = dict(entry=_status(a != state == b for a, b in pairs),
                            inheritance=_status(a == state == b for a, b in pairs),
                            loss=_status(a == state != b for a, b in pairs))
            ranges = {a: [] for a in nodes[x]}
            for a, b in pairs:
                entry = int(a != state == b)
                lo, hi = bounds[y][b]
                ranges[a].append((lo + entry, hi + entry))
            for a, intervals in ranges.items():
                lo, hi = bounds[x][a]
                bounds[x][a] = (lo + min(i for i, j in intervals),
                                hi + max(j for i, j in intervals))
    return dict(minimum=min(i for i, j in bounds[root].values()),
                maximum=max(j for i, j in bounds[root].values()), edges=edges)


def _logsum(values):
    values = tuple(values)
    peak = max(values)
    if peak == -inf:
        return -inf
    return peak + log(fsum(exp(v - peak) for v in values))


def _normalize(values):
    peak = max(values)
    require(peak != -inf, "observations have zero probability")
    shifted = [v - peak for v in values]
    total = _logsum(shifted)
    return [v - total for v in shifted]


def posterior(children, root, observations, states, prior, transitions, *, reticulations=()):
    """Log evidence and posterior node/edge marginals under explicit Markov kernels."""
    order, allowed = _inputs(children, root, observations, states, reticulations)
    size = len(states)
    _vector(prior, size)
    initial = _log_probs(prior)
    kernels = _matrices(transitions, order, size, _log_probs)
    indices = range(size)
    upward, scales = {}, []
    for x in reversed(order):
        messages = []
        for y in children.get(x, ()):
            messages.append([_logsum(row[b] + upward[y][b] for b in indices)
                             for row in kernels[y]])
        values = [-inf] * size
        for a in allowed[x]:
            values[a] = fsum(m[a] for m in messages)
        peak = max(values)
        require(peak != -inf, "observations have zero probability")
        scales.append(peak)
        upward[x] = [v - peak for v in values]

    weights = [initial[a] + upward[root][a] for a in indices]
    marginals = {root: _normalize(weights)}
    likelihood = fsum([*scales, _logsum(weights)])
    edges = {}
    for x in order:
        for y in children.get(x, ()):
            # Condition on the parent. Zero-mass parents need no conditional.
            joint = []
            for a, mass in enumerate(marginals[x]):
                if mass == -inf:
                    joint.append([-inf] * size)
                else:
                    conditional = _normalize([kernels[y][a][b] + upward[y][b] for b in indices])
                    joint.append([mass + p for p in conditional])
            marginals[y] = _normalize([_logsum(col) for col in zip(*joint)])
            edges[y] = dict(parent=x, joint=[[exp(p) for p in row] for row in joint])
    nodes = {x: [exp(p) for p in marginals[x]] for x in order}
    return dict(log_likelihood=likelihood, nodes=nodes, edges=edges)
