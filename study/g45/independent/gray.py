"""Gray-code traversal on a fixed rooted tree. No imports from TIBO's scoring code."""

from functools import cache

TREATMENTS = (
    "native",
    "masked",
    "one",
    "direct",
    "screened",
    "direct_screened",
    "marine_broad",
    "submerged",
)
COSTS = {"1:1": (1, 1), "2:1": (2, 1), "1:2": (1, 2)}
ROOTS = {"0": (0,), "1": (1,), "free": (0, 1)}
ZERO = ((0, 0),)
EMPTY = (ZERO, ZERO)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def nondominated(pairs):
    """Sort by gains, then losses. Each strict decrease of losses is retained."""
    keep = []
    for g, l in sorted(pairs):
        if not keep or l < keep[-1][1]:
            keep.append((g, l))
    return tuple(keep)


def leaf(value):
    if value is None:
        return EMPTY
    require(value in (0, 1), "unknown observed state")
    return (((0, 0),), ((0, 1),)) if not value else (((1, 0),), ((0, 0),))


@cache
def combine(x, y):
    """Each sibling contributes its own gain/loss pair for this parent state."""
    return tuple(
        nondominated((a + c, b + d) for a, b in u for c, d in v) for u, v in zip(x, y, strict=True)
    )


@cache
def edge(profile):
    """For a real edge allow changes of state. Collapsed edges skip this operation."""
    zero, one = profile
    down = nondominated((*zero, *((g + 1, l) for g, l in one)))
    up = nondominated((*one, *((g, l + 1) for g, l in zero)))
    return down, up


def optima(profile, root, cost):
    require(root in ROOTS and cost in COSTS, "unknown model")
    a, b = COSTS[cost]
    candidates = [(a * g + b * l, (s, g, l)) for s in ROOTS[root] for g, l in profile[s]]
    best = min(value for value, _ in candidates)
    return best, tuple(sorted(v for value, v in candidates if value == best))


def compact(vectors):
    return "|".join(f"{s},{g},{l}" for s, g, l in sorted(vectors))


def order(children, root):
    """Verify one rooted tree. Each leaf is represented by an empty tuple."""
    parent = {root: None}
    traversal = [root]
    for node in traversal:
        require(node in children, "missing node")
        for child in children[node]:
            require(child not in parent, "repeated child")
            parent[child] = node
            traversal.append(child)
    require(parent.keys() == children.keys(), "disconnected tree")
    return parent, traversal


def enumerate_profiles(children, root, optional, labels):
    """Return both root-state frontiers in numeric mask order, including all ties.

    Work on the most resolved tree. An unselected branch forces identical states
    at its ends. Thus the vertex survives as a bookkeeping device but contributes
    no edge cost. In Gray order only one such equality flips on each step.
    """
    parent, traversal = order(children, root)
    where = {v: 1 << j for j, v in enumerate(optional)}
    require(
        len(where) == len(optional) and all(v != root and children.get(v) for v in optional),
        "invalid optional branch",
    )
    require(
        all(u in children and not children[u] for u in labels), "label on a missing unit or group"
    )
    # Subtrees without a variable edge are folded exactly once. For each
    # affected vertex, recombine only the remaining nonconstant children.
    changing = set()
    variable, constant, output, inside = {}, {}, {}, {}
    for v in reversed(traversal):
        if not children[v]:
            output[v] = leaf(labels.get(v))
            continue
        partition = []
        fixed = EMPTY
        current = EMPTY
        for child in children[v]:
            current = combine(current, output[child])
            if child in changing:
                partition.append(child)
            else:
                fixed = combine(fixed, output[child])
        constant[v] = fixed
        variable[v] = partition
        inside[v] = current
        if partition or v in where:
            changing.add(v)
        output[v] = current if v == root or v in where else edge(current)
    results = [None] * (1 << len(optional))
    results[0] = output[root]
    for j in range(1, len(results)):
        mask = j ^ (j >> 1)
        node = optional[(j & -j).bit_length() - 1]
        while True:
            current = inside[node]
            message = (
                current
                if node == root or (node in where and not where[node] & mask)
                else edge(current)
            )
            if message == output[node]:
                break
            output[node] = message
            if node == root:
                break
            node = parent[node]
            current = constant[node]
            for child in variable[node]:
                current = combine(current, output[child])
            inside[node] = current
        results[mask] = output[root]
    require(all(results), "missing mask")
    return results


def minimal(candidates):
    """Inspect candidates in numeric order, in which every proper subset comes first."""
    representatives = []
    for m in sorted(candidates):
        if not any(k & m == k for k in representatives):
            representatives.append(m)
            if not m:
                break
    return representatives


def certificates(valid):
    """Do not presume that a property is preserved when more branches are selected."""
    size = len(valid)
    require(
        size and not size & (size - 1) and valid[-1], "expected a power set and a valid full tree"
    )
    obtains = minimal(i for i, v in enumerate(valid) if v)
    loses = minimal(i for i, v in enumerate(reversed(valid)) if not v)
    # Keeping B guarantees the goal on every larger tree iff B intersects
    # each minimal failing deletion. Build the minimal hitting sets directly.
    retains = [0]
    for bad in loses:
        candidates = set()
        for keep in retains:
            if keep & bad:
                candidates.add(keep)
            else:
                remaining = bad
                while remaining:
                    bit = remaining & -remaining
                    candidates.add(keep | bit)
                    remaining -= bit
        retains = minimal(candidates)
    return {"obtain": obtains, "lose": loses, "retain": retains}
