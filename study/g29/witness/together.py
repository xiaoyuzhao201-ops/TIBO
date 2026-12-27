"""Can a single refinement realise two jointly minimal reconstructions?"""

from itertools import product


def fee(seen, p):
    return 0 if seen == 1 << p else 1 if seen == 3 else 2


def compatible(mask, p, q):
    # 2*first+second is the index of a child-state pair in the mask.
    return not all(
        mask & (1 << (2 * a + b)) for a, b in [(1 - p, 1 - q), (1 - p, q), (p, 1 - q)]
    )


def pair_join(subtrees, assign, p, q, join):
    groups = []
    for j, state in enumerate((p, q)):
        side = {i for i, t in enumerate(assign) if t[j] != state}
        if 1 < len(side) < len(assign):
            groups.append(side)
    forest = [({i}, s) for i, s in enumerate(subtrees)]
    for side in sorted(groups, key=len):
        outside = []
        inside = []
        for block, x in forest:
            if block <= side:
                inside.append(x)
            else:
                if not block.isdisjoint(side):
                    raise ValueError("incompatible constraints")
                outside.append((block, x))
        forest = outside + [(side, join(inside))]
    return join([x for _, x in forest])


def paired(source, labels1, labels2, join):
    # Each score in either coordinate is minimised jointly over states and
    # all refinements, independently of the second coordinate.
    labels = (labels1, labels2)
    best = {}
    results = {}
    pairs = list(product((0, 1), repeat=2))
    local = {}
    for i in range(1, 16):
        a, b = (
            sum(
                1 << u
                for u in {
                    states[j]
                    for states in pairs
                    if i & (1 << (2 * states[0] + states[1]))
                }
            )
            for j in (0, 1)
        )
        local[i] = (a, b)
    for v in reversed(source.order):
        if v in source.leaves:
            best[v] = tuple(
                tuple(0 if ls[v] in (p, "?") else 10**6 for p in (0, 1))
                for ls in labels
            )
            results[v] = {
                (p, q, 0, 0): v
                for p, q in pairs
                if not (best[v][0][p] or best[v][1][q])
            }
            continue
        children = source.ch[v]
        if len(children) < 2:
            raise ValueError("requires the induced trees")
        best[v] = []
        for j in (0, 1):
            costs = {0: 0}
            for child in children:
                tmp = {}
                for m, c in costs.items():
                    for i in (0, 1):
                        index = m | (1 << i)
                        tmp[index] = min(tmp.get(index, 10**6), c + best[child][j][i])
                costs = tmp
            best[v].append(
                tuple(min(c + fee(m, p) for m, c in costs.items()) for p in (0, 1))
            )
        cap = [max(best[v][j]) - sum(min(best[c][j]) for c in children) for j in (0, 1)]
        if max(cap) > 2:
            raise ValueError("excess bound")
        state = {(0, 0, 0, 0, 0): ()}
        for child in children:
            nxt = {}
            x, y = best[child]
            for p, q, g, h in results[child]:
                a = x[p] - min(x)
                b = y[q] - min(y)
                flag = 1 << (2 * p + q)
                for (mask, i, j, u, w), pred in state.items():
                    if i + a > cap[0] or j + b > cap[1]:
                        continue
                    k = mask | flag, i + a, j + b, u + g, w + h
                    if k not in nxt:
                        nxt[k] = pred + ((p, q, g, h),)
            state = nxt
        out = {}
        for (i, c, d, g, h), seq in state.items():
            a, b = local[i]
            for p, q in pairs:
                if not compatible(i, p, q):
                    continue
                x = fee(a, p)
                y = fee(b, q)
                if c + x != best[v][0][p] - max(best[v][0]) + cap[0]:
                    continue
                if d + y != best[v][1][q] - max(best[v][1]) + cap[1]:
                    continue
                entry = (p, q, g + x * (1 - p), h + y * (1 - q))
                if entry not in out:
                    sub = [results[z][r] for z, r in zip(children, seq, strict=True)]
                    out[entry] = pair_join(sub, seq, p, q, join)
        results[v] = out
    return (best[source.root][0][0], best[source.root][1][0]), {
        (g, h): t for (p, q, g, h), t in results[source.root].items() if p == q == 0
    }
