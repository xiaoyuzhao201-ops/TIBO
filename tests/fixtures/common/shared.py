"""Synthetic-only rooted compatibility tests. No external inputs. Use Python >= 3.10."""

import json
from collections import Counter, defaultdict, deque
from functools import cache
from itertools import combinations, combinations_with_replacement, product
from math import prod
from random import Random


def ensure(value, context):
    if not value:
        raise AssertionError(context)


def bits(mask):
    while mask:
        b = mask & -mask
        yield b
        mask ^= b


def subsets(mask):
    part = mask
    while True:
        yield part
        if not part:
            break
        part = (part - 1) & mask


def laminar(a, b):
    return not (a & b and a & ~b and b & ~a)


def name(mask):
    return "".join(chr(96 + b.bit_length()) for b in bits(mask))


def encode(s):
    return sum(1 << (ord(x) - 97) for x in s)


def allset(n):
    return (1 << n) - 1


def compatible(f, h, group, strict):
    c = f & group
    return (
        c.bit_count() < 2
        or c == f
        or c in h
        or (not strict and all(laminar(c, a) for a in h))
    )


def view(universe, units, edges):
    # Input units list non-singletons only. All omitted records are singletons.
    units = tuple(sorted(units))
    edges = tuple(sorted(edges))
    combined = 0
    for b in units:
        ensure(b and not b & ~universe and not b & combined, "unit partition")
        combined |= b
    full = units + tuple(bits(universe ^ combined))
    for e in edges:
        ensure(
            e
            and e != universe
            and not e & ~universe
            and all(not e & u or u & e == u for u in full),
            "edge must be a union of units",
        )
        ensure(sum(bool(e & u) for u in full) >= 2, "nontrivial edge")
    ensure(all(laminar(x, y) for x, y in combinations(edges, 2)), "tree compatibility")
    return units, edges


def direct(universe, f, a, v):
    u, edges = v
    return frozenset(
        a | z
        for z in subsets(universe ^ f)
        if all(not (a | z) & b or (a | z) & b == b for b in u)
        and all(laminar(a | z, e) for e in edges)
    )


def rules(universe, f, a, v):
    # Biclique implication (left, right) = every left member implies each right.
    positive = []
    negative = []
    arcs = []
    u, edges = v
    for b in u:
        arcs.append((b, b, "unit " + name(b)))
    for e in edges:
        c = f & e
        tag = "edge " + name(e)
        if not c:
            arcs.append((e, e, tag))
        elif c == a:
            arcs.append((universe ^ e, e, tag))
        elif not c & a:
            negative.append((e, tag))
        elif c & a == c:
            positive.append((e, tag))
        elif c & a == a:
            negative.append((universe ^ e, tag))
        else:
            raise ValueError(("crossing projection", a, e))
    return positive, negative, arcs


def shortest(pos, neg, arcs):
    queue = deque()
    path = {}
    for p, label in pos:
        for x in bits(p):
            if x not in path:
                path[x] = [label + " includes " + name(x)]
                queue.append(x)
    while queue:
        x = queue.popleft()
        for n, label in neg:
            if n & x:
                return path[x] + [label + " excludes " + name(x)]
        for p, q, label in arcs:
            if p & x:
                for y in bits(q):
                    if y not in path:
                        path[y] = path[x] + [label + ": " + name(x) + " -> " + name(y)]
                        queue.append(y)
    raise AssertionError("missing contradiction path")


def solve(universe, f, a, parts, explain=False):
    pos = [(a, "anchor")]
    neg = [(f ^ a, "anchor")]
    arcs = []
    for i, (p, n, e) in enumerate(parts, 1):
        if explain:
            tag = "T" + str(i) + " "
            pos.extend((x, tag + s) for x, s in p)
            neg.extend((x, tag + s) for x, s in n)
            arcs.extend((x, y, tag + s) for x, y, s in e)
        else:
            pos.extend(p)
            neg.extend(n)
            arcs.extend(e)
    reach = {x: x for x in bits(universe)}
    for left, right, _ in arcs:
        for b in bits(left):
            reach[b] |= right
    close(reach)
    low = forbidden = 0
    for x, _ in pos:
        for b in bits(x):
            low |= reach[b]
    for x, _ in neg:
        forbidden |= x
    if low & forbidden:
        path = shortest(pos, neg, arcs)
        return frozenset(), {"count": 0, "certificate": path if explain else len(path)}
    high = sum(x for x, r in reach.items() if not r & forbidden)
    free = high ^ low
    ranks = defaultdict(list)
    todo = free
    while todo:
        x = todo & -todo
        block = sum(y for y in bits(reach[x] & free) if reach[y] & x)
        ensure(block and not block & ~todo, "SCC")
        todo ^= block
        ranks[(reach[x] & free & ~block).bit_count()].append(block)
    total = 1
    prefix = low
    answers = {low}
    layers = []
    for depth, blocks in sorted(ranks.items()):
        choices = {0}
        for b in blocks:
            for z in bits(b):
                ensure((reach[z] & free) == ((prefix ^ low) | b), "weak order")
            choices |= {x | b for x in choices}
        total += (1 << len(blocks)) - 1
        answers.update(prefix | x for x in choices)
        layers.append([name(x) for x in blocks])
        prefix |= sum(blocks)
    ensure(
        prefix == high and len(answers) == total and (total == 1) == (low == high),
        "witness count",
    )
    return frozenset(answers), {
        "count": total,
        "min": name(low),
        "max": name(high),
        "layers": layers,
    }


def model_count(h, profiles):
    # No listing of witnesses here. Each optional SCC is a Boolean variable.
    if not all(p["count"] for p in profiles):
        return 0
    reach = {}
    member = []
    for p in profiles:
        ids = {}
        earlier = 0
        for layer in p["layers"]:
            current = 0
            for block in layer:
                bit = 1 << len(reach)
                reach[bit] = bit | earlier
                current |= bit
                for record in bits(encode(block)):
                    ids[record] = bit
            earlier = current
        member.append(ids)
    if not reach:
        return 1
    deny = {x: 0 for x in reach}
    for i, j in combinations(range(len(h)), 2):
        for r in member[i].keys() & member[j].keys():
            x, y = member[i][r], member[j][r]
            if not h[i] & h[j]:
                deny[x] |= y
                deny[y] |= x
            elif h[i] & h[j] == h[i]:
                reach[x] |= y
            else:
                reach[y] |= x
    close(reach)
    previous = {x: sum(y for y, deps in reach.items() if deps & x) for x in reach}
    incompatible = {}
    for x, xs in reach.items():
        forbidden = 0
        for y in bits(xs):
            for z in bits(deny[y]):
                forbidden |= previous[z]
        incompatible[x] = forbidden
    neighbours = {x: (reach[x] | previous[x] | incompatible[x]) for x in reach}

    @cache
    def ways(pool):
        if not pool:
            return 1
        x = max(bits(pool), key=lambda v: (neighbours[v] & pool).bit_count())
        group = front = x
        while front:
            linked = 0
            for b in bits(front):
                linked |= neighbours[b]
            front = linked & pool & ~group
            group |= front
        if group == x:
            return 1 << pool.bit_count()
        if group != pool:
            return ways(group) * ways(pool ^ group)
        negative = ways(pool & ~previous[x])
        positive = (
            0
            if reach[x] & incompatible[x]
            else ways(pool & ~(reach[x] | incompatible[x]))
        )
        return positive + negative

    result = ways(sum(reach))
    ways.cache_clear()
    return result


def close(reach):
    for x, xs in reach.items():
        for y, ys in reach.items():
            if x & ys:
                reach[y] = ys | xs


def joint(h, domains, profiles, check_all=False):
    # Full Cartesian enumeration only on tiny examples.
    answer = {
        t
        for t in product(*domains)
        if all(laminar(x, y) for x, y in combinations(t, 2))
    }
    ensure(model_count(h, profiles) == len(answer), "exact family count")
    ensure(bool(answer) == all(domains), "simultaneous existence")
    if not answer:
        return {"joint_count": 0}
    minima = tuple(min(d, key=int.bit_count) for d in domains)
    maxima = tuple(max(d, key=int.bit_count) for d in domains)
    ensure(minima in answer, "simultaneous minima")
    possible = all(
        not maxima[i] & maxima[j]
        for i, j in combinations(range(len(h)), 2)
        if not h[i] & h[j]
    )
    ensure(possible == (maxima in answer), "simultaneous maxima")
    independent = possible and all(
        not maxima[i] & ~minima[j]
        for i in range(len(h))
        for j in range(len(h))
        if i != j and h[i] & h[j] == h[i]
    )
    ensure(independent == (len(answer) == prod(map(len, domains))), "factorisation")
    for i, d in enumerate(domains):
        ensure({row[i] for row in answer} == d, "individual extension")
    if check_all:
        # Partial assignments that are themselves compatible must extend.
        for index in subsets(allset(len(h))):
            use = [j for j in range(len(h)) if index >> j & 1]
            for chosen in product(*(domains[j] for j in use)):
                if not all(laminar(x, y) for x, y in combinations(chosen, 2)):
                    continue
                extension = list(minima)
                for i, cluster in zip(use, chosen, strict=True):
                    for j, b in enumerate(h):
                        if b & h[i] == h[i]:
                            extension[j] |= cluster
                ensure(
                    tuple(extension) in answer
                    and tuple(extension[j] for j in use) == chosen,
                    "partial extension",
                )
    return {
        "joint_count": len(answer),
        "joint_max": possible,
        "factorises": independent,
        "joint_min": [name(x) for x in minima],
    }


def compressed(universe, f, a, trees):
    # Independent small-graph check of chain compression. Auxiliary vertices
    # encode threshold cuts. Only actual records count in a layer.
    groups = list(bits(universe))
    positive, negative = a, f ^ a
    chains = []
    for units, edges in trees:
        cuts = []
        for b in (*units, *edges):
            if b in units or not b & f:
                merged = 0
                keep = []
                for old in groups:
                    if old & b:
                        merged |= old
                    else:
                        keep.append(old)
                groups = [merged, *keep]
                continue
            common = b & f
            if common == a:
                cuts.append(b)
            elif not common & a:
                negative |= b
            elif common & a == common:
                positive |= b
            elif common & a == a:
                negative |= universe ^ b
            else:
                raise ValueError("crossing")
        if cuts:
            chains.append(sorted(cuts, key=int.bit_count))
    real = {1 << i: b for i, b in enumerate(groups)}
    reach = {x: x for x in real}
    for cuts in chains:
        slots = [1 << (len(reach) + i) for i in range(len(cuts))]
        for i, j in enumerate(slots):
            reach[j] = j | (slots[i - 1] if i else 0)
        for x, b in real.items():
            first = next((k for k, e in enumerate(cuts) if b & e), len(cuts))
            outside = max((k for k, e in enumerate(cuts) if b & ~e), default=-1)
            if first < len(cuts):
                reach[slots[first]] |= x
            if outside >= 0:
                reach[x] |= slots[outside]
    close(reach)
    on = off = 0
    for x, b in real.items():
        if b & positive:
            on |= reach[x]
        if b & negative:
            off |= x
    if on & off:
        return (0, None, None)
    low = sum(b for x, b in real.items() if x & on)
    high = sum(b for x, b in real.items() if not reach[x] & off)
    free = sum(x for x, b in real.items() if b & (high ^ low))

    @cache
    def height(x):
        prior = [y for y in bits(reach[x]) if not reach[y] & x]
        weight = int(any(reach[y] & x for y in bits(reach[x] & free)))
        return weight + max((height(y) for y in prior), default=0)

    widths = Counter()
    while free:
        x = free & -free
        widths[height(x)] += 1
        for b in bits(reach[x] & free):
            if reach[b] & x:
                free ^= b
    height.cache_clear()
    return (
        1 + sum((1 << width) - 1 for width in widths.values()),
        name(low),
        name(high),
    )


def compare(universe, f, h, trees, stats, check_all=False, precomputed=None):
    domains = []
    profiles = []
    for a in h:
        if precomputed is None:
            raw = frozenset.intersection(*(direct(universe, f, a, v) for v in trees))
            parts = [rules(universe, f, a, v) for v in trees]
        else:
            parts = [precomputed[v, a][0] for v in trees]
            raw = frozenset.intersection(*(precomputed[v, a][1] for v in trees))
        generated, info = solve(universe, f, a, parts)
        ensure(raw == generated, ("solution mismatch", universe, f, h, trees, a))
        ensure(
            compressed(universe, f, a, trees)
            == (info["count"], info.get("min"), info.get("max")),
            "compressed graph",
        )
        domains.append(raw)
        profiles.append(info)
        stats["targets"] += 1
        stats[
            "unique" if len(raw) == 1 else ("impossible" if not raw else "variable")
        ] += 1
    result = joint(h, domains, profiles, check_all)
    stats["families"] += 1
    stats["jointly_possible"] += bool(result["joint_count"])
    stats["maxima_clash"] += result.get("joint_max") is False


def partitions(f, extra):
    def extend(units, remainder):
        if not remainder:
            yield units
            return
        leaf = remainder & -remainder
        for i in range(len(units)):
            yield from extend(
                (*units[:i], units[i] | leaf, *units[i + 1 :]), remainder ^ leaf
            )
        yield from extend((*units, leaf), remainder ^ leaf)

    yield from extend(tuple(bits(f)), extra)


def hierarchies(available):
    yield ()
    for idx, e in enumerate(available):
        for h in hierarchies([x for x in available[idx + 1 :] if laminar(x, e)]):
            yield e, *h


def projected_trees(universe, f, h, strict):
    for partition in partitions(f, universe ^ f):
        units = [b for b in partition if b.bit_count() > 1]
        available = [
            sum(subset)
            for i in range(2, len(partition))
            for subset in combinations(partition, i)
            if compatible(f, h, sum(subset), strict)
        ]
        for edges in hierarchies(available):
            yield view(universe, units, edges)


def exhaustive(n, fsize, labels, strict):
    universe, f = allset(n), allset(fsize)
    h = tuple(map(encode, labels))
    old = list(projected_trees(universe, f, h, strict))
    ensure(len(old) == len(set(old)), "duplicate old views")
    pre = {
        (v, a): (rules(universe, f, a, v), direct(universe, f, a, v))
        for v in old
        for a in h
    }
    stats = Counter()
    for trees in combinations_with_replacement(old, 2):
        compare(universe, f, h, trees, stats, True, precomputed=pre)
    return {
        "raw": n,
        "anchors": fsize,
        "targets_list": labels,
        "strict": strict,
        "trees": len(old),
        **stats,
    }


def random_tree(rng, partition):
    pool = list(partition)
    while len(pool) > 2:
        i, j = sorted(rng.sample(range(len(pool)), 2), reverse=True)
        merged = pool.pop(i) | pool.pop(j)
        pool.append(merged)
        yield merged


def synthetic(n, tests, seed):
    rng = Random(seed)
    stats = Counter()
    universe = allset(n)
    menus = {f: list(partitions(f, universe ^ f)) for f in map(allset, range(3, n))}
    for _ in range(tests):
        f = rng.choice(list(menus))
        h = tuple(random_tree(rng, bits(f)))
        group = []
        for _ in range(rng.randint(2, 5)):
            strict = rng.choice((True, False))
            partition = rng.choice(menus[f])
            units = [b for b in partition if b.bit_count() > 1]
            edges = [
                e
                for e in random_tree(rng, partition)
                if rng.random() < 0.8 and compatible(f, h, e, strict)
            ]
            group.append(view(universe, units, edges))
        compare(universe, f, h, group, stats, True)
    return {"raw": n, "seed": seed, **stats}


def example(label, n, fsize, labels, trees):
    universe, f = allset(n), allset(fsize)
    h = tuple(map(encode, labels))
    old = [view(universe, map(encode, u), map(encode, e)) for u, e in trees]
    ensure(
        all(compatible(f, h, e, True) for _, edges in old for e in edges),
        "not strict-compatible",
    )
    result = {}
    domains = []
    for a in h:
        parts = [rules(universe, f, a, v) for v in old]
        solutions, info = solve(universe, f, a, parts, True)
        ensure(
            solutions
            == frozenset.intersection(*(direct(universe, f, a, v) for v in old)),
            "example mismatch",
        )
        ensure(
            compressed(universe, f, a, old)
            == (info["count"], info.get("min"), info.get("max")),
            "compressed graph example",
        )
        info["witnesses"] = [name(x) for x in sorted(solutions)]
        if not solutions:
            info["drop_one_counts"] = [
                len(solve(universe, f, a, parts[:i] + parts[i + 1 :])[0])
                for i in range(len(parts))
            ]
        domains.append(solutions)
        result[name(a)] = info
    return {
        "label": label,
        "records": name(universe),
        "anchors": name(f),
        "trees": [{"units": u, "edges": e} for u, e in trees],
        "targets": result,
        **joint(h, domains, list(result.values()), True),
    }


def main():
    examples = [
        example("opposite_forces", 4, 3, ["ab"], [([], ["ad"]), ([], ["cd"])]),
        example(
            "pairwise_only", 5, 3, ["ab"], [(["ad"], []), ([], ["abe"]), (["ce"], [])]
        ),
        example("forced_unique", 5, 3, ["ab"], [(["ad"], []), ([], ["abe"])]),
        example("crossed_equality", 7, 3, ["ab"], [([], ["abde"]), ([], ["abdf"])]),
        example("rank_with_tie", 7, 3, ["ab"], [([], ["abde"]), ([], ["abdef"])]),
        example("extra_equality", 6, 3, ["ab"], [([], ["de"]), (["ef"], [])]),
        example("disjoint_maxima", 5, 4, ["ab", "cd"], [([], []), ([], [])]),
        example("nested_disjoint", 7, 5, ["ab", "cd", "abcd"], [([], []), ([], [])]),
        example("incompatible_old_trees", 6, 3, ["ab"], [([], ["ade"]), ([], ["adf"])]),
    ]
    summary = {
        "examples": examples,
        "all_pairs": [
            exhaustive(n, f, h, strict)
            for (n, f, h) in [
                (4, 3, ["ab"]),
                (5, 3, ["ab"]),
                (5, 4, ["ab"]),
                (5, 4, ["ab", "cd"]),
                (5, 4, ["ab", "abc"]),
            ]
            for strict in (False, True)
        ],
        "random": [synthetic(n, 3000, 27100 + n) for n in range(4, 8)],
    }
    print(json.dumps(summary, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
