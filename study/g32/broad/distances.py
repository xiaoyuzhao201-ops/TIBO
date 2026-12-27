"""Second count from unweighted edge distances, sharing only the input decoder."""

import argparse
import sys
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from broad import COLS, HOME, E, S, raw_inputs, records, require


def distances(t, leaf):
    start = t.tips[leaf]
    d = [-1] * len(t.parent)
    prev = [-1] * len(t.parent)
    d[start] = 0
    wait = [start]
    for u in wait:
        for v in (*t.children[u], t.parent[u]):
            if v != -1 and d[v] < 0:
                d[v] = d[u] + 1
                prev[v] = u
                wait.append(v)
    return d, prev


def channels(t):
    refs = set(t.tips) - {S, E}
    rows = {}
    for anchor in (set(t.tips) & set(range(36, 68))) | ({E} if E in t.tips else set()):
        d, prev = distances(t, anchor)
        rows[anchor] = {key: d[u] for key, u in t.tips.items()}
        if anchor == S:
            from_s, s_prev = d, prev
        if anchor == E:
            from_e = d
    parts = defaultdict(Counter)
    if E in t.tips:
        for v in refs:
            u = t.tips[v]
            double = from_s[u] - from_e[u] + rows[S][E]
            require(double % 2 == 0, "nonintegral attachment")
            level = double // 2
            while from_s[u] > level + 1:
                u = s_prev[u]
            parts[level][u] += 1
    return refs, rows, [sorted(parts[d].values(), reverse=True) for d in sorted(parts)]


def code(a, b, c):
    if a == b == c:
        return 3
    if a < b == c:
        return 0
    if b < a == c:
        return 1
    if c < a == b:
        return 2
    raise ValueError("violated four-point condition")


def compare(node, original, alternate, all_d, second_focus):
    live = original[0] & alternate[0]
    if node.endswith("92"):
        x, y, near = set(range(44, 68)), set(range(37, 43)), {36}
    else:
        x, y, near = set(range(44, 54)), set(range(54, 68)), set(range(37, 43))
    others = (live - x - y) if all_d else (live & near)
    result = [0] * 16
    if second_focus not in alternate[1]:
        return result
    for a in live & x:
        for b in live & y:

            def sums(data, focus, a=a, b=b):
                rows = data[1]
                u, v, w = (focus, a, b) if node.endswith("92") else (a, b, focus)
                return rows[u][v], rows[u][w], rows[v][w], rows[w], rows[v], rows[u]

            k, j, h, sz, sy, sx = sums(original, S)
            l, m, n, ez, ey, ex = sums(alternate, second_focus)
            for d in others:
                i = code(k + sz[d], j + sy[d], h + sx[d])
                v = code(l + ez[d], m + ey[d], n + ex[d])
                result[4 * i + v] += 1
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path("."))
    parser.add_argument("--kew3", type=Path, required=True)
    parser.add_argument("--kew4", type=Path, required=True)
    a = parser.parse_args()
    path = defaultdict(list)
    for r in records(HOME / "path.tsv.gz"):
        path[r["gene"]].append([int(t) for t in r["branch_sizes"].split(",")])
    matrices = {
        (r["gene"], r["node"], r["comparison"]): [int(r[k]) for k in COLS]
        for r in records(HOME / "transitions.tsv")
    }
    local = {
        (r["gene"], r["scope"]): [
            int(r[x]) for x in ["together", "s_first", "s_second", "unresolved"]
        ]
        for r in records(HOME / "se.tsv")
        if r["scope"] != "all"
    }
    count = 0
    for gene, t, q, bit in raw_inputs(a.root, a.kew3, a.kew4):
        base = channels(t)
        require(base[2] == path.pop(gene), gene)
        second = channels(q) if q else None
        for node in ["i10-n00092", "i10-n00094"]:
            first, second_range = (
                (range(44, 68), range(37, 43))
                if node.endswith("92")
                else (range(44, 54), range(54, 68))
            )
            table = [0] * 4
            d = base[1]
            for x in set(first) & base[0]:
                for y in set(second_range) & base[0]:
                    j = code(d[S][E] + d[x][y], d[S][x] + d[E][y], d[S][y] + d[E][x])
                    table[j] += 1
            require(local.pop((gene, node)) == table, ("direct", gene, node))
            for cmp in ["S_E_all", "S_E_near"] + (["S3_S4_near"] if q else []):
                key = (gene, node, cmp)
                other = cmp == "S3_S4_near"
                got = compare(
                    node,
                    base,
                    second if other else base,
                    cmp == "S_E_all",
                    S if other else E,
                )
                require(got == matrices.pop(key), key)
                count += sum(got)
    require(not local and not matrices and not path, "incomplete second check")
    print("All branch partitions and all matrix cells agree, observations", count)


if __name__ == "__main__":
    main()
