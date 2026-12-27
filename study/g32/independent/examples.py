"""Exhaustive synthetic test for four- through six-leaf multifurcating Newicks."""

import sys
from functools import cache
from itertools import combinations, permutations, product
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from recount import check, direction, mask, project


def partitions(items):
    if not items:
        yield ()
        return
    for groups in partitions(items[1:]):
        yield ((items[0],), *groups)
        for i, g in enumerate(groups):
            yield groups[:i] + ((items[0], *g),) + groups[i + 1 :]


@cache
def shapes(items):
    if len(items) == 1:
        return items
    return tuple(t for p in partitions(items) if len(p) > 1 for t in product(*(shapes(g) for g in p)))


def newick(t):
    if isinstance(t, int):
        return f"tip_key{t}:1e-5"
    return "(" + ",".join(map(newick, t)) + ")0:0"


def prune(t, tips):
    if isinstance(t, int):
        return t if t in tips else None
    kids = tuple(u for c in t if (u := prune(c, tips)) is not None)
    if not kids:
        return None
    if len(kids) == 1:
        return kids[0]
    return kids


def cherry(t):
    if isinstance(t, int):
        return None
    if len(t) == 2 and all(isinstance(x, int) for x in t):
        return frozenset(t)
    for c in t:
        if a := cherry(c):
            return a
    return None


def main():
    examples = quartets = states = 0
    for n, expected in ((4, 26), (5, 236), (6, 2752)):
        tips = tuple(range(n))
        mapping = {f"key{i}": i for i in tips}
        trees = shapes(tips)
        check(len(trees) == expected, "shape count")
        for t in trees:
            examples += 1
            text = "(" + newick(t) + ",ignored:0);"
            covered, splits = project(text, mapping)
            check(covered == mask(tips), "terminal projection")
            for q in combinations(tips, 4):
                quartets += 1
                group = cherry(prune(t, q))
                for order in permutations(q):
                    if group:
                        expected = next(
                            x
                            for x, u in zip(("AB", "AC", "AD"), order[1:])
                            if (u in group) == (order[0] in group)
                        )
                    else:
                        expected = "U"
                    check(direction(splits, *order) == expected, "quartet")
                    states += 1
    print("trees", examples, "quartets", quartets, "ordered tests", states)


if __name__ == "__main__":
    main()
