"""Compare direct unordered binary folds with both compressed recursions."""

import sys
from collections import Counter
from functools import cache
from itertools import combinations_with_replacement, product
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import parsimony as p


def special(index):
    w = [()] * 8
    w[index] = ((int(index in (2, 3)), 1 << int(index == 3)),)
    return tuple(w)


# A matched singleton always allows a direct mutation when the parent is
# opposite. The other symbols specify a forced opposite parent, a neutral
# terminal tied at both parents or a neutral terminal needing one state.
ATOMS = (
    p.atom(0),
    p.atom(1),
    special(2),
    special(3),
    special(4),
    special(5),
    p.atom("?"),
)


@cache
def direct(c):
    if sum(c) == 1:
        return ATOMS[c.index(1)]
    out = [()] * 8
    for a in product(*(range(x + 1) for x in c)):
        if not any(a):
            continue
        b = tuple(x - y for x, y in zip(c, a, strict=True))
        if a > b:
            continue
        w = p.binary(direct(a), direct(b))
        out = [p.merge(row, t) for row, t in zip(out, w, strict=True)]
    return tuple(out)


def main():
    checked = 0
    for n in range(2, 9):
        for indexes in combinations_with_replacement(range(7), n):
            q = Counter(indexes)
            profiles = [ATOMS[i] for i in indexes]
            ref = direct(tuple(q[i] for i in range(7)))
            fast = p.balanced(profiles)
            other = p.counted(profiles)
            if not fast == other == ref:
                raise AssertionError((indexes, ref, fast, other))
            checked += 1
    print(checked, "abstract multisets")


if __name__ == "__main__":
    main()
