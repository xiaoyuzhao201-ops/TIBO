"""G43. Enumerate all five-leaf unrooted trees by their compatible two-leaf splits."""

from itertools import combinations, product

from .quartet_rows import direction
from .systematics import ensure

ALPHABET = "ABCU"
LABELS = "LReCD"
QUERIES = ("eLCD", "eRCD", "LReC", "LReD", "LRCD")
PAIRS = tuple("".join(s) for s in combinations(LABELS, 2))
TRIPLES = tuple("".join(s) for s in product(ALPHABET, repeat=3))


def induced(cherries, query):
    choices = ((query[0] + p, code) for p, code in zip(query[1:], "ABC", strict=True))
    resolved = {
        code
        for pair, code in choices
        for edge in cherries
        if set(edge) in (set(pair), set(query) - set(pair))
    }
    ensure(len(resolved) < 2, "incompatible five-leaf topology")
    return next(iter(resolved)) if resolved else "U"


def theory():
    # Each nontrivial edge cuts off exactly two of five leaves. Compatible
    # distinct sides of size two must be disjoint; there can be at most two.
    shapes = (
        [()]
        + [(x,) for x in PAIRS]
        + [(x, y) for x, y in combinations(PAIRS, 2) if set(x).isdisjoint(y)]
    )
    result = {}
    for edges in shapes:
        word = "".join(induced(edges, q) for q in QUERIES)
        ensure(word not in result, "quartet pattern not injective")
        result[word] = {
            "pattern": word,
            "edges": len(edges),
            "pairs": ",".join(edges),
            "base": word[-1],
            "same_O_counter": int(word[0] in "BC" and word[0] == word[1]),
            "I_counter": int(word[2] in "BC"),
        }
        if word[2] in "BC" and word[-1] in "AU":
            ensure(word[0] not in "BC" and word[1] not in "BC", "unexpected compatible counter")
    ensure(len(result) == 26 and len({p[:3] for p in result}) == 23, "theory cardinality")
    return dict(sorted(result.items()))


THEORY = theory()


def check_witness(pattern, tips, distances):
    ensure(
        pattern in THEORY
        and len(tips) == len(set(tips)) == 5
        and len(distances) == 10
        and min(distances) > 0,
        "bad five-leaf example",
    )
    metric = {k: {} for k in LABELS}
    for (x, y), v in zip(PAIRS, distances, strict=True):
        metric[x][y] = metric[y][x] = v
    actual = "".join(ALPHABET[direction(metric, *q)] for q in QUERIES)
    ensure(pattern == actual, "wrong five-leaf witness")
