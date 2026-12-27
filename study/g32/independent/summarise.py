"""Exact rational weights and fixed-reference sensitivity in G32."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations


def summary(fixed, questions, directions, matrix, tsv):
    q1, q2 = questions
    check = {}
    bygene = defaultdict(dict)
    for gene, n, node, x, y, z, s, e in fixed:
        group = (node, (x, y, z))
        if n in bygene[group]:
            raise ValueError("duplicate substitution")
        bygene[group][n] = (s, e)
        if n in check and check[n] != gene:
            raise ValueError("locus identifier")
        check[n] = gene

    records = []
    alt = []

    def counts(pairs):
        row = Counter(s + "_" + e for s, e in pairs)
        return tuple(row[name] for name in matrix)

    def metrics(node, scope, ref, groups, leave_one=True):
        for half in ("all", "odd", "even") if leave_one else ("all",):
            rows = [v for n, v in groups.items() if half == "all" or n % 2 == int(half == "odd")]
            for pos, focus in enumerate(("S", "E")):
                d = [Counter(p[pos] for p in obs) for obs in rows]
                a = []
                for direction in directions:
                    fractions = [F(c[direction], sum(c.values())) for c in d]
                    average = sum(fractions, F()) / len(d) if d else ""
                    if leave_one and len(d) >= 2:
                        worst = (sum(fractions, F()) - max(fractions)) / (len(d) - 1)
                    else:
                        worst = ""
                    a.append((average, worst))
                if not leave_one:
                    vote = "not_applicable"
                elif len(d) < 2:
                    vote = "single" if d else "absent"
                else:
                    wins = [
                        name for name, (avg, minimum) in zip(directions, a) if name != "U" and minimum > F(1, 2)
                    ]
                    if len(wins) > 1:
                        raise ValueError("conflicting strict majorities")
                    vote = wins[0] if wins else "undecided"
                records.append(
                    (
                        node,
                        scope,
                        ref,
                        half,
                        focus,
                        len(d),
                        sum(sum(c.values()) for c in d),
                        vote,
                        *(a[i][0] for i in range(4)),
                        *(a[i][1] for i in range(3)),
                    )
                )

    for node in questions:
        whole = defaultdict(list)
        triples = {}
        species = []
        for (q, x), table in sorted(bygene.items()):
            if q != node:
                continue
            species.append(table[0])
            subset = {k: [v] for k, v in table.items() if k}
            metrics(node, "fixed", ",".join(map(str, x)), subset)
            triples[x] = [v[0] for v in subset.values()]
            for n, xs in subset.items():
                whole[n].extend(xs)
        if len(whole) != 66 or len(triples) != (30 if node == q1 else 72):
            raise ValueError("coverage")
        metrics(node, "gene", "", whole)
        metrics(node, "triple", "", {i: v for i, v in enumerate(triples.values()) if v}, False)
        metrics(node, "pooled", "", {0: [x for row in whole.values() for x in row]}, False)
        metrics(node, "species", "", {0: species}, False)

    for node, scope, choices, expected in (
        (q1, "shared35", [(55, 37, 36), (55, 38, 36), (55, 41, 36)], 35),
        (q2, "shared56", [(47, 55, 38), (52, 55, 38)], 56),
    ):
        subset = set.intersection(*(set(bygene[node, x]) for x in choices)) - {0}
        if len(subset) != expected:
            raise ValueError(scope)
        for x in choices:
            ref = ",".join(map(str, x))
            rows = {n: [bygene[node, x][n]] for n in sorted(subset)}
            metrics(node, scope, ref, rows)
            alt.append((node, scope, "focal", ref, "S", "E", len(subset), *counts(v[0] for v in rows.values())))
        for a, b in combinations(choices, 2):
            for i, focus in enumerate(("S", "E")):
                pairs = [(bygene[node, a][n][i], bygene[node, b][n][i]) for n in sorted(subset)]
                alt.append(
                    (
                        node,
                        scope,
                        "reference",
                        focus,
                        ",".join(map(str, a)),
                        ",".join(map(str, b)),
                        len(subset),
                        *counts(pairs),
                    )
                )

    return {
        "weights.tsv": tsv(
            "node scope reference half focus units observations vote AB AC AD U min_AB min_AC min_AD", records
        ),
        "contrasts.tsv": tsv(["node", "scope", "variable", "fixed", "before", "after", "n", *matrix], alt),
    }
