"""Reconcile aggregate G42 reports, then subtract only the nested labeled placement sets."""

from collections import defaultdict
from fractions import Fraction
from itertools import product
from operator import itemgetter

from .character import RATES, ROOTS, compact
from .placement_input import VERSION
from .placement_results import PRIMARY, TREATMENTS, bound, field, witness
from .study_followup_decisions import agrees, index
from .validate import loads, require

TAG = ("panel", "layer", "policy")
PARAMETERS = ("treatment", "root", "cost")
SCOPE = (*TAG, *PARAMETERS)
OUTCOME = (*SCOPE, "score", "optima")
QUERY = tuple(product(TREATMENTS, ROOTS, RATES))


def vectors(value, root, cost, key):
    data = tuple(tuple(map(int, v.split(","))) for v in value.split("|"))
    a, b = RATES[key]
    require(bool(data) and data == tuple(sorted(set(data))), "invalid set of optimal directions")
    for state, x, y in data:
        require(
            state in (0, 1)
            and root in ("free", str(state))
            and min(x, y) >= 0
            and a * x + b * y == cost,
            "incorrect root or cost in a reported tie",
        )
    return cost, data


def coverage(files, spaces):
    counts = index(files, "g42.results.coverage", *TAG, "treatment")
    effort = index(files, "g42.results.effort", *TAG, "treatment", "cost")
    alt = index(files, "g42.independent.contexts", *TAG, "treatment")
    old = index(files, "g29.results.observations", "view", "field", "scope")
    for tag, space in spaces.items():
        for t in TREATMENTS:
            key = (*tag, t)
            r = counts.pop(key)
            q = alt.pop(key)
            agrees(r, units=362, known=q["observed"], state1=q["positives"], observed="observed")
            require(
                q["status"] == "measured" and 0 < int(q["positives"]) < int(q["observed"]) <= 362,
                "treatment observations do not support both codes",
            )
            if t not in ("masked", "one"):
                baseline = old["g28_" + tag[1], *field(t)]
                agrees(
                    baseline,
                    observed=q["observed"],
                    conflicts="",
                    evidence="observed",
                    counts=str(int(q["observed"]) - int(q["positives"])) + "," + q["positives"],
                )
            for cost in RATES:
                event = effort.pop((*key, cost))
                agrees(
                    event,
                    observable_placements=q["measured_combinations"],
                    neutral_factor=q["unknown_multiplier"],
                )
                require(
                    int(event["observable_placements"]) * int(event["neutral_factor"])
                    == space.count,
                    "incorrect factorization of placements",
                )
    require(not counts and not alt and not effort, "unmatched G42 coverage")


def selections(encoded, sep, space):
    pairs = [v.split(sep) for v in encoded.split(",")]
    values = dict(pairs)
    require(
        len(pairs) == len(values)
        and values.keys() == space.options.keys()
        and all(x in space.options[k] for k, x in pairs),
        "incomplete or impossible G42 witness",
    )
    return values


def histograms(files, spaces):
    source = index(files, "g42.independent.full", *OUTCOME)
    primary = index(files, "g42.independent.spectrum", *TAG, "score", "optima")
    enum = index(files, "g42.independent.enumeration", *TAG, "score", "optima")
    examples = index(files, "g42.independent.examples", *OUTCOME)
    layouts = index(files, "g42.independent.layouts", "layout")
    witnesses = index(files, "g42.results.witnesses", "id")
    used = set()
    verified = set()
    hist = defaultdict(dict)
    for row in files.read("g42.results.spectrum"):
        key = itemgetter(*OUTCOME)(row)
        tag = key[:3]
        scope = key[:-2]
        treatment, root, cost = scope[3:]
        space = spaces[tag]
        n = int(row["placements"])
        pair = vectors(row["optima"], root, int(row["score"]), cost)
        require(
            n > 0 and Fraction(row["fraction"]) == Fraction(n, space.count),
            "incorrect G42 proportion",
        )
        require(pair not in hist[scope], "repeated spectrum bin")
        hist[scope][pair] = n
        agrees(source.pop(key), placements=n)
        if (treatment, root, cost) == PRIMARY:
            short = (*tag, *key[-2:])
            agrees(primary.pop(short), placements=n)
            if tag[1] == "strict":
                record = enum.pop(short)
                agrees(record, placements=n)
                require(
                    int(record["measured_combinations"]) * int(record["unknown_multiplier"]) == n,
                    "strict enumeration count",
                )
        original = examples.pop(key)["layout"]
        if (tag, original) not in used:
            selections(layouts[original]["positions"], "=", space)
            used.add((tag, original))
        identifier = row["witness"]
        if (tag, identifier) not in verified:
            entry = witnesses[identifier]
            choice = selections(entry["owners"], "/", space)
            require(
                witness(space, choice) == (identifier, entry),
                "changed layout tree or node identity",
            )
            verified.add((tag, identifier))
    require(
        not any((source, primary, enum, examples))
        and {k for _, k in used} == layouts.keys()
        and {k for _, k in verified} == witnesses.keys(),
        "unmatched G42 comparisons",
    )
    require(set(hist) == {(*tag, *q) for tag in spaces for q in QUERY}, "missing G42 model")
    require(
        all(sum(v.values()) == spaces[k[:3]].count for k, v in hist.items()),
        "lost labeled placements",
    )
    return hist


def limits(files, spaces, hist):
    previous = index(files, "g29.results.exact", "view", "field", "scope", "root", "cost")
    controls = index(files, "g42.results.controls", *SCOPE)
    primary = []
    reached = set()
    profiles = defaultdict(set)
    for row in files.read("g42.results.limits"):
        scope = itemgetter(*SCOPE)(row)
        panel, layer, rule, t, root, cost = scope
        record = controls.pop(scope)
        base = vectors(record["g29_optima"], root, int(record["g29_score"]), cost)
        unique = vectors(record["unique_optima"], root, int(record["unique_score"]), cost)
        if t not in ("masked", "one"):
            k = ("g28_" + layer, *field(t), root, cost)
            agrees(previous[k], score=base[0], optima=compact(base[1]))
            reached.add(k)
        status = bound(hist[scope], base, unique)
        agrees(row, **status)
        n = spaces[scope[:3]].count
        profiles[layer, t, root, cost].add(
            tuple(sorted((k, Fraction(v, n)) for k, v in hist[scope].items()))
        )
        if panel == "g40" and (t, root, cost) == PRIMARY:
            primary.append(dict(zip(SCOPE, scope, strict=True), **status))
    require(len(reached) == 108 and not controls, "G42 control scope")
    meta = loads(files.load("g42.results.summary").decode())
    different = []
    for r in files.read("g42.results.comparison"):
        k = itemgetter("layer", *PARAMETERS)(r)
        count = len(profiles.pop(k))
        agrees(r, distributions=count)
        if count > 1:
            different.append(dict(r, distributions=count))
    require(
        not profiles
        and meta
        == dict(
            version=VERSION,
            known_G29_controls=len(reached),
            rows={
                k: sum(1 for _ in files.read("g42.results." + k))
                for k in (
                    "comparison",
                    "controls",
                    "coverage",
                    "effort",
                    "limits",
                    "spectrum",
                    "witnesses",
                )
            },
            primary=primary,
            by_treatment=different,
        ),
        "changed G42 summary",
    )


def subtract(spaces, hist, out):
    """For a fixed labeled placement the optimum is independent of which domain contains it."""
    for zone in out["regions"]:
        layer, rule = zone["layer"], zone["policy"]
        start = dict(layer=layer, policy=rule, level=zone["level"])
        outer = (zone["outer"], layer, rule)
        inner = (zone["inner"], layer, rule)
        total = zone["placements"]
        for query in QUERY:
            top = hist[*outer, *query]
            below = hist[*inner, *query] if zone["inner"] else {}
            require(below.keys() <= top.keys(), "missing bin in superset")
            params = dict(start, **dict(zip(PARAMETERS, query, strict=True)))
            residual = {k: n - below.get(k, 0) for k, n in top.items()}
            require(
                min(residual.values()) >= 0 and sum(residual.values()) == total,
                "invalid difference histogram",
            )
            equal = True
            kept = {}
            for k, n in sorted(residual.items()):
                equal &= n * spaces[outer].count == top[k] * total
                if n:
                    kept[k] = n
                    out["distribution"].append(
                        dict(
                            params,
                            score=k[0],
                            optima=compact(k[1]),
                            outer=top[k],
                            inner=below.get(k, 0),
                            placements=n,
                            fraction=str(Fraction(n, total)),
                        )
                    )
            status = bound(kept, (-1, ()), (-1, ()))
            out["comparison"].append(
                dict(
                    params,
                    placements=total,
                    proportional=int(equal),
                    **{
                        k: status[k]
                        for k in (
                            "classes",
                            "min_cost",
                            "max_cost",
                            "all_vectors",
                            "common_vectors",
                            "one_gain",
                        )
                    },
                )
            )


def scores(files, spaces, out):
    coverage(files, spaces)
    hist = histograms(files, spaces)
    limits(files, spaces, hist)
    subtract(spaces, hist, out)
