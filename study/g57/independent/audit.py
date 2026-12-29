"""G57. Re-solve G54 inputs, compare geometric sets, and score all G42 controls."""

import argparse
from collections import Counter, defaultdict
from math import prod
from pathlib import Path

from study.g40.constraints.history import check, read, sign, verified
from study.g40.constraints.storage import Tables, destination, digest
from study.g42.independent.compare import fixed, parse
from study.g42.independent.positions import TREATMENTS, labels
from study.g42.independent.scores import COSTS, ROOTS, solve
from study.g51.independent.audit import encode
from study.g51.independent.replay import graph, newick
from tibo.study_removal_focus import induced

from .geometry import recover

HERE = Path(__file__).resolve().parent
PRIMARY = ("native", "0", "1:1")
COLUMNS = "layer representative mode treatment root cost score optima placements"
INDEX = "layer anchor hard_feasible root_feasible policy representative placements"


def common(left, right):
    check(left.keys() == right.keys(), "different block set")
    return prod(len(set(left[b]).intersection(right[b])) for b in left)


def compare(study, classes):
    source = study / "g57/positions"
    verified(
        source, "domains.tsv.gz", "clades.tsv.gz", "index.tsv.gz", "regions.tsv.gz"
    )
    main = defaultdict(lambda: defaultdict(dict))
    sizes = {}
    clades = defaultdict(dict)
    for r in read(source / "domains.tsv.gz"):
        key = r["layer"], r["representative"]
        row = main[key][r["part"]]
        check(r["block"] not in row, "duplicate position")
        row[r["block"]] = r["owners"].split(",")
    for r in read(source / "regions.tsv.gz"):
        sizes[r["layer"], r["representative"], r["part"]] = int(r["placements"])
    for r in read(source / "clades.tsv.gz"):
        key = r["layer"], r["representative"]
        units = set(r["units"].split(","))
        name = sign("a29-", units)
        check(name not in clades[key], "repeated group")
        clades[key][name] = units
    intersections = []
    for family in classes:
        key = family.shape.layer, family.representative
        candidates = main.pop(key)
        groups = clades.pop(key)
        check(
            induced(max(groups.values(), key=len), groups) == family.unique,
            "unique projections",
        )
        for i, x in enumerate(family.regions):
            for y in family.regions[i + 1 :]:
                check(not common(x.choices, y.choices), "overlapping location classes")
        used = Counter()
        for j, other in candidates.items():
            check(prod(map(len, other.values())) == sizes[*key, j], "main cardinality")
            check(
                all(not common(other, v) for k, v in candidates.items() if k < j),
                "overlapping reference",
            )
            total = 0
            for i, x in enumerate(family.regions):
                shared = common(other, x.choices)
                if shared:
                    intersections.append((*key, i, j, shared))
                    used[i] += shared
                    total += shared
            check(total == sizes.pop((*key, j)), "unmatched main assignments")
        check(
            all(used[i] == x.total for i, x in enumerate(family.regions)),
            "unmatched assignments",
        )
    check(not main and not sizes and not clades, "unmatched G57 classes")
    return intersections


def positions(study, files, classes, index):
    files.table("index.tsv.gz", INDEX, index)
    check(
        files.manifest[0][2] == digest(study / "g57/positions/index.tsv.gz"),
        "anchor mismatch",
    )
    files.table(
        "overlaps.tsv",
        "layer representative local_part other_part overlap",
        compare(study, classes),
    )
    stats, layouts, unique = [], [], []
    for f in classes:
        prefix = f.shape.layer, f.representative
        stats.append(
            (
                *prefix,
                ",".join(f.stages),
                f.joint,
                f.tried,
                len(f.regions),
                f.shape.total,
                f.total,
                len(f.unique) - 363,
            )
        )
        for i, s in enumerate(f.regions):
            layouts.extend(
                (*prefix, i, b, ",".join(options))
                for b, options in sorted(s.choices.items())
            )
        tree = newick(f.unique)
        check(parse(tree) == f.unique, "unique Newick")
        unique.append((*prefix, tree))
    files.table(
        "classes.tsv",
        "layer representative coupled_nodes linked_choices patterns legal independent placements proper_clades",
        stats,
    )
    files.table("domains.tsv.gz", "layer representative part block owners", layouts)
    files.table("unique.tsv.gz", "layer representative newick", unique)


def histories(classes, obs, treatment, witnesses, trees, fixed_cache):
    output = []
    for family in classes:
        prefix = family.shape.layer, family.representative
        if not obs:
            continue
        topology = tuple(sorted(family.unique.items()))
        for a, b in COSTS:
            cost = f"{a}:{b}"
            code = topology, treatment, cost
            if code not in fixed_cache:
                fixed_cache[code] = fixed(family.unique, obs, cost)
            for root, answer in fixed_cache[code].items():
                output.append((*prefix, "unique", treatment, root, cost, *answer, 1))
        histogram = Counter()
        first = {}
        for i, s in enumerate(family.regions):
            values, layout, _, _ = solve(s, obs)
            histogram.update(values)
            for k, assignment in layout.items():
                first.setdefault(k, (i, assignment))
        for root in ROOTS:
            for a, b in COSTS:
                check(
                    sum(n for k, n in histogram.items() if k[:2] == (root, f"{a}:{b}"))
                    == family.total,
                    "different number of placements",
                )
        for k, n in sorted(histogram.items()):
            row = (*prefix, "complete", treatment, *k, n)
            output.append(row)
            i, assignment = first[k]
            region = family.regions[i]
            family.shape.check_assignment(assignment)
            witnesses.append(
                (*prefix, treatment, *k, i, encode(region.choices, assignment))
            )
            if (treatment, *k[:2]) == PRIMARY:
                parent = graph(region, assignment)
                text = newick(parent)
                check(parse(text) == parent, "complete Newick")
                result = fixed(parent, obs, "1:1")["0"]
                check(result == (str(k[2]), k[3]), "primary replay")
                trees.append((*prefix, *k[2:], i, text))
    return output


def controls(study, rows):
    observed = Counter(tuple(map(str, r)) for r in rows if not r[1])
    original = Counter()
    for file, mode in (("spectrum", "complete"), ("controls", "unique")):
        for r in read(study / ("g42/results/" + file + ".tsv.gz")):
            if r["panel"] != "g40":
                continue
            if mode == "complete":
                answer = r["score"], r["optima"], r["placements"]
            else:
                answer = r["unique_score"], r["unique_optima"], "1"
            original[
                r["layer"], "", mode, r["treatment"], r["root"], r["cost"], *answer
            ] += 1
    check(
        observed == original,
        ("G42 zero-removal mismatch", len(observed), len(original)),
    )
    print("G42 reference rows", len(observed), flush=True)


def run(study, chen, out):
    destination(out)
    files = Tables(HERE, out)
    classes, index = [], []
    for layer, rows, types in recover(study):
        classes.extend(types)
        index.extend(rows)
    positions(study, files, classes, index)
    if chen is None:
        return
    observations = labels(study, chen)
    witnesses, trees, full, cache = [], [], [], {}
    for t in TREATMENTS:
        values = histories(classes, observations[t], t, witnesses, trees, cache)
        full.extend(values)
        if t == PRIMARY[0]:
            rows = [r for r in values if r[3:6] == PRIMARY]
            files.table("primary.tsv", COLUMNS, rows)
            files.table(
                "trees.tsv.gz", "layer representative score optima part newick", trees
            )
        print(t, len(values), "rows", flush=True)
    controls(study, full)
    files.table("full.tsv.gz", COLUMNS, full)
    files.table(
        "witnesses.tsv.gz",
        "layer representative treatment root cost score optima part layout",
        witnesses,
    )
    files.table("manifest.tsv", "file rows sha256", files.manifest.copy())


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--study", type=Path, default=HERE.parents[1])
    p.add_argument("--out", type=Path)
    p.add_argument("--chen", type=Path)
    a = p.parse_args()
    run(a.study, a.chen, a.out)
