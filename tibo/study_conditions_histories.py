"""Reconcile conditional ties and counts. Do not assign biological probabilities."""

from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256

from .study_conditions_checks import indexed, key
from .validate import loads, require


def eminium(files):
    sample = loads(files.load("g51.records.sample").decode())
    table = sample["table"]
    comparison = indexed(files, "g60.results.comparison", "row")[table["row"]]
    media = indexed(files, "g60.results.media", "image")
    focal = []
    for r in files.read("g60.readings"):
        require(media[r["image"]]["barcode"] == r["barcode"], "G60 image correspondence")
        if r["barcode"] == comparison["barcode"]:
            focal.extend([r["first"], r["second"]])
    require(table["U"] == sample["ena"]["run_accession"]
            and comparison["barcode"] == sample["ena"]["bio_material"]
            and comparison["barcode"] in table["Q"] and comparison["special_collection"] in table["R"]
            and len(focal) == 4 and set(focal) == {comparison["slip"]}
            and comparison["slip"] != comparison["special_collection"], "G51/G60 conflicting readings")
    # Root zero and equal costs, as in G60. One position contributes its entire tie set once.
    actual = Counter()
    group = key("panel layer treatment")
    for r in files.read("g51.results.frontiers"):
        vectors = [tuple(map(int, v.split(","))) for v in r["front0"].split("|")]
        best = min(map(sum, vectors))
        optima = "|".join(f"{a},{b}" for a, b in sorted(vectors) if a + b == best)
        actual[group(r), r["label"], optima] += int(r["placements"])
    expected = Counter()
    for r in files.read("g60.results.histories"):
        for label in ("unknown", "zero", "one"):
            field = "one" if label == "one" else "unknown_or_zero"
            expected[group(r), label, r[field]] += int(r["placements"])
    require(expected == actual, "G51/G60 hypothetical state distributions")


def refinements(files):
    group = key("panel layer representative treatment root cost")
    totals = defaultdict(Counter)
    examples = set()
    for r in files.read("g62.results.examples"):
        require(sha256(r["newick"].encode()).hexdigest() == r["sha256"], "G62 tree witness")
        examples.add(r["id"])
    classes = indexed(files, "g62.results.classes", "id")
    for r in files.read("g62.results.layouts"):
        require(r["reachable"] in classes, "G62 layout class")
        totals[group(r)].update(layout_classes=1, placements=int(r["placements"]))
    ranges = defaultdict(lambda: [set(), set()])
    for r in files.read("g62.results.spectrum"):
        k = group(r)
        score = int(r["score"])
        a, b = map(int, r["cost"].split(":"))
        gains = set()
        for item in r["optima"].split("|"):
            state, g, loss = map(int, item.split(","))
            require(r["root"] in ("free", str(state)) and a*g + b*loss == score, "G62 tie score")
            gains.add(g)
        require(not r["tree"] or r["tree"] in examples, "G62 missing tree witness")
        ranges[k][0].add(score)
        ranges[k][1].update(gains)
        trees, pairs = int(r["trees"]), int(r["pairs"])
        totals[k].update(tree_classes=1, trees=trees, pairs=pairs,
                         one_gain_trees=trees if 1 in gains else 0,
                         one_gain_pairs=pairs if 1 in gains else 0)
    primary = {group(r): r for r in files.read("g62.results.primary")}
    for r in files.read("g62.results.summary"):
        k = group(r)
        scores, gains = ranges.pop(k)
        t = totals.pop(k)
        t.update(min_score=min(scores), max_score=max(scores), min_gain=min(gains), max_gain=max(gains))
        require(all(int(r[name]) == value for name, value in t.items()), "G62 layout/trees/pairs")
        if k[3:] == ("native", "0", "1:1"):
            require(primary.pop(k).items() <= r.items(), "G62 primary restriction")
    require(not totals and not ranges and not primary, "G62 incomplete summary")


def old_trees(files):
    """Regrade from measured sites. Retain U in each denominator and original parity."""
    get = key("policy view scope drop tree")
    sites = defaultdict(list)
    for r in files.read("g63.results.sites"):
        values = tuple(int(r[c]) for c in "ABCU")
        sites[get(r)].append((int(r["position"]), values))
    for r in files.read("g63.results.grades"):
        rows = sites.pop(get(r))
        require(sum(sum(v) for i, v in rows) == int(r["quartets"]), "G63 quartet denominator")
        for parity, count, vote in ((None, "n", "vote"), (0, "n_even", "even"), (1, "n_odd", "odd")):
            group = [v for i, v in rows if parity is None or i % 2 == parity]
            n = len(group)
            require(n == int(r[count]), "G63 measured positions")
            result = "missing" if not n else "mixed"
            if n >= 2:
                for j, direction in enumerate("ABC"):
                    weights = [Fraction(v[j], sum(v)) for v in group]
                    if 2 * (sum(weights) - max(weights)) > n - 1:
                        result = direction
            require(result == r[vote], "G63 robust vote")
    require(not sites, "G63 ungraded sites")
