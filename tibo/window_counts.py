"""The G31 observation windows on previously published angiosperm tree estimates.

M matches the G27 visible-tip intersection. S restores all usable registered
tips on M's loci. N uses every usable locus on one panel. E is N minus S.
"""

import json
from collections import Counter, defaultdict
from fractions import Fraction
from math import isclose, lcm, prod

from . import ROOT
from .challenge import CELL, read_transcript
from .exterior import split_exterior
from .registry import verify_files
from .systematics import check_file, ensure, rows

HOME = ROOT / "study/g31"
VERSION = "g20261227.31"
G27 = ROOT / "study/g27/g25"
INPUTS = G27 / "inputs"
RESULTS = HOME / "results"
WINDOWS = ("M", "S", "N", "E")
SIDES = ("left", "right")
DIRECTIONS = ("xz", "xy", "yz", "unresolved")
RELEVANT = ("base", "a", "b")
ZONES = (*RELEVANT, "common", "fresh_a", "fresh_b")
GROUPS = ("shared", "separate", "left", "right", "neither")
PAIRS = {"same_unit": (8124, 4541), "literal_runs": (7273, 1975)}
VOTES = (*DIRECTIONS[:3], "mixed", "single", "missing")


class Scope:
    def __init__(self):
        verify_files(
            INPUTS, ("comparisons.tsv.gz", "matching.tsv.gz", "matrix.tsv.gz", "contexts.tsv.gz")
        )
        self.tests = {}
        self.by_policy = defaultdict(list)
        self.sizes = {}
        for r in rows(INPUTS / "comparisons.tsv.gz"):
            if r["peer"] != "nuclear":
                continue
            k, policy = r["test"], r["policy"]
            sizes = tuple(int(r[c]) for c in ("x", "z", "y", "d"))
            ensure(
                k not in self.tests
                and min(sizes) >= 0
                and min(sizes[:3]) >= 1
                and sum(sizes) <= int(r["n"]) == PAIRS[policy][0],
                "invalid problem",
            )
            self.tests[k] = r
            self.sizes[k] = sizes
            self.by_policy[policy].append(k)
        ensure(
            {k: len(t) for k, t in self.by_policy.items()} == {k: t[1] for k, t in PAIRS.items()},
            "missing problems",
        )
        self.cases = [r for r in rows(INPUTS / "contexts.tsv.gz") if r["peer"] == "nuclear"]
        ensure(
            len(self.cases) == 2614 and set(self.tests) == {r[c] for r in self.cases for c in ZONES},
            "incomplete cases",
        )
        for r in self.cases:
            ensure(
                all(
                    self.tests[r[f]]["policy"] == r["policy"]
                    and self.sizes[r[f]][:3] == self.sizes[r["base"]][:3]
                    for f in ZONES
                ),
                "unequal case partition",
            )


class Tapes:
    """Index one M and two N streams in their published locus-major order."""

    def __init__(self, scope, paired, native):
        first = json.loads((G27.parent / "transcripts.json").read_text())["g25"]["new"]
        ensure(
            check_file(paired / "trials.json") == first, "use the g25 folder in the published G27 tape"
        )
        info = {
            r["panel"]: r["gzip_sha256"]
            for r in map(json.loads, (ROOT / "study/topologies/sources.jsonl").read_text().splitlines())
        }
        self.index = {}
        self.order = None
        self.digests = []
        expected = {(p, s) for p in PAIRS for s in ("pair", *SIDES)}
        for is_pair, base in ((True, paired), (False, native)):
            meta = json.loads((base / "trials.json").read_text())
            ensure(
                meta["inputs"] == check_file(INPUTS / "manifest.json")
                and all(meta["panels"][s] == info[s] for s in ("loci", "z24-loci")),
                "different tree inputs",
            )
            if not is_pair:
                ensure(set(meta["panels"]) == {"loci", "z24-loci"}, "unregistered panels")
            for t in meta["trials"]:
                if is_pair and t["peer"] != "nuclear":
                    continue
                p, s = t["policy"], t["side"]
                ensure(
                    t["peer"] == "nuclear"
                    and t["profile"] == "main"
                    and (p, s) in expected
                    and is_pair == (s == "pair")
                    and t["tests"] == scope.by_policy[p]
                    and t["file"] == f"nuclear-{p}-main-{s}.bin.gz",
                    "trial identity",
                )
                expected.remove((p, s))
                data = read_transcript(base, t)
                sides = SIDES if is_pair else (s,)
                stride = len(t["tests"]) * len(sides) * CELL.size
                order = tuple(t["loci"])
                if self.order is None:
                    self.order = order
                ensure(
                    order == self.order
                    and len(set(order)) == len(order) == 353
                    and len(data) == len(order) * stride,
                    "unequal locus streams",
                )
                for k, test in enumerate(t["tests"]):
                    for j, side in enumerate(sides):
                        self.index[test, side, is_pair] = (
                            data,
                            (k * len(sides) + j) * CELL.size,
                            stride,
                        )
                self.digests.append({field: t[field] for field in ("file", "bytes", "sha256")})
        ensure(not expected and len(self.index) == len(scope.tests) * 4, "incomplete streams")

    def cells(self, test, side, paired):
        data, offset, stride = self.index[test, side, paired]
        return [CELL.unpack_from(data, j) for j in range(offset, len(data), stride)]

    def partition(self, scope):
        # Only a single D membership changes between rows in the same context.
        # Verify disjoint differences on the raw M and N integers. For S and E
        # the available locus sets can differ by region.
        groups = sorted({tuple(row[f] for f in (*RELEVANT, "common")) for row in scope.cases})
        for tests in groups:
            for paired in (False, True):
                for side in SIDES:
                    for quartet in zip(*(self.cells(t, side, paired) for t in tests), strict=True):
                        split_exterior(*quartet)
        return len(groups)


def coverage(m, k, z):
    if m:
        ensure(k and z, "not a subset")
        return "shared"
    if k:
        return "separate" if z else "left"
    return "right" if z else "neither"


def decimal(value):
    return format(float(value), ".17g")


def exact(entries):
    """Ordinal and four directional counts. All voting, including ties, uses integers."""
    n = len(entries)
    denoms = [sum(t) for _, t in entries]
    ensure(
        all(
            len(v) == 4 and min(v) >= 0 and total > 0
            for (_, v), total in zip(entries, denoms, strict=True)
        ),
        "invalid measured locus",
    )
    common = lcm(*denoms)
    scaled = [
        (i, tuple(x * (common // d) for x in t)) for (i, t), d in zip(entries, denoms, strict=True)
    ]

    def classify(values):
        num = len(values)
        if num < 2:
            return "single" if num else "missing"
        for c, key in enumerate(DIRECTIONS[:3]):
            nums = [v[c] for _, v in values]
            if 2 * (sum(nums) - max(nums)) > common * (num - 1):
                return key
        return "mixed"

    answer = {"usable": n, "vote": classify(scaled)}
    for b in (0, 1):
        half = [(i, v) for i, v in scaled if i % 2 == b]
        answer[f"half{b}"] = classify(half)
        answer[f"n{b}"] = len(half)
    means = {}
    minima = {}
    for j, name in enumerate(DIRECTIONS):
        values = [v[j] for _, v in scaled]
        total = sum(values)
        answer["count_" + name] = sum(c[j] for _, c in entries)
        if n:
            means[name] = Fraction(total, common * n)
        answer[name] = decimal(means[name]) if n else ""
        if j < 3:
            if n > 1:
                peak = max(values)
                minima[name] = Fraction(total - peak, common * (n - 1))
            answer["min_" + name] = decimal(minima[name]) if n > 1 else ""
    return answer, means, minima


def side_profiles(series, mask):
    """Produce exact effects and retain the original ordinals in both halves."""
    prof = {}
    means = {}
    bounds = {}
    for w in WINDOWS:
        cells = series[w == "M"]
        entries = [
            (i, row[4:])
            for i, row in enumerate(cells)
            if (w in ("M", "N") or mask[i] == (w == "S")) and sum(row[4:])
        ]
        prof[w], means[w], bounds[w] = exact(entries)
    n = {w: t["usable"] for w, t in prof.items()}
    ensure(n["M"] == n["S"] == sum(mask) and n["S"] + n["E"] == n["N"], "wrong support")
    effects = {}
    for c in DIRECTIONS:
        ensure(
            n["N"] * means["N"].get(c, 0) == sum(n[w] * means[w].get(c, 0) for w in ("S", "E")),
            "weighted mixture",
        )
        for x, y in ("MS", "SN", "MN"):
            effects[x + y + "_" + c] = decimal(means[y][c] - means[x][c]) if n[x] and n[y] else ""
    return prof, effects, means, bounds


def observed(tapes, scope, test):
    series = {s: {b: tapes.cells(test, s, b) for b in (False, True)} for s in SIDES}
    sizes = scope.sizes[test]
    classes = []
    for m1, m2, k, z in zip(
        series["left"][True],
        series["right"][True],
        series["left"][False],
        series["right"][False],
        strict=True,
    ):
        ensure(m1[:4] == m2[:4], "different joint denominators")
        for m, n in ((m1, k), (m2, z)):
            ensure(
                sum(m[4:]) == prod(m[:4])
                and sum(n[4:]) == prod(n[:4])
                and all(a <= b for a, b in zip(m, n, strict=True))
                and all(x <= y for x, y in zip(n[:4], sizes, strict=True)),
                "invalid native expansion",
            )
        classes.append(coverage(prod(m1[:4]), prod(k[:4]), prod(z[:4])))
    return series, classes


def measure(tapes, scope, progress=False):
    current = []
    cover = []
    effects = []
    for i, (key, r) in enumerate(scope.tests.items()):
        if progress and i % 1000 == 0:
            print(i, "of", len(scope.tests), flush=True)
        series, classes = observed(tapes, scope, key)
        counts = Counter(classes)
        cover.append(
            dict(
                test=key,
                policy=r["policy"],
                **{q: counts[q] for q in GROUPS},
                pattern="".join(
                    {"shared": "M", "separate": "B", "left": "K", "right": "Z", "neither": "."}[c]
                    for c in classes
                ),
            )
        )
        for s in SIDES:
            mask = [v == "shared" for v in classes]
            profiles, delta, _, _ = side_profiles(series[s], mask)
            effects.append(dict(test=key, side=s, **delta))
            for w, p in profiles.items():
                current.append(dict(test=key, side=s, window=w, **p))
    return current, cover, effects


def compare(row, other):
    for k, value in other.items():
        if k in ("loci", "profile"):
            continue
        x = row[k]
        if k in DIRECTIONS or k.startswith("min_"):
            ensure(
                (x == value == "")
                or (
                    x != ""
                    and value != ""
                    and isclose(float(x), float(value), rel_tol=1e-13, abs_tol=1e-15)
                ),
                "different fraction " + k,
            )
        else:
            ensure(str(x) == str(value), "different count or verdict " + k)


def check_pairs(current):
    expected = {(r["test"], r["side"]): r for r in current if r["window"] == "M"}
    used = set()
    for r in rows(G27 / "results/evidence.tsv.gz"):
        key = r["test"], r["side"]
        if key in expected:
            ensure(
                key not in used and r["profile"] == "main" and r["loci"] == "353",
                "different matched evidence",
            )
            compare(expected[key], r)
            used.add(key)
    ensure(used == expected.keys(), "not all matched observations replayed")


def independent(current, cover, folder):
    expected = {(r["test"], r["side"], r["window"]): r for r in current}
    for r in rows(folder / "panels.tsv.gz"):
        compare(expected.pop((r["test"], r["side"], r["window"])), r)
    ensure(not expected, "missing independent panel")
    masks = {r["test"]: r for r in cover}
    for r in rows(folder / "coverage.tsv.gz"):
        compare(masks.pop(r["test"]), r)
    ensure(not masks, "missing coverage")
