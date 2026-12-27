"""G33. Verify measured and unmeasurable quartets, with and without paired tips."""

import json
from math import prod

from .benchmark import deliver
from .challenge import CELL, read_transcript
from .exterior import split_exterior
from .kew3 import catalog
from .kew_prior import COLUMNS, COUNTS, INPUTS, VERSION, ZONES, produce
from .registry import verify_files
from .systematics import check_file, dump, ensure, rows
from .window_counts import SIDES, WINDOWS, measure
from .window_counts import Tapes as PriorTapes


class Scope:
    def __init__(self, folder=INPUTS):
        produce(folder)
        self.tests = {r["test"]: dict(r, policy="literal_runs") for r in rows(folder / "tests.tsv.gz")}
        self.sizes = {k: tuple(int(r[c]) for c in COLUMNS) for k, r in self.tests.items()}
        self.cases = list(rows(folder / "cases.tsv.gz"))
        self.candidates = list(rows(folder / "candidates.tsv.gz"))
        ensure(
            {r[z] for r in self.cases for z in ZONES if r[z]} == self.tests.keys(),
            "out-of-scope queries",
        )
        self.fingerprint = check_file(folder / "manifest.json")


def expected(scope, meta):
    ensure(
        meta["inputs"] == scope.fingerprint
        and meta["version"] == VERSION
        and meta["tests"] == list(scope.tests)
        and meta["loci"] == [key for _, key in catalog()[1:]],
        "different transcript inventory",
    )
    for s, t in zip(("pair", *SIDES), meta["trials"], strict=True):
        ensure(
            t["file"] == s + ".bin.gz"
            and t["side"] == s
            and t["bytes"]
            == len(scope.tests) * len(meta["loci"]) * CELL.size * (2 if s == "pair" else 1),
            "trial shape",
        )


class Tapes:
    cells = PriorTapes.cells

    def __init__(self, scope, path, checksum=None):
        self.index = {}
        about = path / "trials.json"
        if checksum:
            ensure(check_file(about) == checksum, "unregistered trial edition")
        self.meta = json.loads(about.read_bytes())
        expected(scope, self.meta)
        for t in self.meta["trials"]:
            paired = t["side"] == "pair"
            data = read_transcript(path, t)
            sides = SIDES if paired else (t["side"],)
            stride = len(scope.tests) * len(sides) * CELL.size
            for i, k in enumerate(scope.tests):
                for j, s in enumerate(sides):
                    self.index[k, s, paired] = (data, (i * len(sides) + j) * CELL.size, stride)
        ensure(len(self.index) == 4 * len(scope.tests), "missing series")

    def partition(self, scope):
        configs = {tuple(r[z] for z in ZONES) for r in scope.cases if r["base"]}
        for group in sorted(configs):
            for side in SIDES:
                splits = []
                for paired in (True, False):
                    values = [self.cells(t, side, paired) for t in group if t]
                    if not group[-1]:
                        values.append([c[:3] + (0,) * 5 for c in values[0]])
                    # The two nearest sets, their overlap, and the residual D
                    # are individually nested from M to N at a fixed locus.
                    for i, (d, a, b, c) in enumerate(zip(*values, strict=True)):
                        parts = (c, *split_exterior(d, a, b, c))
                        if paired:
                            splits.append(parts)
                        else:
                            ensure(
                                all(
                                    x <= y
                                    for m, n in zip(splits[i], parts, strict=True)
                                    for x, y in zip(m, n, strict=True)
                                ),
                                "non-monotone exterior part",
                            )
        return len(configs)


def recount(folder, out=COUNTS, verify=True):
    scope = Scope()
    tapes = Tapes(scope, folder)
    stats, cover, effects = measure(tapes, scope, True)
    index = dict(
        tapes.meta,
        partition_tests=tapes.partition(scope),
        trial_sha256=check_file(folder / "trials.json"),
    )
    return deliver(
        out, dict(panels=stats, coverage=cover, effects=effects, **{"index.json": dump(index)}), verify
    )


def collect(folder=COUNTS):
    scope = Scope()
    verify_files(folder, ("panels.tsv.gz", "effects.tsv.gz", "coverage.tsv.gz", "index.json"))
    meta = json.loads((folder / "index.json").read_bytes())
    expected(scope, meta)
    cover = {}
    for k, r in zip(scope.tests, rows(folder / "coverage.tsv.gz"), strict=True):
        p = r["pattern"]
        ensure(
            k == r["test"]
            and len(p) == 353
            and set(p) <= set("MBKZ.")
            and all(
                p.count(c) == int(r[field])
                for c, field in zip(
                    "MBKZ.", ("shared", "separate", "left", "right", "neither"), strict=True
                )
            ),
            "coverage summary",
        )
        cover[k] = r
    panels = {}
    stream = iter(rows(folder / "panels.tsv.gz"))
    for k in scope.tests:
        pattern = cover[k]["pattern"]
        for s, ch in zip(SIDES, "KZ", strict=True):
            for w in WINDOWS:
                r = next(stream)
                mask = {"M": "M", "S": "M", "E": "B" + ch, "N": "MB" + ch}[w]
                used = int(r["usable"])
                vote = r["vote"]
                ensure(
                    (r["test"], r["side"], r["window"]) == (k, s, w)
                    and [sum(c in mask for c in pattern[j::2]) for j in (0, 1)]
                    == [int(r["n0"]), int(r["n1"])]
                    and int(r["n0"]) + int(r["n1"]) == used
                    and (vote == "missing") == (used == 0)
                    and (vote == "single") == (used == 1)
                    and vote in ("mixed", "missing", "single", "xz", "yz", "xy"),
                    "profile mismatch",
                )
                ensure(
                    sum(int(r["count_" + c]) for c in ("xz", "xy", "yz", "unresolved"))
                    <= used * prod(scope.sizes[k]),
                    "counts exceed scope",
                )
                panels[k, s, w] = r
    ensure(next(stream, None) is None, "extra profiles")
    return scope, panels, cover, meta
