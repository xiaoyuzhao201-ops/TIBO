"""G38. Count paired changes when replacing one registered Hydrolea leaf by the other."""

import argparse
import subprocess
from itertools import product
from pathlib import Path
from tempfile import TemporaryDirectory

from . import ROOT
from .early_counts import GENES, Questions, source_tables
from .early_decisions import BASE, RESULTS, source
from .early_profiles import QUESTIONS
from .kew_prior import expand
from .published_panels import numerical
from .systematics import ensure, rows
from .systematics.tree import Index

HOME = ROOT / "study/g38"
CELLS = HOME / "counts"
VERSION = "g20261227.38"
NODE = "i10-n36051"
MAJOR = "i10-n36061"
Z = (18512, 18513)
K = ("3.0", "4.0")
PANELS = ("z24-loci", "z24-raw", "z24-contracted", "z24-retained")
POLICIES = ("literal_runs", "same_unit")
X_PARTS = ("all", "large", "small")
MODELS = (*K, *(p + "." + s for p, s in product(PANELS, POLICIES)))


def join(seq):
    return " ".join(map(str, seq))


def contexts():
    return [
        r
        for r in rows(source(RESULTS, "changed_cases.tsv"))
        if r["node"] == NODE and r["early"] == "1"
    ]


class Design:
    def __init__(self):
        q = Questions()
        self.context = contexts()
        self.tests = tuple(dict.fromkeys(r["test"] for r in self.context))
        self.sets = {
            r["test"]: expand(r, set(q.pairs))
            for r in rows(source(QUESTIONS, "matrix.tsv.gz"))
            if r["test"] in self.tests
        }
        tree = Index(rows(source(BASE, "working.tsv.gz")))
        (major,) = [k for k in tree.pre if tree.records[k]["source"] == MAJOR]
        records = set(tree.descendants(major))
        self.large = {i for i, r in q.pairs.items() if r["record"] in records}
        ensure(
            len(self.context) == 12
            and sum(int(r["primary"]) for r in self.context) == 9
            and set(self.tests) == self.sets.keys()
            and len(self.tests) == 6
            and len(records) == 402
            and len(self.large) == 138
            and all(
                r["z"] == set(Z) and r["x"] > self.large and len(r["x"]) == 141
                for r in self.sets.values()
            ),
            "different comparison scope",
        )
        self.coding = {v: {i: i for i in q.pairs} for v in K}
        matching = ROOT / "study/g27/g25/inputs"
        pairs = list(rows(source(matching, "matching.tsv.gz")))
        for policy in POLICIES:
            data = [
                (int(r["right"]), int(r["left"]))
                for r in pairs
                if r["peer"] == "nuclear" and r["policy"] == policy and int(r["left"]) in q.pairs
            ]
            d = dict(data)
            ensure(
                len(set(d.values())) == len(d) == len(data) and set(Z) <= set(d.values()),
                "unmatched Hydrolea",
            )
            for panel in PANELS:
                self.coding[panel + "." + policy] = d
        ensure(len(self.coding[MODELS[2]]) == 6765, "different Z24 common registration")
        self.scopes = {v: ((v,), "all") for v in MODELS}
        self.scopes["34"] = (K, "all")
        self.scopes.update({"34+" + v: ((*K, v), "all") for v in MODELS[2:]})
        for part in X_PARTS[1:]:
            self.scopes["34+" + MODELS[2] + "." + part] = ((*K, MODELS[2]), part)
        # The additional two-version X split is exploratory (protocol 160
        # requires this control only for the three-version literal-run panel).
        self.scopes.update({"34." + part: (K, part) for part in X_PARTS[1:]})

    def markers(self):
        for label, (models, part) in self.scopes.items():
            for v in models:
                for test in self.tests:
                    yield label, v, test

    def plan(self):
        yield join((20475, *Z))
        yield str(len(self.tests) * len(X_PARTS))
        for part, test in product(X_PARTS, self.tests):
            b = self.sets[test]
            x = b["x"]
            if part == "large":
                x = x & self.large
            elif part == "small":
                x = x - self.large
            for portion in (x, b["d"], b["y"]):
                yield join([len(portion), *sorted(portion)])
        yield join([2 + len(PANELS), 20475, 20475, *([9524] * len(PANELS))])
        yield str(len(MODELS))
        for i, v in enumerate(MODELS):
            d = self.coding[v]
            origin = i if i < 2 else 2 + (i - 2) // len(POLICIES)
            yield join([origin, len(d)])
            yield join(k for pair in sorted(d.items()) for k in pair)
        yield str(len(self.scopes))
        for models, part in self.scopes.values():
            yield join([len(models), *(MODELS.index(m) for m in models)])
            offset = X_PARTS.index(part) * len(self.tests)
            yield join([len(self.tests), *(offset + i for i in range(len(self.tests)))])
        yield str(len(GENES))

    def lines(self, folder):
        yield ("\n".join(self.plan()) + "\n").encode("ascii")
        panels = [numerical(folder, k) for k in PANELS]
        for i, ((gene, pack), *extra) in enumerate(zip(source_tables(), *panels, strict=True)):
            ensure(gene == GENES[i] and all(g == gene for g, _ in extra), "different marker order")
            yield b" ".join([*(pack[k][0] for k in K), *(t for _, t in extra)]) + b"\n"


def compile_switch(path):
    subprocess.run(
        [
            "c++",
            "-O3",
            "-Wall",
            "-Wextra",
            "-std=c++17",
            str(ROOT / "tools/tip_switch.cpp"),
            "-o",
            str(path),
        ],
        check=True,
    )


def compute(design, trees, raw):
    with TemporaryDirectory() as tmp, raw.open("xb") as f:
        worker = Path(tmp) / "switch"
        compile_switch(worker)
        with subprocess.Popen([str(worker)], stdin=subprocess.PIPE, stdout=f) as job:
            try:
                for i, packet in enumerate(design.lines(trees)):
                    job.stdin.write(packet)
                    if i and i % 50 == 0:
                        print(i, flush=True)
            finally:
                job.stdin.close()
            ensure(job.wait() == 0, "switch computation failed")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("trees", type=Path)
    p.add_argument("raw", type=Path)
    args = p.parse_args()
    compute(Design(), args.trees, args.raw)
