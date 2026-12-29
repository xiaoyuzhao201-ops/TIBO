"""G70 post hoc. Separate changes of measured loci from within-locus weights."""

import argparse
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

from .benchmark import deliver
from .early_decisions import source
from .legacy_inner_counts import BASE, HOME
from .systematics import ensure, rows, tsv


def assemble():
    series = defaultdict(dict)
    for path, field in ((HOME / "counts", "version"), (BASE, "panel")):
        for r in rows(source(path, "quartets.tsv.gz")):
            if r["vote"]:
                series[r[field], r["node"], r["record"]][int(r["position"]), r["R"]] = (
                    r["vote"]
                )
    output = []
    for r in rows(source(HOME / "results", "profiles.tsv")):
        key = {k: r[k] for k in ("version", "panel", "node", "block", "record")}
        a, b = (series[r[f], r["node"], r["record"]] for f in ("version", "panel"))
        common = a.keys() & b.keys()
        loci = {i for i, x in common}
        disjoint = ({i for i, x in a} & {i for i, x in b}) - loci
        for src, values in (("K", a), ("Z", b)):
            for window in (
                ("native", "loci") if r["window"] == "native" else ("paired",)
            ):
                data = defaultdict(list)
                for (i, x), v in values.items():
                    if (
                        window == "native"
                        or (window == "loci" and i in loci)
                        or (i, x) in common
                    ):
                        data[i].append(v)
                for h, grade in (("all", "vote"), ("0", "half0"), ("1", "half1")):
                    part = [
                        seq for i, seq in data.items() if h == "all" or i % 2 == int(h)
                    ]
                    ensure(len(part) > 1, "insufficient subset")
                    limits = {}
                    for code in "ABC":
                        fractions = [
                            Fraction(seq.count(code), len(seq)) for seq in part
                        ]
                        limits[code] = (sum(fractions) - max(fractions)) / (
                            len(part) - 1
                        )
                    direction = next(
                        (k for k, v in limits.items() if v > Fraction(1, 2)), "mixed"
                    )
                    if window != "loci":
                        ensure(direction == r[src + "_" + grade], "profile mismatch")
                    output.append(
                        dict(
                            **key,
                            source=src,
                            window=window,
                            half=h,
                            n=len(part),
                            quartets=sum(map(len, part)),
                            disjoint_loci=len(disjoint),
                            direction=direction,
                            **limits,
                        )
                    )
    return {"limits.tsv": tsv(output)}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path)
    a = p.parse_args()
    print(deliver(a.out or HOME / "contrast", assemble(), a.out is None))
