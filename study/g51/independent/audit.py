"""G51. Exact placement counts at each allowed owner, on the two fixed labels."""

import argparse
from collections import Counter
from pathlib import Path

from study.g40.constraints.history import check, read, verified
from study.g40.constraints.storage import Tables, destination
from study.g42.independent.positions import labels, shapes

from .branch import Region, inserted
from .replay import BLOCK, LABELS, RECORD, TREATMENTS, UNIT, describe

HERE = Path(__file__).resolve().parent
COLUMNS = "panel layer treatment label owner front0 front1 placements"


def registration(study):
    (record,) = [
        r for r in read(study / "g28/results/units.tsv.gz") if r["unit"] == UNIT
    ]
    check(record["records"] == RECORD and record["block"] == BLOCK, "focal unit")
    (row,) = [
        r for r in read(study / "voucher2/incidence.tsv.gz") if r["record"] == RECORD
    ]
    check((row["sample"], row["tip"]) == ("s06714", "9131"), "wrong source")


def split(paths, owners):
    totals = {o: Counter() for o in owners}
    for losses, (weight, _) in paths.items():
        for o, k in zip(owners, losses, strict=True):
            totals[o][k] += weight
    return totals


def frequencies(region, support, basis):
    """Expand K marginal frequencies into complete paired root frontiers."""
    owners = region.owners
    freq = {(label, o): Counter() for label in LABELS for o in owners}
    marginal = {mask: split(rows, owners) for mask, rows in support.items()}
    for (mask, front), (outside, _) in basis.items():
        for o in owners:
            by_k = marginal[mask][o]
            base = outside * by_k.total()
            for label in ("unknown", "zero"):
                freq[label, o][front] += base
            for k, w in by_k.items():
                freq["one", o][inserted(front, k)] += outside * w
    check(
        all(row.total() * len(owners) == region.shape.total for row in freq.values()),
        "incomplete placement counts",
    )
    return freq


def compare_old(study, records):
    """G48 encodes the unrestricted strict owner set with a wildcard."""
    verified(study / "g48/domains", "domains.tsv.gz")
    verified(study / "g48/results", "frontiers.tsv.gz")
    old = Counter()
    for r in read(study / "g48/results/frontiers.tsv.gz"):
        if r["treatment"] not in TREATMENTS:
            continue
        old[tuple(r.values())[:-1]] += int(r["placements"])
    actual = Counter()
    for r in read(study / "g48/domains/domains.tsv.gz"):
        p, layer, scope = r["panel"], r["layer"], r["domain"]
        for t in TREATMENTS:
            known = records[p, layer, t]
            if r["owners"] == "*":
                check(layer == "strict" and not r["block"], "wrong wildcard")
                owners = tuple(known)
            else:
                owners = r["owners"].split(",") if r["owners"] else []
                check(len(set(owners)) == len(owners) == int(r["n"]), "domain")
            total = 0
            for o in owners:
                for front, w in known[o].items():
                    actual[p, layer, scope, t, *describe(front)] += w
                    total += w
            check(total == int(r["placements"]), "G48 weighting")
    check(old == actual, "unmodified G48 frequencies changed")
    print("G48", len(old), "exact matches", flush=True)


def encode(options, points):
    return bytes(options[b].index(points[b]) for b in sorted(points)).hex()


def solve(study, files, observations):
    original = {}
    path_rows, basis_rows, totals, rows = [], [], [], []
    for shape in shapes(study):
        for t in TREATMENTS:
            key = shape.panel, shape.layer, t
            r = Region(shape, observations[t])
            check(len(r.both) == 3, "unexpected crossing blocks")
            support = {m: r.paths(m) for m in range(1 << len(r.both))}
            basis = r.basis()
            freq = frequencies(r, support, basis)
            original[key] = {o: freq["unknown", o] for o in r.owners}
            for (label, o), spectrum in freq.items():
                for front, count in sorted(spectrum.items()):
                    rows.append((*key, label, o, *describe(front), count))
            for mask, cases in support.items():
                active = r.active(mask)
                for vector, (weight, points) in sorted(cases.items()):
                    path_rows.append(
                        (
                            *key,
                            mask,
                            ",".join(map(str, vector)),
                            weight,
                            encode(
                                shape.choices, dict(zip(active, points, strict=True))
                            ),
                        )
                    )
            for (mask, old), (weight, points) in sorted(basis.items()):
                chosen = {**points, BLOCK: r.owners[0]}
                shape.check_assignment(chosen)
                basis_rows.append(
                    (*key, mask, *describe(old), weight, encode(shape.choices, points))
                )
            for mask, paths in support.items():
                totals.append(
                    (
                        *key,
                        mask,
                        ",".join(r.owners),
                        ",".join(r.both),
                        ",".join(r.active(mask)),
                        len(paths),
                        sum(a for a, b in paths.values()),
                        sum(which == mask for which, front in basis),
                        sum(
                            w
                            for (which, front), (w, pts) in basis.items()
                            if which == mask
                        ),
                    )
                )
            print(key, len(rows), "cumulative classes", flush=True)
    compare_old(study, original)
    files.table("frontiers.tsv.gz", COLUMNS, rows)
    files.table(
        "paths.tsv.gz",
        "panel layer treatment mask losses count layout",
        path_rows,
    )
    files.table(
        "basis.tsv.gz",
        "panel layer treatment mask front0 front1 count layout",
        basis_rows,
    )
    files.table(
        "subsets.tsv.gz",
        "panel layer treatment mask owners mobile active path_classes "
        "inside outside_classes outside",
        totals,
    )


def run(study, out, chen):
    registration(study)
    destination(out)
    files = Tables(HERE, out)
    observations = labels(study, chen)
    solve(study, files, observations)
    files.table("manifest.tsv", "file rows sha256", files.manifest.copy())


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--study", type=Path, default=HERE.parents[1])
    p.add_argument("--out", type=Path)
    p.add_argument("--chen", type=Path, required=True)
    a = p.parse_args()
    run(a.study, a.out, a.chen)
