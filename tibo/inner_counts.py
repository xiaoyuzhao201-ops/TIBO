"""G67. Extract every registered I quartet at the seven G43/G64 variables."""

import argparse
from pathlib import Path

from .benchmark import deliver
from .boundary_input import Design
from .early_decisions import source
from .published_panels import numerical
from .quartet_rows import direction, distances, integers
from .residual_counts import PANELS, STUDY, registered_samples
from .systematics import ensure, rows, tsv

HOME = STUDY / "g67"


def targets():
    before = {
        (r["node"], r["block"])
        for r in rows(source(STUDY / "g43/counts", "units.tsv.gz"))
    }
    extra = {
        (r["node"], r["block"])
        for r in rows(source(STUDY / "g64/results", "variables.tsv"))
    }
    ensure(
        len(before) == 3 and len(extra) == 4 and not before & extra, "target overlap"
    )
    return sorted(before | extra)


def replay(trees):
    d = Design()
    queries = []
    tips = set()
    for node, b in targets():
        (l,), right, (c,) = d.arms(node, PANELS[0])
        for unit in sorted(d.blocks[b]):
            ensure(set(d.samples[unit]) == {"nuclear"}, "non-Z24 record")
            m, e = d.samples[unit]["nuclear"]
            for r in sorted(right):
                queries.append((node, b, m, l, r, e, c))
                tips.update((l, r, e, c))
    labels = {str(i).encode(): i for i in tips}
    inc = {r["record"]: r for r in rows(STUDY / "voucher2/incidence.tsv.gz")}
    material = registered_samples(HOME)
    refs = []
    for t in sorted(tips):
        m = d.tips["nuclear"][t]
        sample = material[inc[m]["sample"]]
        refs.append(
            dict(
                tip=t,
                record=m,
                unit=d.unit[m],
                anchor=d.anchor.get(d.unit[m], ""),
                **{
                    k: sample[k]
                    for k in ("sample", "row", "scientific_name", "accession")
                },
            )
        )
    loci = [
        r["locus"]
        for r in rows(source(STUDY / "g40/counts", "markers.tsv.gz"))
        if r["panel"] == PANELS[0]
    ]
    data = []
    for panel in PANELS:
        for i, (gene, raw) in enumerate(numerical(trees, panel)):
            ensure(loci[i] == gene, "changed locus ordinal")
            matrix = distances(integers(raw, labels))
            for node, b, m, l, r, e, c in queries:
                t = (l, r, e, c)
                missing = "".join(
                    k for k, v in zip("LReC", t, strict=True) if v not in matrix
                )
                vote = "" if missing else "ABCU"[direction(matrix, *t)]
                data.append(
                    {
                        "panel": panel,
                        "node": node,
                        "block": b,
                        "record": m,
                        "position": i,
                        "locus": gene,
                        "L": l,
                        "R": r,
                        "e": e,
                        "C": c,
                        "missing": missing,
                        "vote": vote,
                    }
                )
    return {"quartets": data, "materials.tsv": tsv(refs)}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--trees", type=Path, required=True)
    parser.add_argument("--out", type=Path)
    a = parser.parse_args()
    print(deliver(a.out or HOME / "counts", replay(a.trees), a.out is None))
