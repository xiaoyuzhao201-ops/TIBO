"""Single-tip deletions on G35 main and on matched main/Kew 4.0/Kew 3.0."""

from hashlib import sha256

from .benchmark import deliver
from .grass_counts import BLOCK, measure
from .grass_trees import COLUMNS, COMPARISONS, HOME, Panel, indices
from .systematics import dump, ensure, tsv
from .window_counts import DIRECTIONS, exact

SENSITIVITY = HOME / "sensitivity"
SCOPES = (("native", "main"), *(("common", side) for side in COMPARISONS))
REFERENCE = {
    "layout": "f62f4e3c8299f6e248ae42a9fe726e43eb12bacb3f3e41cba23a953409e453a5",
    "loci": "738cd88feb9779be708a105b25c25e5b34143520158979abca801b4791a93ec5",
    "all_cells": "3736eeaa36feed22ff837b72ab2dc771fa7a6e593fe2ed03796597d00428e390",
    "exact_votes": "01b13843190f66909f0c0bb1febf5432a4a44994dfe27fddb30e05a44d68e1a6",
}


def label_table(panel):
    layout = [
        dict(
            test=key,
            **{
                col: ",".join(map(str, panel.values(mask)))
                for col, mask in zip(COLUMNS, groups, strict=True)
            },
        )
        for key, groups in panel.questions.items()
    ]
    loci = [{"ordinal": panel.ordinals[g], "gene": g} for g in panel.shared(COMPARISONS)]
    ensure([r["gene"] for r in loci] == panel.shared(("main",)), "main locus missing")
    return layout, loci


def rational(meta, data, means, minimum):
    """Canonical exact columns of the independent path-based audit."""
    out = dict(meta)
    for k in ("usable", "vote", "half0", "n0", "half1", "n1"):
        out[k] = data[k]
    for key in DIRECTIONS:
        out["count_" + key.replace("unresolved", "u")] = data["count_" + key]
    for key in DIRECTIONS:
        out["share_" + key.replace("unresolved", "u")] = str(means.get(key, ""))
    for key in DIRECTIONS[:3]:
        out["min_" + key] = str(minimum.get(key, ""))
    return out


def trial(panel, key, loci, all_cells):
    groups = panel.questions[key]
    layout = [
        (None, "-"),
        *((t, col) for col, mask in zip(COLUMNS, groups, strict=True) for t in indices(mask)),
    ]
    # O(number of genes x tips in this question). Never store all 15 million vectors.
    series = [[[] for _ in layout] for _ in SCOPES]
    buffer = bytearray()
    for item in loci:
        g, i = item["gene"], item["ordinal"]
        models = tuple(panel.trees[s, g] for s in COMPARISONS)
        a = 0
        for batch in (models[:1], models):
            sizes, totals, _, loss = measure(groups, batch, withdraw=True)
            for v, h in zip(totals, loss, strict=True):
                buffer.extend(BLOCK.pack(*sizes))
                for dest, (tip, _) in zip(series[a], layout, strict=True):
                    values = h.get(tip, v)
                    buffer.extend(BLOCK.pack(*values))
                    if any(values):
                        dest.append((i, values))
                a += 1
        ensure(a == len(SCOPES), "withdrawal count")
    all_cells.update(buffer)
    exact_data = []
    output = []
    for (scope, side), group in zip(SCOPES, series, strict=True):
        for (tip, zone), rows in zip(layout, group, strict=True):
            meta = {
                "scope": scope,
                "side": side,
                "test": key,
                "removed": 0 if tip is None else panel.labels[tip],
                "zone": zone,
            }
            info, means, minima = exact(rows)
            exact_data.append(rational(meta, info, means, minima))
            output.append({**meta, **info})
    return output, tsv(exact_data).encode(), sha256(buffer).hexdigest()


def run(out=SENSITIVITY, verify=True):
    panel = Panel()
    layout, loci = label_table(panel)
    witness = {k: sha256(tsv(v).encode()).hexdigest() for k, v in (("layout", layout), ("loci", loci))}
    ensure(all(REFERENCE[k] == v for k, v in witness.items()), "tip order or locus keys changed")
    all_cells = sha256()
    all_votes = sha256()
    rows = []
    audits = []
    for i, key in enumerate(panel.questions):
        results, trace, signature = trial(panel, key, loci, all_cells)
        all_votes.update(trace if not i else trace.split(b"\n", 1)[1])
        rows.extend(results)
        audits.append(
            {
                "test": key,
                "sha256": signature,
                "rows": len(results),
                "vectors": len(results) * len(loci),
            }
        )
    witness.update(all_cells=all_cells.hexdigest(), exact_votes=all_votes.hexdigest())
    ensure(witness == REFERENCE, f"independent withdrawal check disagrees: {witness}")
    return deliver(out, {"votes": rows, "vectors": audits, "reference.json": dump(witness)}, verify)


if __name__ == "__main__":
    from argparse import ArgumentParser
    from pathlib import Path

    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, help="generate in a new directory instead of verifying")
    options = parser.parse_args()
    print(run(options.out or SENSITIVITY, options.out is None))
