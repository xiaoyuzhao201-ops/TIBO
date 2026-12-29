"""G49. Re-evaluate G47 omissions on the five replacement integer tapes."""

import argparse
import io
import subprocess
from collections import Counter
from pathlib import Path
from tempfile import TemporaryDirectory

from .benchmark import deliver
from .boundary_counts import COLUMNS, walk
from .boundary_input import QUESTIONS, STUDY
from .boundary_scores import checked_ledger, read_profiles
from .marker_counts import (
    CODES,
    VOTES,
    block,
    compile_worker,
    coverage,
    locate,
    marker_order,
)
from .sensitivity_counts import COUNTS as CONTROL
from .sensitivity_counts import HOME as G41
from .sensitivity_counts import REPLACE, TOTAL, Alternate
from .sensitivity_scores import SCORES as PRIOR
from .systematics import dump, ensure

HOME = STUDY / "g49"
COUNTS = HOME / "counts"
VERSION = "g20261227.49"


def replacements(directory, job):
    design = Alternate()
    reference = iter(read_profiles(PRIOR))
    ledger = checked_ledger(CONTROL, G41 / "independent")
    order = marker_order()
    output = io.StringIO()
    output.write(
        "\t".join(("panel", "node", "unit", "question", "position", *COLUMNS, *VOTES)) + "\n"
    )
    positions, fallback, stats = [], [], {}
    for panel, origin in REPLACE.items():
        labels = order[origin]
        n = len(labels)
        affected = [[] for _ in labels]
        counts = Counter()
        for row, samples, markers, raw in walk(directory, design, panel, ledger):
            node, q = row["node"], row["question"]
            ensure(
                row == ledger.pop((node, panel, q)) and markers == labels,
                "replacement input differs",
            )
            width = len(samples)
            counts["profiles"] += width
            counts["cells"] += n * width
            stream = block(job, width, n, q, raw)
            for j, ((unit, (record, tip)), (base, changed, uncertain)) in enumerate(
                zip(samples.items(), stream, strict=True)
            ):
                ensure(
                    next(reference, None) == (node, panel, q, unit, record, tip, *base),
                    "G41 baseline mismatch",
                )
                counts["measured_" + q] += base[0]
                counts["affected_profiles"] += int(bool(changed))
                if uncertain:
                    fallback.append(
                        {
                            "panel": panel,
                            "node": node,
                            "unit": unit,
                            "question": q,
                            "uncertain": uncertain,
                            "measured": base[0],
                            "changes": len(changed),
                        }
                    )
                    counts["fallback"] += 1
                    counts["unsettled"] += uncertain
                for i, code in changed.items():
                    cell = locate(raw, width, j, i)
                    ensure(sum(cell[4:]) > 0, "changed absent position")
                    affected[i].append((node, unit, QUESTIONS.index(q), cell, code))
        outside, inside = coverage(job, n)
        ensure(
            sum(outside) == counts["measured_O"] and sum(inside) == counts["measured_I"],
            "replacement coverage",
        )
        for i, group in enumerate(affected):
            totals = [0, 0]
            for node, unit, qi, cell, code in sorted(group):
                totals[qi] += 1
                values = panel, node, unit, QUESTIONS[qi], i, *cell, *(CODES[c] for c in code)
                output.write("\t".join(map(str, values)) + "\n")
            positions.append(
                {
                    "panel": panel,
                    "position": i,
                    "locus": labels[i],
                    "profiles": counts["profiles"],
                    "measured_O": outside[i],
                    "measured_I": inside[i],
                    "changed_O": totals[0],
                    "changed_I": totals[1],
                }
            )
            counts["changed_O"] += totals[0]
            counts["changed_I"] += totals[1]
        stats[panel] = dict(counts)
        print(panel, dict(counts), flush=True)
    ensure(
        not ledger
        and next(reference, None) is None
        and sum(r["cells"] for r in stats.values()) == TOTAL
        and sum(r["profiles"] for r in stats.values()) == 864034,
        "G41 coverage",
    )
    products = {
        "affected.tsv.gz": output.getvalue(),
        "markers": positions,
        "summary.json": dump({"version": VERSION, "by_panel": stats}),
    }
    if fallback:
        products["fallback"] = fallback
    return products


def run(cells, out=None):
    with TemporaryDirectory() as tmp:
        exe = Path(tmp) / "markers"
        compile_worker(exe)
        with subprocess.Popen([str(exe)], stdin=subprocess.PIPE, stdout=subprocess.PIPE) as job:
            try:
                tables = replacements(cells, job)
            finally:
                job.stdin.close()
            ensure(not job.stdout.read(1) and job.wait() == 0, "replacement scoring failed")
    return deliver(out or COUNTS, tables, out is None)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cells", required=True, type=Path)
    parser.add_argument("--out", type=Path)
    print(run(**vars(parser.parse_args())))
