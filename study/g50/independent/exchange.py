"""G50. Same-role label exchanges on complete within-locus reference sets only."""

import argparse
import csv
import subprocess
import tempfile
from collections import Counter, defaultdict
from pathlib import Path

from tibo.benchmark import deliver

from .count import HERE, QUESTIONS, compile_cpp, panels, require, rows
from .grade import read_cells

FOLDER = HERE / "symmetry"
ROLES = {"O": ("A", "C", "D0"), "I": ("C", "L", "R")}
FIELDS = ["measured", "checked", "partial", "A", "B", "C", "U"]


def exchange(job, labels, q, n, raw):
    job.stdin.write(f"{len(labels)} {n} {int(q == 'I')} {labels}\n".encode("ascii"))
    job.stdin.write(raw)
    job.stdin.flush()
    for k, arm in enumerate(ROLES[q]):
        values = list(map(int, job.stdout.readline().split()))
        require(
            len(values) == 7 and values[0] == values[1] + values[2] <= n,
            "incomplete exchange reply",
        )
        a, b, c, u = values[3:]
        vector = (a, b, c)
        require(
            vector[(k + 1) % 3] == vector[(k + 2) % 3] and vector[k] % 2 == u % 2 == 0,
            "incorrect involution",
        )
        yield arm, dict(zip(FIELDS, values, strict=True))


def compute(cells, job):
    expected = {(r["node"], r["panel"], r["question"]): r for r in rows(HERE / "ledger.tsv.gz")}
    by_key = defaultdict(Counter)
    result = []
    for p, _, cases, tips, _ in panels():
        with (
            (cells / (p + ".tsv")).open(encoding="ascii", newline="") as src,
            (cells / (p + ".bin.gz")).open("rb") as tape,
        ):
            index = csv.DictReader(src, delimiter="\t")
            for node, (left, right, c, units) in cases.items():
                role = {
                    id_: r
                    for r, group in zip("LRC", (left, right, c), strict=True)
                    for id_ in group
                }
                labels = "".join(role.get(tips[u], "D") for u in units)
                for q in QUESTIONS:
                    data, n = read_cells(tape, index, expected, node, p, q, len(units))
                    if not units:
                        continue
                    for arm, profile in exchange(job, labels, q, n, data):
                        by_key[p, q, arm].update(profile)
                        if profile["measured"]:
                            result.append(
                                {"panel": p, "node": node, "question": q, "role": arm, **profile}
                            )
            require(next(index, None) is None and not tape.read(1), "incomplete index")
    require(not expected, "missing source rows")
    totals = [{"panel": p, "question": q, "role": a, **s} for (p, q, a), s in by_key.items()]
    return {"totals": totals, "by_node": result}


def run(cells, out=None):
    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp) / "symmetry"
        compile_cpp("exchange", exe)
        with subprocess.Popen([str(exe)], stdin=subprocess.PIPE, stdout=subprocess.PIPE) as job:
            try:
                report = compute(cells, job)
            finally:
                job.stdin.close()
            require(not job.stdout.read(1) and job.wait() == 0, "exchange failed")
    return deliver(out or FOLDER, report, out is None)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cells", type=Path, required=True)
    p.add_argument("--out", type=Path)
    print(run(**vars(p.parse_args())))
