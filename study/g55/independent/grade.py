"""G55. Regrade held-out answers, retaining every adverse orientation and its source key."""

import argparse
import csv
import gzip
import subprocess
import tempfile
from collections import Counter
from hashlib import sha256
from pathlib import Path

from study.g50.independent.count import QUESTIONS, compile_cpp, panels, require, rows
from study.g50.independent.grade import grades, read_cells
from tibo.early_decisions import source
from tibo.systematics import dump, tsv

from .count import HERE

HEADER = ["panel", "node", "unit", "tip", "arm", "view", "mode", "status", "o", "i", "n_o", "n_i"]


def decision(arm, a, b, split):
    def vote(part):
        _, v, _, x, _, y = part
        return v if not split or v == x == y else "-"

    outer, inner = vote(a), vote(b)
    o, i = outer in ("B", "C"), inner in ("B", "C")
    if o and i:
        status = "conflict"
    elif not o and not i:
        status = "idle"
    elif (arm in "LR") != i:
        status = "opposite"
    else:
        status = "aligned"
    return status, outer, inner


def profiles(folder, job, anomalies, summary):
    expected = {(r["node"], r["panel"], r["question"]): r for r in rows(HERE / "ledger.tsv.gz")}
    require(len(expected) == 86868, "missing independent blocks")
    for p, _, cases, tips, _ in panels(complement=True):
        stats = Counter()
        digest = sha256()
        with (
            (folder / (p + ".tsv")).open(encoding="ascii", newline="") as header,
            (folder / (p + ".bin.gz")).open("rb") as tape,
        ):
            index = csv.DictReader(header, delimiter="\t")
            for node, (left, right, sister, units) in cases.items():
                width = len(units)
                data = []
                for q in QUESTIONS:
                    raw, n = read_cells(tape, index, expected, node, p, q, width)
                    data.append(raw)
                    del raw
                if not width:
                    continue
                roles = {
                    tip: role
                    for role, group in zip("LRC", (left, right, sister), strict=True)
                    for tip in group
                }
                stream = grades(job, width, n, data, stats)
                for u in units:
                    arm = roles.get(tips[u], "D")
                    for view in ("own", "paired"):
                        a, b = next(stream), next(stream)
                        for row in (a, b):
                            digest.update(("\t".join(map(str, row)) + "\n").encode("ascii"))
                            stats["rows"] += 1
                        for mode in ("split", "full"):
                            status, o, i = decision(arm, a, b, mode == "split")
                            stats[view + "_" + mode + "_" + status] += 1
                            if status in ("conflict", "opposite"):
                                fields = (
                                    p,
                                    node,
                                    u,
                                    tips[u],
                                    arm,
                                    view,
                                    mode,
                                    status,
                                    o,
                                    i,
                                    a[0],
                                    b[0],
                                )
                                anomalies.append(dict(zip(HEADER, fields, strict=True)))
                require(next(stream, None) is None, "excess classifications")
            require(next(index, None) is None and not tape.read(1), "trailing tape")
        summary[p] = dict(sorted(stats.items()))
        print(p, summary[p], flush=True)
        yield {"panel": p, "rows": stats["rows"], "sha256": digest.hexdigest()}
    require(not expected, "missing integer group")


def run(cells=None, out=None):
    if cells:
        adverse = []
        summary = {}
        with tempfile.TemporaryDirectory() as tmp:
            exe = Path(tmp) / "grade"
            compile_cpp("grade", exe)
            with subprocess.Popen([str(exe)], stdin=subprocess.PIPE, stdout=subprocess.PIPE) as job:
                try:
                    body = tsv(profiles(cells, job, adverse, summary)).encode("ascii")
                finally:
                    job.stdin.close()
                require(not job.stdout.read(1) and job.wait() == 0, "bad grade response")
        issues = tsv(adverse).encode("ascii") or ("\t".join(HEADER) + "\n").encode("ascii")
        for name, raw in (
            ("grades.tsv", body),
            ("adverse.tsv.gz", issues),
            ("summary.json", dump(summary).encode()),
        ):
            if out is not None:
                with (out / name).open("xb") as dst:
                    dst.write(gzip.compress(raw, mtime=0) if name.endswith(".gz") else raw)
            else:
                prior = (HERE / name).read_bytes()
                require(
                    raw == (gzip.decompress(prior) if name.endswith(".gz") else prior),
                    "G55 grade output differs",
                )
    else:
        require(out is None, "integer tape required")
        body = (HERE / "grades.tsv").read_bytes()
        print("Checking published digests only.")
    if out and not (HERE.parent / "scores/grades.tsv.gz").is_file():
        print("Primary comparison pending. Re-run without --out for verification.")
        return
    require(
        gzip.decompress(source(HERE.parent / "scores", "grades.tsv.gz").read_bytes()) == body,
        "different G55 grades",
    )
    print(sha256(body).hexdigest())


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cells", type=Path)
    p.add_argument("--out", type=Path)
    run(**vars(p.parse_args()))
