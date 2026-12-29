"""Post hoc G50 diagnostic. Withhold tip 674, including the reference pool, at one node."""

import argparse
import io
import subprocess
import tempfile
from collections import Counter
from hashlib import sha256
from pathlib import Path

from tibo.benchmark import deliver
from tibo.published_panels import PANELS
from tibo.systematics import dump

from .count import CELL, HERE, QUESTIONS, compile_cpp, feed, panels, require, rows
from .grade import grades

PANEL = "z24-loci"
NODE = "i10-n33620"
FOLDER = HERE / "sole"
VIEWS = ("o", "i", "co", "ci")
FIELDS = ("n", "vote", "n0", "half0", "n1", "half1")


def build(exe, trees, ref, case, tips):
    meta = PANELS[PANEL]
    folder = trees / PANEL
    require(
        sha256((folder / "manifest.tsv").read_bytes()).hexdigest() == meta["manifest_sha256"],
        "marker metadata",
    )
    with tempfile.TemporaryFile("w+t", encoding="ascii") as f:
        loci = feed(f, meta, folder / "topologies.tsv.gz", ref, {NODE: case}, tips)
        job = subprocess.run([str(exe)], stdin=f, stdout=subprocess.PIPE, check=True)
    buf = io.BytesIO(job.stdout)
    width = len(case[-1]) * CELL.size
    data = [bytearray(), bytearray()]
    for locus in loci:
        require(buf.readline() == (locus + "\n").encode("ascii"), "locus order")
        for block in data:
            group = buf.read(width)
            require(len(group) == width, "incomplete response")
            block.extend(group)
    require(not buf.read(1), "trailing median response")
    return loci, data


def two_runs(trees):
    p, ref, cases, tips, _ = next(panels())
    require(p == PANEL and ref[17413] == 674, "focal registration")
    left, right, sister, units = cases[NODE]
    require(right == [674] and len(units) == 556, "focus width")
    short = [u for u in units if tips[u] != 674]
    require(len(short) == 555, "omission")
    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp) / "counter"
        compile_cpp("challenge", exe)
        loci, base = build(exe, trees, ref, cases[NODE], tips)
        reference = {
            r["question"]: r["sha256"]
            for r in rows(HERE / "ledger.tsv.gz")
            if r["panel"] == PANEL and r["node"] == NODE
        }
        require(
            {q: sha256(v).hexdigest() for q, v in zip(QUESTIONS, base, strict=True)} == reference,
            "old digest",
        )
        alt = {a: b for a, b in ref.items() if a != 17413}
        new, after = build(exe, trees, alt, (left, [], sister, short), tips)
        require(new == loci, "unpaired markers")
    return loci, tips, (units, base), (short, after)


def review(trees):
    loci, tips, before, after = two_runs(trees)
    frozen = {
        r["unit"]: r
        for r in rows(HERE.parent / "scores/profiles.tsv.gz")
        if r["panel"] == PANEL and r["node"] == NODE
    }
    n = len(loci)
    results = {}
    index = {u: j for j, u in enumerate(before[0])}
    z = next(j for u, j in index.items() if tips[u] == 674)
    present = 0
    for i in range(n):

        def get(pair, q, j, position=i):
            width = len(pair[0])
            return CELL.unpack_from(pair[1][q], CELL.size * (position * width + j))

        seen = get(before, 0, z)[0]
        present += seen
        for b, u in enumerate(after[0]):
            for q in range(2):
                old, new = get(before, q, index[u]), get(after, q, b)
                require(
                    old[:1] + old[2:4] == new[:1] + new[2:4] and old[1] == new[1] + seen,
                    "arm mismatch",
                )
                require(
                    all(x >= y for x, y in zip(old[4:], new[4:], strict=True)), "gained quartets"
                )
                require(q != 1 or new[1] == sum(new[4:]) == 0, "nonempty inner without R")
                require(q or bool(sum(old[4:])) == bool(sum(new[4:])), "outer coverage changed")
    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp) / "grader"
        compile_cpp("grade", exe)
        with subprocess.Popen([str(exe)], stdin=subprocess.PIPE, stdout=subprocess.PIPE) as job:
            for label, (units, data) in (("before", before), ("after", after)):
                series = grades(job, len(units), n, data, Counter())
                for u in units:
                    r = frozen[u]
                    require(int(r["tip"]) == tips[u], "unit/leaf")
                    item = results.setdefault(
                        u, {"unit": u, "tip": tips[u], "arm": r["arm"], "source": r["source"]}
                    )
                    for view in VIEWS:
                        part = next(series)
                        for field, v in zip(FIELDS, part, strict=True):
                            k = view + "_" + field
                            if label == "before":
                                require(str(v) == r[k], "old grade")
                            item[label + "_" + k] = v
                require(next(series, None) is None, "excess result")
            job.stdin.close()
            require(not job.stdout.read(1) and job.wait() == 0, "grade process")
    kept = [results[u] for u in after[0]]

    def split(r, label, view):
        prefix = label + "_" + view + "_"
        v = r[prefix + "vote"]
        return v if v in ("A", "B", "C") and all(r[prefix + "half" + s] == v for s in "01") else "-"

    def tally(label):
        groups = Counter()
        for r in kept:
            code = "".join(split(r, label, v) for v in VIEWS)
            groups[r["arm"] + " " + code] += 1
        return {
            "measured": {v: sum(bool(r[label + "_" + v + "_n"]) for r in kept) for v in VIEWS},
            "directions": dict(sorted(groups.items())),
        }

    summary = {
        "node": NODE,
        "panel": PANEL,
        "withheld_tip": 674,
        "present": present,
        "remaining": len(kept),
        "before": tally("before"),
        "after": tally("after"),
        "outer_changed_split": sum(split(r, "before", "o") != split(r, "after", "o") for r in kept),
        "outer_changed_full": sum(r["before_o_vote"] != r["after_o_vote"] for r in kept),
        "after_hashes": {
            q: sha256(v).hexdigest() for q, v in zip(QUESTIONS, after[1], strict=True)
        },
    }
    return {"profiles": kept, "summary.json": dump(summary)}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path)
    p.add_argument("--trees", type=Path, required=True)
    a = p.parse_args()
    print(deliver(a.out or FOLDER, review(a.trees), a.out is None))
