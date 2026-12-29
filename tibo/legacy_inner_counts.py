"""G70. Strict single-run matching for G67 quartets in Kew 1.1 and 2.1."""

import argparse
from collections import defaultdict
from pathlib import Path

from .benchmark import deliver
from .early_decisions import source
from .early_kew import RUN, map_old, originals
from .quartet_rows import direction, distances
from .residual_counts import STUDY
from .systematics import ensure, rows, tsv

HOME = STUDY / "g70"
AUDIT = STUDY / "older_kew/identity/audit.tsv.gz"
BASE = STUDY / "g67/counts"
VERSIONS = ("1.1", "2.1")


def register():
    samples = list(rows(source(BASE, "materials.tsv")))
    runs = {r["accession"]: r for r in samples}
    ensure(
        len(samples) == len(runs) and all(RUN.fullmatch(k) for k in runs),
        "multi-run target",
    )
    archive = defaultdict(list)
    for r in rows(AUDIT):
        for k in RUN.findall(r["identifier"]):
            if k in runs:
                archive[r["version"], k].append(r)
    for v in VERSIONS:
        for k, s in runs.items():
            match = archive[v, k]
            eligible = False
            if len(match) == 1:
                r = match[0]
                eligible = (
                    r["identifier"] == k == r["runs"]
                    and r["repository"] == "INSDC"
                    and r["kind"] == "Read"
                    and r["terminal"] == "unique"
                    and r["term_count"] == "1"
                    and r["duplicate_set"] == r["reused"] == r["correction_list"] == "0"
                )
            yield {
                "version": v,
                "tip": s["tip"],
                "record": s["record"],
                "run": k,
                "rows": ",".join(r["row"] for r in match),
                "eligible": int(eligible),
                "leaf_sha256": match[0]["leaf_sha256"] if eligible else "",
            }


def queries():
    for r in rows(source(BASE, "quartets.tsv.gz")):
        if r["panel"] == "z24-loci" and r["position"] == "0":
            yield {k: r[k] for k in ("node", "block", "record", "L", "R", "e", "C")}


def replay(directory):
    reg = list(register())
    files = originals()
    coverage, results = [], []
    loci = [
        r["locus"]
        for r in rows(source(STUDY / "g40/counts", "markers.tsv.gz"))
        if r["panel"] == "z24-loci"
    ]
    for v in VERSIONS:
        mapping = {
            r["run"]: (int(r["tip"]), r["leaf_sha256"])
            for r in reg
            if r["version"] == v and r["eligible"]
        }
        selected = {t for t, _ in mapping.values()}
        active = []
        for q in queries():
            missing = "".join(a for a in "LReC" if int(q[a]) not in selected)
            coverage.append(dict(version=v, **q, missing=missing))
            if not missing:
                active.append(q)
        if not active:
            continue
        for i, gene in enumerate(loci):
            item = files.get((v, gene))
            matrix = {}
            if item:
                from hashlib import sha256

                raw = (directory / f"{v}-{gene}.tree").read_bytes()
                ensure(
                    sha256(raw).hexdigest() == item["sha256"],
                    "Kew tree content mismatch",
                )
                tree, _, renamed = map_old(raw, mapping)
                ensure(not renamed, "historical terminal changed")
                matrix = distances(tree)
            for q in active:
                absent = (
                    "".join(a for a in "LReC" if int(q[a]) not in matrix)
                    if item
                    else ""
                )
                vote = (
                    "ABCU"[direction(matrix, *(int(q[a]) for a in "LReC"))]
                    if item and not absent
                    else ""
                )
                results.append(
                    dict(
                        version=v,
                        **q,
                        position=i,
                        locus=gene,
                        missing_file=int(not item),
                        missing=absent,
                        vote=vote,
                    )
                )
    return {
        "registration.tsv": tsv(reg),
        "coverage.tsv": tsv(coverage),
        "quartets": results,
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--originals", type=Path, required=True)
    p.add_argument("--out", type=Path)
    a = p.parse_args()
    print(deliver(a.out or HOME / "counts", replay(a.originals), a.out is None))
