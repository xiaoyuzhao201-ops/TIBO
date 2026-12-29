"""G54. Independent group bounds, singleton-colour medians and exact verdict recovery."""

import argparse
import gzip
import subprocess
import tempfile
from collections import Counter
from hashlib import sha256
from pathlib import Path

from study.g40.independent.audit import (
    PANELS,
    registration,
    require,
    roles,
    rows,
    sides,
    tree,
)
from study.g40.independent.grade import read_panel
from tibo.benchmark import deliver
from tibo.optional_scores import classify
from tibo.published_panels import numerical
from tibo.systematics import dump

HERE = Path(__file__).resolve().parent
STUDY = HERE.parents[1]
G40 = STUDY / "g40/independent"
G54 = HERE.parent
OUTPUT = HERE / "audit"
VALUES = {"0": "missing", "1": "single", "M": "mixed", "A": "A", "B": "B", "C": "C"}
CODES = {v: k for k, v in VALUES.items()}
HEADER = "anchor panel node unit question n vote n0 half0 n1 half1"
STATS = ["certified", "expanded", "sole", "measured", "fallback", "emitted"]


def compile_worker(exe):
    subprocess.run(
        [
            "c++",
            "-std=c++17",
            "-O3",
            "-Wall",
            "-Wextra",
            "-pedantic",
            str(HERE / "replay.cpp"),
            "-o",
            str(exe),
        ],
        check=True,
    )


def write(f, *items):
    f.write((" ".join(map(str, items)) + "\n").encode("ascii"))


def start(job, ref, source, loci):
    write(job.stdin, len(ref), len(loci))
    write(job.stdin, *sorted(ref.values()))
    for (gene, raw), label in zip(source, loci, strict=True):
        require(gene == label, "G40 marker order")
        job.stdin.write(raw + b"\n")


def resolve(words, n):
    code = tuple(words[2:8])
    if "?" not in code:
        require(len(words) == 8, "surplus columns")
        return tuple(int(k) if j % 2 == 0 else VALUES[k] for j, k in enumerate(code))
    raw = list(map(int, words[8:]))
    require(len(raw) == 4 * n, "missing marker fallback")
    entries = [
        (i, str(i), tuple(raw[4 * i : 4 * i + 4])) for i in range(n) if any(raw[4 * i : 4 * i + 4])
    ]
    _, parts = classify(entries)
    result = tuple(k for r in parts for k in (r["n"], r["vote"]))
    for j, v in enumerate(code):
        require(
            v == "?" or (int(v) if j % 2 == 0 else VALUES[v]) == result[j],
            "incorrect interval",
        )
    return result


def exchange(job, data, profile, flags, arms, n, q, stats):
    width = len(profile)
    require(len(data) == 40 * width * n and width == len(flags), "source dimensions")
    write(job.stdin, width, int(q == "I"))
    for arm in arms:
        write(job.stdin, len(arm), *arm)
    for (tip, old), mask in zip(profile, flags, strict=True):
        numbers = [v if j % 2 == 0 else CODES[v] for j, v in enumerate(old)]
        write(job.stdin, tip, *numbers, *(v for z in mask for v in z))
    job.stdin.write(data)
    job.stdin.flush()
    fresh = {}
    raw = 0
    while True:
        line = job.stdout.readline().decode("ascii").split()
        require(line, "incomplete independent response")
        if line[0] == "#":
            require(len(line) == 7 and int(line[-1]) == raw, "worker dimensions")
            stats.update(dict(zip(STATS, map(int, line[1:]), strict=True)))
            break
        j, t = int(line[0]), int(line[1])
        raw += 1
        require(0 <= j < width and (j, t) not in fresh, "duplicate pair")
        result = resolve(line, n)
        if result != profile[j][1]:
            fresh[j, t] = result
    stats["changed"] += len(fresh)
    return fresh


def masks(r, q):
    flags = []
    # Direction order A,C,D for O, C,L,R for I, independent of the order of columns.
    for j in (0, 1, 2) if q == "O" else (2, 0, 1):
        n = int(r[f"zone{j}_single"])
        bound = r[f"zone{j}_bound"]
        require(
            len(bound) == 3 and all(k in VALUES or k == "?" for k in bound),
            "envelope code",
        )
        flags.append((n, int(n > 0 or "?" in bound)))
    return flags


def verify(cells, trees, exe):
    units, anchors, extras, refs = registration(STUDY)
    chosen, _ = roles(STUDY, units)
    scaffold = tree(STUDY, anchors)
    names = {
        r["anchor"]: r["unit"] for r in rows(STUDY / "g28/results/units.tsv.gz") if r["anchor"]
    }
    expected = {(r["node"], r["panel"], r["question"]): r for r in rows(G40 / "ledger.tsv.gz")}
    old = rows(G40 / "profiles.tsv.gz")
    bounds = rows(G54 / "bounds/envelopes.tsv.gz")
    markers = list(rows(STUDY / "g40/counts/markers.tsv.gz"))
    output = []
    counts = []
    for panel, peer in PANELS.items():
        ref = refs[peer]
        by_tip = {t: names[anchors[id_]] for id_, t in ref.items()}
        cuts = dict(sides(scaffold, ref))
        stats = Counter()
        loci = [r["locus"] for r in markers if r["panel"] == panel]
        with subprocess.Popen([str(exe)], stdin=subprocess.PIPE, stdout=subprocess.PIPE) as job:
            try:
                start(job, ref, numerical(trees, panel), loci)
                for node, q, samples, n, data in read_panel(
                    cells, panel, expected, chosen, extras[peer]
                ):
                    require(n == len(loci), "marker scope")
                    profile = []
                    flags = []
                    stats["groups"] += 1
                    for u in samples:
                        base, limits = next(old), next(bounds)
                        for r in (base, limits):
                            require(
                                (r["node"], r["panel"], r["question"], r["unit"])
                                == (node, panel, q, u),
                                "profile and certificate order",
                            )
                        v = tuple(
                            int(base[k]) if k.startswith("n") else base[k]
                            for k in ("n", "vote", "n0", "half0", "n1", "half1")
                        )
                        require(int(base["tip"]) == extras[peer][u], "tested tip")
                        profile.append((int(base["tip"]), v))
                        flags.append(masks(limits, q))
                    changes = exchange(job, data, profile, flags, cuts[node], n, q, stats)
                    for (j, tip), verdict in changes.items():
                        key = (by_tip[tip], panel, node, samples[j], q, *verdict)
                        output.append(("\t".join(map(str, key)) + "\n").encode("ascii"))
                    if stats["groups"] % 1500 == 0:
                        print(panel, node, dict(stats), flush=True)
            finally:
                job.stdin.close()
            require(not job.stdout.read(1) and job.wait() == 0, "independent replay failed")
        print(panel, dict(stats), flush=True)
        counts.append({"panel": panel, **dict(stats)})
    require(
        not expected and next(old, None) is None and next(bounds, None) is None,
        "truncated input",
    )
    output.sort()
    digest = sha256()
    with gzip.open(G54 / "scores/changes.tsv.gz", "rb") as reference:
        header = ("\t".join(HEADER.split()) + "\n").encode("ascii")
        require(reference.readline() == header, "primary header")
        digest.update(header)
        for line, check in zip(output, reference, strict=True):
            require(line == check, f"independent difference at {line!r} vs {check!r}")
            digest.update(line)
    return {
        "panels": counts,
        "summary.json": dump({"changed": len(output), "sha256": digest.hexdigest()}),
    }


def run(trees, cells, out=None):
    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp) / "replay"
        compile_worker(exe)
        data = verify(cells, trees, exe)
    return deliver(out or OUTPUT, data, out is None)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--trees", type=Path, required=True)
    p.add_argument("--cells", type=Path, required=True)
    p.add_argument("--out", type=Path)
    print(run(**vars(p.parse_args())))
