"""Compare all matched G40/G41 quartet cells after verifying leaf and split relationships."""

import argparse
import csv
import json
import runpy
import subprocess
import tempfile
from collections import Counter, defaultdict
from pathlib import Path
from types import SimpleNamespace

HERE = Path(__file__).resolve().parent
s = SimpleNamespace(**runpy.run_path(str(HERE / "audit.py")))
g = SimpleNamespace(**runpy.run_path(str(HERE.parents[1] / "g40/independent/grade.py")))
a = g.audit
NAMES = (
    "rows",
    "left",
    "right",
    "lost_coverage",
    "gained_coverage",
    "different_sizes",
    "up_U",
    "down_U",
    "down_A",
    "down_B",
    "down_C",
    "left_choices",
    "right_choices",
    "U_before",
    "U_after",
    "violations",
)
HEADER = "before after kind question locus mode " + " ".join(NAMES) + " first_node first_unit"


def mode(record):
    if int(record["right_only"]) or int(record["gained"]):
        return 0
    if int(record["same_leaves"]):
        return 1
    return 3 if int(record["lost"]) else 2


def line(*args):
    return (" ".join(map(str, args)) + "\n").encode("ascii")


def feed(job, name, comparisons, markers, streams):
    group = s.SETS[name]
    tests = s.CHECKS[name]
    job.stdin.write(line(len(group), len(markers), len(tests)))
    for i, j, kind in tests:
        selected = comparisons[group[i], group[j]]
        s.require(
            tuple(selected) == tuple(markers) and all(r["kind"] == kind for r in selected.values()),
            "split comparison order",
        )
        job.stdin.write(line(i, j, *(mode(r) for r in selected.values())))
    lookup = {}
    for k, pack in enumerate(zip(*streams, strict=True), 1):
        node, q, units, n, _ = pack[0]
        s.require(
            n == len(markers) and all(r[:4] == (node, q, units, n) for r in pack),
            "incompatible sample order",
        )
        lookup[k] = (node, q, units)
        job.stdin.write(line(len(units), int(q == "I")))
        for row in pack:
            job.stdin.write(row[-1])
    return lookup


def report(job, name, lookup, comparisons, markers, put, counts):
    group = s.SETS[name]
    for i, j, kind in s.CHECKS[name]:
        pair = group[i], group[j]
        selected = comparisons[pair]
        for q in a.QUESTIONS:
            bucket = counts[" -> ".join(pair)][q]
            for locus in markers:
                record = selected[locus]
                data = list(map(int, job.stdout.readline().split()))
                s.require(len(data) == len(NAMES) + 2, "incomplete inequality audit")
                measurements = dict(zip(NAMES, data[:-2], strict=True))
                flag = mode(record)
                bucket.update(measurements)
                bucket["mode_" + str(flag)] += 1
                if flag == 1:
                    bucket["same_leaf_rows"] += measurements["rows"]
                    bucket["same_leaf_measured"] += measurements["left"]
                if flag == 1 and not int(record["lost"]):
                    s.require(
                        not any(
                            measurements[k]
                            for k in ("up_U", "down_U", "down_A", "down_B", "down_C")
                        ),
                        f"identical tree, different counts {pair} {locus}",
                    )
                node = unit = ""
                if data[-2]:
                    node, question, units = lookup[data[-2]]
                    s.require(question == q and data[-1] > 0, "invalid failure witness")
                    unit = units[data[-1] - 1]
                put((*pair, kind, q, locus, flag, *data[:-2], node, unit))


def run(study, comparison_file, primary, alternate, out):
    comparisons = defaultdict(dict)
    with comparison_file.open(encoding="ascii") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            key = r["before"], r["after"]
            s.require(r["locus"] not in comparisons[key], "duplicate topology comparison")
            comparisons[key][r["locus"]] = r
    markers = defaultdict(list)
    for r in a.rows(study / "g40/counts/markers.tsv.gz"):
        name = r["panel"].partition("-")[0]
        s.require(len(markers[name]) == int(r["position"]), "G40 ordering")
        markers[name].append(r["locus"])
    blocks, _, extras, _ = a.registration(study)
    chosen, _ = a.roles(study, blocks)
    expected = {}
    for run in ("g40", "g41"):
        for r in a.rows(study / run / "independent/ledger.tsv.gz"):
            key = r["node"], r["panel"], r["question"]
            s.require(key not in expected, "repeated comparison block")
            expected[key] = r
    s.require(len(expected) == 95920, "incomplete ledgers")
    counts = defaultdict(lambda: {q: Counter() for q in a.QUESTIONS})
    out.mkdir(parents=True, exist_ok=False)
    with (
        a.writer(out / "monotonicity.tsv.gz", HEADER) as put,
        tempfile.TemporaryDirectory() as temp,
    ):
        exe = Path(temp) / "check"
        subprocess.run(
            [
                "c++",
                "-std=c++17",
                "-Wall",
                "-Wextra",
                "-pedantic",
                "-O3",
                str(HERE / "check.cpp"),
                "-o",
                str(exe),
            ],
            check=True,
        )
        for name, group in s.SETS.items():
            peer = a.PANELS[name + "-loci"]
            streams = [
                g.read_panel(
                    primary if p in a.PANELS else alternate, p, expected, chosen, extras[peer]
                )
                for p in group
            ]
            with subprocess.Popen([str(exe)], stdin=subprocess.PIPE, stdout=subprocess.PIPE) as job:
                try:
                    lookup = feed(job, name, comparisons, markers[name], streams)
                finally:
                    job.stdin.close()
                report(job, name, lookup, comparisons, markers[name], put, counts)
                s.require(not job.stdout.read(1) and job.wait() == 0, "comparison worker")
            print(name, flush=True)
    s.require(not expected, "ledger not exhausted")
    (out / "checks.json").write_text(
        json.dumps(counts, sort_keys=True, indent=2) + "\n", encoding="ascii"
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--study", type=Path, default=Path("study"))
    parser.add_argument("--comparisons", type=Path, default=HERE / "comparisons.tsv")
    parser.add_argument("--primary", type=Path, required=True)
    parser.add_argument("--alternate", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    run(args.study, args.comparisons, args.primary, args.alternate, args.out)
