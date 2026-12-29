"""G72. Regrade a projected G10 clade as a single, joint intervention."""

import argparse
import itertools
import subprocess
from collections import Counter
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory

from .benchmark import deliver
from .boundary_counts import walk
from .boundary_input import ROOT, SOURCES, STUDY, Design
from .boundary_scores import checked_ledger, read_profiles
from .reference_envelope import SYMBOLS
from .reference_paths import attach, response, write
from .systematics import dump, ensure, tsv

VERSION = "g20261229.72"
HOME = STUDY / "g72"
SCORES = HOME / "scores"
RESULTS = HOME / "results"
MAX_TIPS = 8
CODE = {v: k for k, v in SYMBOLS.items()}
KEYS = [
    "panel",
    "action",
    "node",
    "unit",
    "question",
    "n",
    "vote",
    "n0",
    "half0",
    "n1",
    "half1",
]
STATS = ["certified", "disjoint", "entire", "traced", "unmeasured", "exact"]
PREFIX = "a0fd0de6d72cea51f9cd48e886bdc9412739bd7857e031423e4ac595c0ee4f0d"


def compile_worker(exe):
    """Generate a header without changing any frozen G54 code or its entrypoint."""
    tools = ROOT / "tools"
    types, delim, _ = (
        (tools / "reference_paths.cpp").read_bytes().partition(b"struct Test {")
    )
    ensure(delim and sha256(types).hexdigest() == PREFIX, "unexpected G54 path types")
    (exe.parent / "g54_types.hpp").write_bytes(types)
    subprocess.run(
        [
            "c++",
            "-std=c++17",
            "-O3",
            "-Wall",
            "-Wextra",
            "-pedantic",
            "-I",
            str(exe.parent),
            "-I",
            str(tools),
            str(tools / "clade_paths.cpp"),
            "-o",
            str(exe),
        ],
        check=True,
    )


def design(d):
    """Deduplicate only equal sets of native tips within the same study."""
    tree = d.tree
    labels = sorted(n for n in tree.pre if 2 <= tree.n(n) <= MAX_TIPS)
    clades = []
    actions = {p: {(): 0} for p in SOURCES}
    for label in labels:
        leaves = tree.descendants(label)
        matched = set()
        item = {"clade": label, "leaves": len(leaves), "kew": ",".join(leaves)}
        counts = []
        for panel, (study, _) in SOURCES.items():
            ref = d.registered[study]
            present = [t for t in leaves if t in ref]
            matched.update(present)
            tips = tuple(sorted(ref[t] for t in present))
            item[panel] = actions[panel].setdefault(tips, len(actions[panel]))
            counts.append(len(tips))
        item.update(matched=len(matched), maximum=max(counts), roles=sum(counts))
        clades.append(item)
    panels = []
    for panel, (s, _) in SOURCES.items():
        for tips, key in actions[panel].items():
            units = [d.unit[d.tips[s][t]] for t in tips]
            panels.append(
                {
                    "panel": panel,
                    "action": key,
                    "count": len(tips),
                    "tips": ",".join(map(str, tips)),
                    "kew": ",".join(d.anchor[u] for u in units),
                    "anchors": ",".join(units),
                }
            )
    return clades, panels, actions


def block(job, d, panel, node, question, samples, raw, original, plans, records):
    arm0, arm1, c = d.arms(node, panel)
    write(job, len(samples), int(question == "I"))
    for arm in (c, arm0, arm1) if question == "I" else (arm0 + arm1, c):
        write(job, len(arm), *arm)
    baseline = []
    for u, (record, tip) in samples.items():
        old = next(original)
        ensure(
            old[:6] == (node, panel, question, u, record, tip), "misaligned G40 profile"
        )
        val = old[6:]
        write(job, tip, val[0], val[2], "".join(CODE[x] for x in val[1::2]))
        baseline.append((u, val))
    job.stdin.write(raw)
    job.stdin.flush()
    exact = 0
    for line in iter(job.stdout.readline, b""):
        if line == b"end\n":
            return exact
        col, key, answer = line.decode("ascii").split(" ", 2)
        i, key = int(col), int(key)
        ensure(0 <= i < len(baseline) and key in plans, "invalid projected removal")
        u, old = baseline[i]
        new, fallback = response(answer)
        exact += int(fallback)
        ensure(
            new[0] == new[2] + new[4]
            and all(0 <= a <= b for a, b in zip(new[::2], old[::2], strict=True)),
            "a deletion added coverage",
        )
        if new != old:
            records.append((panel, key, node, u, question, *new))
    raise ValueError("worker ended within a block")


def run_panel(exe, d, trees, cells, panel, actions, expected, original, records):
    plans = {i: tips for tips, i in actions.items() if len(tips) >= 2}
    prev = len(records)
    exact = count = 0
    with subprocess.Popen(
        [str(exe)], stdin=subprocess.PIPE, stdout=subprocess.PIPE
    ) as job:
        try:
            markers, _ = attach(job, trees, panel, d)
            write(job, len(plans))
            for k, tips in plans.items():
                write(job, k, len(tips), *tips)
            for j, (r, samples, loci, raw) in enumerate(
                walk(cells, d, panel, expected)
            ):
                node, q = r["node"], r["question"]
                expected.pop((node, panel, q))
                ensure(tuple(loci) == markers, "marker order changed")
                if samples:
                    count += len(samples)
                    exact += block(
                        job, d, panel, node, q, samples, raw, original, plans, records
                    )
                if j % 1000 == 0:
                    print(panel, j, node, len(records), flush=True)
            write(job, 0)
        finally:
            job.stdin.close()
        values = dict(zip(STATS, map(int, job.stdout.readline().split()), strict=True))
        ensure(not job.stdout.read(1) and job.wait() == 0, "incomplete path run")
    ensure(
        exact == values["exact"] and sum(values.values()) - exact == count * len(plans),
        "joint action ledger does not close",
    )
    summary = dict(
        panel=panel,
        multi=len(plans),
        profiles=count,
        changes=len(records) - prev,
        **values,
    )
    print(summary, flush=True)
    return summary


def compute(trees, cells):
    d = Design()
    clades, panels, actions = design(d)
    expected = checked_ledger()
    original = iter(read_profiles())
    changes = []
    with TemporaryDirectory() as tmp:
        exe = Path(tmp) / "clades"
        compile_worker(exe)
        ledger = [
            run_panel(exe, d, trees, cells, p, actions[p], expected, original, changes)
            for p in SOURCES
        ]
    ensure(not expected and next(original, None) is None, "incomplete census")
    changes.sort()
    ensure(
        all(a[:5] < b[:5] for a, b in itertools.pairwise(changes)),
        "duplicate clade change",
    )
    data = (
        "\t".join(KEYS) + "\n" + "".join("\t".join(map(str, r)) + "\n" for r in changes)
    )
    return {
        "clades": clades,
        "actions": panels,
        "changes.tsv.gz": data,
        "coverage.tsv": tsv(ledger),
        "summary.json": dump(
            {
                "version": VERSION,
                "clades": len(clades),
                "actions": len(panels),
                "leaves": dict(sorted(Counter(r["leaves"] for r in clades).items())),
                "changed_profiles": len(changes),
            }
        ),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cells", type=Path, required=True)
    parser.add_argument("--trees", type=Path, required=True)
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    print(
        deliver(args.out or SCORES, compute(args.trees, args.cells), args.out is None)
    )
