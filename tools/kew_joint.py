"""G34. Exact transitions at the same tips, checked against both G33 margins."""

import argparse
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from tibo.kew3 import UNKNOWN, bridge
from tibo.kew_prior import COLUMNS
from tibo.kew_transitions import build, questions
from tibo.systematics import ensure
from tools.kew3_replay import gene_trees


def calculate(exe, path, topos, plans, pairs):
    with path.open("xb") as f, subprocess.Popen([str(exe)], stdin=subprocess.PIPE, stdout=f) as p:
        write = p.stdin.write
        write(f"20485 {UNKNOWN} {len(pairs)} {len(plans)} {len(topos)}\n".encode())
        for b, a in sorted(pairs.items()):
            write(f"{a} {b}\n".encode())
        for row in plans.values():
            for k in COLUMNS:
                ids = sorted(row[k])
                write((f"{len(ids)} " + " ".join(map(str, ids)) + "\n").encode())
        for _, a, b in topos:
            write(a + b" " + b + b"\n")
        p.stdin.close()
        ensure(p.wait() == 0, "transition calculation failed")


def compile_worker(exe):
    subprocess.run(
        [
            "c++",
            "-O3",
            "-std=c++17",
            "-Wall",
            "-Wextra",
            str(ROOT / "tools/kew_transition.cpp"),
            "-o",
            str(exe),
        ],
        check=True,
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--trees", type=Path, required=True, help="TIBO-numeric-trees-r1/data")
    p.add_argument("--trials", type=Path, required=True, help="TIBO-G33-quartets")
    p.add_argument("--out", type=Path, help="if omitted, verify the archived result")
    a = p.parse_args()
    with TemporaryDirectory() as base:
        folder = Path(base)
        exe = folder / "transition"
        out = folder / "raw"
        compile_worker(exe)
        data = gene_trees(a.trees)
        calculate(exe, out, data, questions(), bridge())
        build(out, data, a.trials, a.out)


if __name__ == "__main__":
    main()
