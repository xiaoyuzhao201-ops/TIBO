"""Reproduce every public result from the project root with isolated Python."""

import argparse
import gzip
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

BASE = Path(__file__).resolve().parent


def invoke(script, *args):
    subprocess.run([sys.executable, "-IB", BASE / (script + ".py"), *args], check=True)


def contents(path):
    return (
        gzip.decompress(path.read_bytes())
        if path.suffix == ".gz"
        else path.read_bytes()
    )


def verify(archive, scratch, reuse, legacy):
    if reuse:
        if not (scratch / "counts.json").is_file():
            raise ValueError("raw counts missing")
    else:
        if scratch.exists() and any(scratch.iterdir()):
            raise ValueError("use a fresh scratch directory or --reuse")
        invoke("replay", archive, scratch)
    with TemporaryDirectory(dir=scratch) as d:
        out = Path(d)
        invoke("audit", scratch, out)
        invoke("controls", scratch, out)
        invoke("focus", archive, out)
        names = {
            p.name
            for p in BASE.iterdir()
            if p.name.endswith((".tsv", ".tsv.gz", ".json"))
        }
        generated = {p.name for p in out.iterdir()}
        if names != generated:
            raise ValueError(("result coverage", sorted(names ^ generated)))
        for name in sorted(names):
            if contents(BASE / name) != contents(out / name):
                raise ValueError(("result mismatch", name))
        print("Reproduced", len(names), "public tables and summaries", flush=True)
        if legacy:
            invoke("legacy", scratch, legacy, "--results", out)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("scratch", type=Path)
    parser.add_argument(
        "--reuse",
        action="store_true",
        help="audit existing raw counts without running the C++ tally",
    )
    parser.add_argument(
        "--legacy", type=Path, help="also compare local G22 observations if available"
    )
    args = parser.parse_args()
    verify(args.archive, args.scratch, args.reuse, args.legacy)
