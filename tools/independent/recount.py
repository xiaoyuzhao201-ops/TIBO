"""Independently recount G23–G25 or G31 trial cells using numeric Newick inputs.

From the repository root run
  python3 -IB tools/independent/recount.py --trials TIBO-G23-quartets --build scratch
Only a temporary compiled file is created, under --build.
"""

import argparse
import csv
import gzip
import hashlib
import json
import subprocess
import tempfile
from array import array
from collections import Counter, defaultdict
from contextlib import ExitStack
from pathlib import Path


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def readrows(path):
    with gzip.open(path, "rt", encoding="ascii") as f:
        yield from csv.DictReader(f, delimiter="\t")


def check(ok, why):
    if not ok:
        raise ValueError(why)


def trial_data(trial, cells, topos, links, queries, *, separate=False):
    order = {k: j for j, k in enumerate(links)}
    ids = trial["tests"]
    check(list(queries) == ids, "test order")
    ids_locus = trial["loci"]
    peer = {
        "kew4": "loci",
        "nuclear": "z24-loci",
        "onekp": "onekp-loci",
        "chen": "chen-loci",
    }[trial["peer"]]
    side = trial["side"]
    check(
        side == "pair" if peer == "z24-loci" and not separate else side in {"left", "right"},
        "trial side",
    )
    modes = {
        "main": [peer, None],
        "raw_mask": ["z24-raw", peer],
        "raw": ["z24-raw", None],
    }
    sources = [
        None if side == "right" else "loci",
        *([None, None] if side == "left" else modes[trial["profile"]]),
    ]
    yield f"{len(order)} {len(queries)} {len(ids_locus)}\n".encode()
    yield "".join(f"{x} {y}\n" for x, y in links.items()).encode()
    for mode, arms in queries.values():
        yield b"1\n" if mode == "include" else b"0\n"
        yield "".join(f"{len(v)} " + " ".join(str(order[i]) for i in v) + "\n" for v in arms).encode()
    with ExitStack() as stack:
        streams = [stack.enter_context(gzip.open(topos[k], "rb")) if k else None for k in sources]
        for f in streams:
            if f:
                check(f.readline().strip() == b"locus\ttree", "numeric header")
        archived = stack.enter_context(gzip.open(cells / trial["file"], "rb"))
        sha = hashlib.sha256()
        width = 40 * len(queries) * (2 if side == "pair" else 1)
        check(
            width * len(ids_locus) == trial["bytes"] and len(set(ids_locus)) == len(ids_locus),
            "trial dimensions",
        )
        for locus in ids_locus:
            trees = []
            for f in streams:
                if not f:
                    trees.append(b"-")
                else:
                    label, tree = f.readline().strip().split(b"\t")
                    check(label.decode() == locus, "locus order")
                    trees.append(tree)
            block = archived.read(width)
            check(len(block) == width, "truncated transcript")
            sha.update(block)
            yield b" ".join(trees) + b"\n" + block
        check(all(not f or not f.read(1) for f in streams), "missing locus")
        check(
            not archived.read(1) and sha.hexdigest() == trial["sha256"],
            "transcript digest or length",
        )


def run(args):
    root = args.root
    topo_names = ["loci", "z24-loci", "z24-raw", "chen-loci", "onekp-loci"]
    separate = args.study == "g31"
    exterior = args.study in {"g25", "g31"}
    if separate:
        topo_names = ["loci", "z24-loci"]
    files = {n: (args.trees or root / "data") / n / "topologies.tsv.gz" for n in topo_names}
    tr = json.loads((args.trials / "trials.json").read_text())
    check({k: digest(v) for k, v in files.items()} == tr["panels"], "panel digest")
    edition = "g27/g25" if separate else args.study
    source = args.inputs or root / "study" / edition / "inputs"
    check(digest(source / "manifest.json") == tr["inputs"], "input ledger digest")
    links = defaultdict(dict)
    for r in readrows(source / "matching.tsv.gz"):
        d = links[r["peer"], r["policy"]]
        x, y = int(r["left"]), int(r["right"])
        check(x not in d and 0 < x < 33000 and 0 < y < 33000, "link")
        d[x] = y
    check(all(len(s) == len(set(s.values())) for s in links.values()), "multiple links")
    matrices = {}
    for r in readrows(source / "matrix.tsv.gz"):
        mode = r.get("mode", "exclude")
        check(
            mode in {"include", "exclude"} and exterior == ("mode" in r),
            "D mode",
        )
        fields = ("x", "z", "y", "d" if exterior else "exclude")
        parts = [array("H", map(int, r[k].split(","))) if r[k] else [] for k in fields]
        check(
            len(set().union(*parts)) == sum(map(len, parts)) and r["test"] not in matrices,
            "colours",
        )
        matrices[r["test"]] = mode, parts
    queries = defaultdict(dict)
    for r in readrows(source / "comparisons.tsv.gz"):
        queries[r["peer"], r["policy"]][r["test"]] = matrices.pop(r["test"])
    check(not matrices, "unused queries")
    total = Counter()
    expected = {
        (p, q, m, s)
        for p, q in queries
        if not separate or p == "nuclear"
        for m in (["main", "raw_mask", "raw"] if p == "nuclear" and not exterior else ["main"])
        for s in (
            ["pair"]
            if p == "nuclear" and not separate
            else ["left"]
            if p == "kew4"
            else ["left", "right"]
        )
    }
    with tempfile.TemporaryDirectory(dir=args.build) as tmp:
        exe = Path(tmp) / "recount"
        subprocess.run(
            [
                "c++",
                "-std=c++17",
                "-Wall",
                "-Wextra",
                "-O3",
                str(Path(__file__).with_suffix(".cpp")),
                "-o",
                str(exe),
            ],
            check=True,
        )
        for item in tr["trials"]:
            key = item["peer"], item["policy"]
            expected.remove((*key, item["profile"], item["side"]))
            with subprocess.Popen([str(exe)], stdin=subprocess.PIPE, stdout=subprocess.PIPE) as p:
                for chunk in trial_data(
                    item, args.trials, files, links[key], queries[key], separate=separate
                ):
                    p.stdin.write(chunk)
                p.stdin.close()
                n, m = map(int, p.stdout.read().split())
                check(p.wait() == 0 and n * 40 == item["bytes"], "recount")
                print(item["file"], n, m, n - m, flush=True)
                total.update({"cells": n, "measured": m, "missing": n - m})
    check(not expected, "missing treatment")
    print(json.dumps(dict(total), sort_keys=True))


if __name__ == "__main__":
    a = argparse.ArgumentParser()
    a.add_argument("--root", type=Path, default=Path.cwd())
    a.add_argument("--trees", type=Path, help="directory with published numeric panels")
    a.add_argument("--study", choices=["g23", "g24", "g25", "g31"], default="g23")
    a.add_argument("--inputs", type=Path, help="alternative ledger for the stated stage")
    a.add_argument("--build", type=Path, required=True)
    a.add_argument("--trials", type=Path, required=True)
    run(a.parse_args())
