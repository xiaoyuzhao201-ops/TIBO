"""G33. Count or independently recount a matched pair of Kew releases."""

import argparse
import gzip
import json
import shutil
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from g23_replay import CELL, compile_worker, header

from tibo.kew3 import UNKNOWN, bridge, kew4, release_rows
from tibo.kew_prior import COLUMNS, INPUTS, VERSION, produce
from tibo.paired_trees import PANEL
from tibo.systematics import check_file, dump, ensure, rows

SIDES = ("pair", "left", "right")


def request():
    links = sorted((b, a) for a, b in bridge().items())
    Q = []
    modes = {}
    for r in rows(INPUTS / "matrix.tsv.gz"):
        t = r["test"]
        Q.append((t, tuple([int(v) for v in r[k].split(",") if v] for k in COLUMNS)))
        modes[t] = r["mode"] == "include"
    ensure(
        len(modes) == len(Q) and list(modes) == [r["test"] for r in rows(INPUTS / "tests.tsv.gz")],
        "trial order",
    )
    return links, Q, modes


def gene_trees(trees):
    left = kew4(trees)
    right = {gene: sem for i, gene, sem in release_rows(PANEL) if i}
    ensure(list(left) == list(right) and len(left) == 353, "mismatched locus ordinals")
    return [(k, v, right[k]) for k, v in left.items()]


def pair(a, b, side):
    return b" ".join([b"-" if side == "right" else a, b"-" if side == "left" else b, b"-\n"])


def count(work, out, topos, queries):
    out.mkdir(parents=True, exist_ok=False)
    exe = work / "challenges"
    compile_worker(exe)
    links, Q, modes = queries
    data = work / "answer"
    results = []
    for side in SIDES:
        with (
            data.open("wb") as f,
            subprocess.Popen([str(exe), "--d-lists"], stdin=subprocess.PIPE, stdout=f) as p,
        ):
            for line in header(20485, UNKNOWN, links, Q, modes):
                p.stdin.write(line.encode("ascii"))
            for _, a, b in topos:
                p.stdin.write(pair(a, b, side))
            p.stdin.close()
            ensure(p.wait() == 0, "counting failed")
        n = len(topos) * len(Q) * (2 if side == "pair" else 1)
        ensure(data.stat().st_size == CELL.size * n, "partial transcript")
        tag = f"{side}.bin.gz"
        result = {"side": side, "file": tag, "bytes": data.stat().st_size, "sha256": check_file(data)}
        with (
            (out / tag).open("xb") as f,
            gzip.GzipFile(filename="", fileobj=f, mode="wb", compresslevel=4, mtime=0) as z,
            data.open("rb") as src,
        ):
            shutil.copyfileobj(src, z, 1024**2)
        print(tag, n, result["sha256"], flush=True)
        results.append(result)
    meta = {
        "version": VERSION,
        "inputs": check_file(INPUTS / "manifest.json"),
        "loci": [k for k, _, _ in topos],
        "tests": list(modes),
        "trials": results,
    }
    (out / "trials.json").write_text(dump(meta), encoding="utf-8")


def independent(work, out, topos, queries):
    exe = work / "recount"
    subprocess.run(
        [
            "c++",
            "-std=c++17",
            "-O3",
            "-Wall",
            "-Wextra",
            str(HERE / "independent/recount.cpp"),
            "-o",
            str(exe),
        ],
        check=True,
    )
    links, Q, modes = queries
    pos = {k: i for i, (k, _) in enumerate(links)}
    meta = json.loads((out / "trials.json").read_bytes())
    ensure(
        meta["version"] == VERSION
        and meta["inputs"] == check_file(INPUTS / "manifest.json")
        and meta["tests"] == list(modes)
        and meta["loci"] == [k for k, _, _ in topos],
        "wrong trial source",
    )
    for side, tr in zip(SIDES, meta["trials"], strict=True):
        size = len(Q) * (2 if side == "pair" else 1) * CELL.size
        ensure(
            tr["side"] == side and tr["file"] == side + ".bin.gz" and tr["bytes"] == size * len(topos),
            "trial description",
        )
        from hashlib import sha256

        h = sha256()
        with (
            subprocess.Popen([str(exe)], stdin=subprocess.PIPE, stdout=subprocess.PIPE) as p,
            gzip.open(out / tr["file"], "rb") as f,
        ):
            emit = p.stdin.write
            emit(f"{len(links)} {len(Q)} {len(topos)}\n".encode())
            for i, j in links:
                emit(f"{i} {j}\n".encode())
            for t, arms in Q:
                emit(b"1\n" if modes[t] else b"0\n")
                for arm in arms:
                    emit((str(len(arm)) + " " + " ".join(str(pos[x]) for x in arm) + "\n").encode())
            for _, a, b in topos:
                emit(pair(a, b, side))
                block = f.read(size)
                ensure(len(block) == size, "short locus")
                h.update(block)
                emit(block)
            p.stdin.close()
            ans = p.stdout.read().split()
            ensure(
                not f.read(1)
                and h.hexdigest() == tr["sha256"]
                and p.wait() == 0
                and len(ans) == 2
                and int(ans[0]) * CELL.size == tr["bytes"],
                "independent verification failed",
            )
            print(side, "verified", int(ans[0]), "measured", int(ans[1]), flush=True)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--trees", type=Path, required=True, help="TIBO-numeric-trees-r1/data")
    mode = p.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out", type=Path, help="new transcript directory")
    mode.add_argument("--recount", type=Path, help="existing transcript directory")
    args = p.parse_args()
    produce()
    with TemporaryDirectory() as d:
        action = count if args.out else independent
        action(Path(d), args.out or args.recount, gene_trees(args.trees), request())


if __name__ == "__main__":
    main()
