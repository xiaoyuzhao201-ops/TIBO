"""G37 complete table generator for published, projected Kew 1.1/2.1 and later trees."""

import argparse
import gzip
import json
import subprocess
from collections import defaultdict
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory

from tools.g23_replay import CELL, compile_worker, header

from . import ROOT
from .early_counts import G33, source_tables, versions
from .early_kew import GENES, INPUTS, signature
from .quartet_rows import NUMERIC, encode, integers
from .systematics import check_file, dump, ensure, rows

HOME = ROOT / "study/g37"
VERSION = "g20261227.37"
COUNTS = HOME / "counts"
BANDS = ("134", "234")
LAYERS = ("n1", "n2", "m134_1", "m134_3", "m134_4", "m234_2", "m234_3", "m234_4")
COLUMNS = ("x", "z", "y", "d")


def questions():
    tests = list(rows(G33 / "inputs/tests.tsv.gz"))
    data = list(rows(G33 / "inputs/matrix.tsv.gz"))
    ids = sorted(int(r["left"]) for r in rows(ROOT / "study/kew3_pair/pairs.tsv.gz"))
    ensure(
        len(set(ids)) == len(ids) == 7239
        and len(tests) == len(data) == 2837
        and [r["test"] for r in tests] == [r["test"] for r in data],
        "changed G33 inputs",
    )
    q = [(r["test"], tuple([int(t) for t in r[c].split(",") if t] for c in COLUMNS)) for r in data]
    modes = {r["test"]: r["mode"] == "include" for r in data}
    return tests, "".join(header(max(ids), max(ids), [(i, i) for i in ids], q, modes)).encode("ascii")


def releases():
    """The earlier and later trees of a matched treatment share every eligible tip."""
    source = {(r["band"], r["gene"]): r for r in rows(ROOT / "study/g36/presence/sets.tsv.gz")}
    panels = defaultdict(dict)
    for g, pack in source_tables():
        visible = {
            v: {int(k) for k in NUMERIC.findall(text) if k.isdigit()} for v, (text, _) in pack.items()
        }
        for band in BANDS:
            original = versions(band)[0]
            panels["n" + band[0]][g] = pack[original][0]
            tips = set.intersection(*(visible[v] for v in versions(band)))
            ensure(not tips or len(tips) > 1, "unknown singleton projection")
            if (band, g) in source:
                ensure(signature(tips) == source[band, g]["left_sha256"], "wrong common terminal set")
            else:
                ensure(not tips, "unmapped combined tree")
            mapping = {str(i).encode("ascii"): i for i in tips}
            for v in versions(band):
                body = encode(integers(pack[v][0], mapping)).encode("ascii")
                panels["m" + band + "_" + v[0]][g] = body
    ensure(set(panels) == set(LAYERS), "missing treatment")
    return panels


def emit(worker, folder, plan, n, trees):
    """Missing inputs retain row positions and have zero counts. See G36 source ledger."""
    stage = folder / "stream"
    with (
        stage.open("wb") as f,
        subprocess.Popen([str(worker), "--d-lists"], stdin=subprocess.PIPE, stdout=f) as process,
    ):
        process.stdin.write(plan)
        for g in GENES:
            if trees[g] != b".":
                process.stdin.write(trees[g] + b" - -\n")
        process.stdin.close()
        ensure(process.wait() == 0, "tree counter failed")
    size = n * CELL.size
    blanks = bytes(size)
    with stage.open("rb") as f:
        for gene in GENES:
            body = blanks if trees[gene] == b"." else f.read(size)
            ensure(len(body) == size, "truncated quartet stream")
            yield body
        ensure(not f.read(1), "trailing data")


def regenerate(out=COUNTS, verify=True):
    out = Path(out)
    tests, plan = questions()
    panels = releases()
    if not verify:
        out.mkdir(parents=True, exist_ok=False)
    files = {}
    with TemporaryDirectory() as loc:
        temp = Path(loc)
        worker = temp / "quarters"
        compile_worker(worker)
        for name in LAYERS:
            data = out / (name + ".bin.gz")
            label = sha256()
            stream = emit(worker, temp, plan, len(tests), panels[name])
            mode = "rb" if verify else "xb"
            with (
                data.open(mode) as f,
                gzip.GzipFile(filename="", fileobj=f, mode=mode, compresslevel=5, mtime=0) as z,
            ):
                for body in stream:
                    if verify:
                        ensure(z.read(len(body)) == body, "wrong counts " + name)
                    else:
                        z.write(body)
                    label.update(body)
                if verify:
                    ensure(not z.read(1), "extra rows")
            files[name] = {
                "sha256": label.hexdigest(),
                "size": len(tests) * len(GENES) * CELL.size,
                "empty": [g for g in GENES if panels[name][g] == b"."],
            }
            print(name, label.hexdigest(), flush=True)
    meta = {
        "version": VERSION,
        "genes": GENES,
        "tests": [r["test"] for r in tests],
        "format": "<4H4Q",
        "columns": (*COLUMNS, "xz", "xy", "yz", "unresolved"),
        "inputs": check_file(INPUTS / "manifest.json"),
        "queries": check_file(G33 / "inputs/manifest.json"),
        "files": files,
    }
    path = out / "manifest.json"
    if verify:
        ensure(json.loads(dump(meta)) == json.loads(path.read_bytes()), "wrong manifest or scope")
    else:
        path.write_text(dump(meta))
    return meta


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, help="generate a new archive instead of verifying")
    args = p.parse_args()
    regenerate(args.out or COUNTS, args.out is None)
