"""G41 five independent reruns, using the G40 triplet-median method and original locus order."""

import argparse
import csv
import gzip
import json
import runpy
import subprocess
import tempfile
from collections import defaultdict
from hashlib import sha256
from pathlib import Path
from types import SimpleNamespace

HERE = Path(__file__).resolve().parent
G40 = HERE.parents[1] / "g40/independent"
base = SimpleNamespace(**runpy.run_path(str(G40 / "audit.py")))
require = base.require
PANELS = {
    "z24-retained": "nuclear",
    "z24-contracted": "nuclear",
    "z24-raw": "nuclear",
    "onekp-uncontracted": "onekp",
    "chen-contracted": "chen",
}


def focal(study):
    expected = defaultdict(dict)
    with gzip.open(study / "g39/independent/cells.tsv.gz", "rt", encoding="ascii") as f:
        for line in f:
            data = line.rstrip("\n").split("\t")
            if data[1] in PANELS and data[2] in base.QUESTIONS:
                node, p, q, u, _, _, gene = data[:7]
                group = expected[p, q, gene]
                require(node == base.FOCUS and u not in group, "G39 companion cell")
                group[u] = base.CELL.pack(*map(int, data[7:]))
    require(sum(map(len, expected.values())) == 311964, "G39 alternative coverage")
    return expected


def run(study, trees, out, counter):
    blocks, records, extras, refs = base.registration(study)
    chosen, _ = base.roles(study, blocks)
    scaffold = base.tree(study, records)
    source = {
        r["panel"]: r
        for r in map(json.loads, (study / "topologies/sources.jsonl").read_text().splitlines())
    }
    order = defaultdict(list)
    for r in base.rows(study / "g40/counts/markers.tsv.gz"):
        require(int(r["position"]) == len(order[r["panel"]]), "G40 marker position")
        order[r["panel"]].append(r["locus"])
    reference = focal(study)
    out.mkdir(parents=True, exist_ok=False)
    ledger = {}
    stats = {}
    for panel, peer in PANELS.items():
        meta = source[panel]
        (original,) = (k for k, v in base.PANELS.items() if v == peer)
        require(
            meta["ordered_labels_sha256"] == source[original]["ordered_labels_sha256"],
            f"different reference label order {panel}",
        )
        cases, info = base.prepare(
            chosen, extras[peer], refs[peer], scaffold, meta, panel, lambda _: None
        )
        manifest = (trees / panel / "manifest.tsv").read_bytes()
        require(sha256(manifest).hexdigest() == meta["manifest_sha256"], "source manifest")
        expected = [
            r["locus"]
            for r in csv.DictReader(manifest.decode("ascii").splitlines(), delimiter="\t")
        ]
        with tempfile.TemporaryFile(mode="w+t", encoding="ascii") as stream:
            loci = base.feed(
                stream, meta, trees / panel / "topologies.tsv.gz", refs[peer], cases, extras[peer]
            )
            require(loci == expected == order[original], "different numbering")
            with subprocess.Popen([str(counter)], stdin=stream, stdout=subprocess.PIPE) as job:
                try:
                    results, matched = base.read_batches(job.stdout, loci, cases, panel, reference)
                except BaseException:
                    job.terminate()
                    raise
                require(job.wait() == 0, "triplet median counter")
        for (node, q), h in results.items():
            ledger[node, panel, q] = (len(cases[node][-1]), len(loci), h)
        stats[panel] = {
            "cells": info["cells"],
            "units": info["union_registered"],
            "G39_matched": matched,
        }
        print(panel, stats[panel], flush=True)
    require(
        not reference
        and sum(v["cells"] for v in stats.values()) == 310295564
        and len(ledger) == 59950,
        "G41 panel census",
    )
    with base.writer(out / "ledger.tsv.gz", "node panel question units loci sha256") as put:
        for node in chosen:
            for panel in PANELS:
                for q in base.QUESTIONS:
                    put((node, panel, q, *ledger[node, panel, q]))
    (out / "summary.json").write_text(json.dumps(stats, indent=2) + "\n", encoding="ascii")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--study", type=Path, default=Path("study"))
    p.add_argument("--trees", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    with tempfile.TemporaryDirectory() as temp:
        exe = Path(temp) / "median"
        subprocess.run(
            [
                "c++",
                "-O3",
                "-Wall",
                "-Wextra",
                "-std=c++17",
                "-pedantic",
                str(G40 / "ledger.cpp"),
                "-o",
                str(exe),
            ],
            check=True,
        )
        run(args.study, args.trees, args.out, exe)


if __name__ == "__main__":
    main()
