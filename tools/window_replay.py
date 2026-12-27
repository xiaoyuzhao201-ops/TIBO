"""Recount G31 with the G27 registrations and separately visible material per study."""

import argparse
import json
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from tibo.registry import verify_files
from tibo.systematics import check_file, dump, ensure
from tools.g23_replay import compile_worker, run, source
from tools.g25_replay import matrix

INPUTS = ROOT / "study/g27/g25/inputs"
POLICIES = {"same_unit": (8124, 4541), "literal_runs": (7273, 1975)}


def main(trees, out):
    verify_files(INPUTS, ["comparisons.tsv.gz", "contexts.tsv.gz", "matching.tsv.gz", "matrix.tsv.gz"])
    pairs, queries, positive = matrix(INPUTS)
    files = {k: check_file(source(trees, k)) for k in ("loci", "z24-loci")}
    wanted = {
        r["panel"]: r["gzip_sha256"]
        for r in map(json.loads, (ROOT / "study/topologies/sources.jsonl").read_text().splitlines())
        if r["panel"] in files
    }
    ensure(files == wanted, "unexpected numeric trees")
    meta = {"inputs": check_file(INPUTS / "manifest.json"), "panels": files, "trials": []}
    out.mkdir(parents=True, exist_ok=False)
    with TemporaryDirectory() as stage:
        tmp = Path(stage)
        binary = tmp / "count"
        compile_worker(binary)
        for policy, sizes in POLICIES.items():
            key = ("nuclear", policy)
            tests = queries[key]
            ensure((len(pairs[key]), len(tests)) == sizes, "registration size")
            for side in ("left", "right"):
                record = run(binary, trees, *key, pairs[key], tests, "main", side, out, tmp, positive)
                meta["trials"].append(
                    dict(peer=key[0], policy=policy, profile="main", side=side, **record)
                )
    (out / "trials.json").write_text(dump(meta), encoding="utf-8")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--trees", type=Path, required=True)
    p.add_argument("--output", type=Path, required=True)
    args = p.parse_args()
    main(args.trees, args.output)
