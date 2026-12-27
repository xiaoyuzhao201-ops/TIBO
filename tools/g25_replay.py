"""Recount the G25 nearest-exterior scopes from published numeric panels."""

import argparse
import sys
from collections import defaultdict
from pathlib import Path
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from tibo.exterior import G25
from tibo.systematics import check_file, dump, ensure, rows
from tools.g23_replay import TAXA, compile_worker, plans, run, source


def matrix(inputs):
    pairs, queries, positive = defaultdict(list), defaultdict(list), {}
    for r in rows(inputs / "matching.tsv.gz"):
        pairs[r["peer"], r["policy"]].append((int(r["left"]), int(r["right"])))
    for r, m in zip(rows(inputs / "comparisons.tsv.gz"), rows(inputs / "matrix.tsv.gz"), strict=True):
        code = r["test"]
        key = r["peer"], r["policy"]
        ensure(
            code == m["test"] and code not in positive and m["mode"] in ("include", "exclude"),
            "test order",
        )
        positive[code] = m["mode"] == "include"
        n = len(pairs[key])
        arms = tuple([int(i) for i in m[col].split(",") if i] for col in ("x", "z", "y", "d"))
        ensure([len(v) for v in arms[:3]] == [int(r[k]) for k in ("x", "z", "y")], "region sizes")
        size = len(arms[3]) if positive[code] else n - sum(map(len, arms))
        ensure(size == int(r["d"]) and n == int(r["n"]), "wrong exterior")
        queries[key].append((code, arms))
    ensure(queries.keys() == pairs.keys() and len(positive) == 9294, "incomplete roster")
    return pairs, queries, positive


def main(inputs, trees, out):
    out.mkdir(parents=True, exist_ok=False)
    pairs, queries, positive = matrix(inputs)
    meta = {
        "inputs": check_file(inputs / "manifest.json"),
        "panels": {k: check_file(source(trees, k)) for k in TAXA},
        "trials": [],
    }
    with TemporaryDirectory() as stage:
        tmp = Path(stage)
        binary = tmp / "count"
        compile_worker(binary)
        for (peer, policy), tests in queries.items():
            for mode, side in plans(peer):
                if mode != "main":
                    continue
                info = run(
                    binary,
                    trees,
                    peer,
                    policy,
                    pairs[peer, policy],
                    tests,
                    mode,
                    side,
                    out,
                    tmp,
                    positive,
                )
                meta["trials"].append(
                    {"peer": peer, "policy": policy, "profile": mode, "side": side, **info}
                )
    (out / "trials.json").write_text(dump(meta), encoding="utf-8")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--inputs", type=Path, default=G25 / "inputs")
    p.add_argument("--trees", type=Path, default=ROOT / "data")
    p.add_argument("--output", type=Path, required=True)
    args = p.parse_args()
    main(args.inputs, args.trees, args.output)
