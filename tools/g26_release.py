"""Rebuild and cross-check the dispute index. Package only certified G26 outputs."""

import argparse
import sys
from collections import Counter
from contextlib import ExitStack
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from tibo.bridge import COLUMNS, DEFAULT, STORED, Audit, check_bytes, execute
from tibo.extensions import LAYERS, Context, Target
from tibo.registry import VIEWS, Registry
from tibo.systematics import ensure, rows, tsv
from tibo.systematics.compare import signature
from tools.archive_panels import pack


def disputed(db):
    all_rows = list(rows(ROOT / "study/g25/results/disputed.tsv.gz"))
    ensure(len(all_rows) == len({r["id"] for r in all_rows}) == 469, "dispute coverage")
    output = {
        r["id"]: {
            key: r[key]
            for key in ("id", "node", "kew_cross", "other_cross", "main", "halves", "g11_pass")
        }
        for r in all_rows
    }
    for layer in LAYERS:
        ctx = Context(db, DEFAULT, Target.load(layer))
        cond = ctx.condition("projected")
        tree, forced = ctx.consensus(cond)
        additions = {v: k for k, v in forced.items()}
        count = Counter()
        for row in all_rows:
            key = row["id"]
            data = output[key]
            ensure((row[layer] == "1") == (key in cond.bounds), "different G25 selection")
            values = {
                "status": "outside_layer",
                "branches": "",
                "ways": "",
                "minimum": "",
                "maximum": "",
                "low": "",
                "high": "",
            }
            if key in cond.bounds:
                ensure(ctx.h.source[key] == row["node"], "G10 claim mismatch")
                b = cond.bounds[key]
                branches = sorted(ctx.display.get(key, []))
                if key in additions:
                    ensure(not branches and b.ways == 1, "unnecessary addition")
                    branches = [additions[key]]
                    state = "unique_new"
                elif branches:
                    state = "historical_unique" if b.ways == 1 else "historical_ambiguous"
                else:
                    ensure(b.ways > 1, "missing unique")
                    state = "partial_only"

                def label(mask, ctx=ctx, key=key):
                    return "tbg" + signature(ctx.reg.expand(ctx.units(key, mask)))

                values = {
                    "status": state,
                    "branches": ",".join(branches),
                    "ways": str(b.ways),
                    "minimum": b.low.bit_count(),
                    "maximum": b.high.bit_count(),
                    "low": label(b.low),
                    "high": label(b.high),
                }
                ensure(all(tree.children.get(u) for u in branches), "missing full group")
            count[values["status"]] += 1
            data.update({layer + "_" + k: v for k, v in values.items()})
        print(layer, dict(count))
    return tsv(output.values()).encode()


def package(db, src, dest):
    with ExitStack() as stack:
        output = execute(db, Audit(stack, compare=src), True)
    for k, v in output.items():
        check_bytes(v, STORED / k)
    paths = {f"{k}.tsv.gz": src / f"{k}.tsv.gz" for k in COLUMNS}
    for view in VIEWS:
        for layer in LAYERS:
            key = f"trees/{view}.{layer}.nwk"
            paths[key] = src / key
    for key in ("raw.json", "newick.json", "summary.tsv", "collisions.tsv"):
        paths[key] = src / key
    paths.update(
        {
            "disputed.tsv": STORED / "disputed.tsv",
            "records.tsv.gz": ROOT / "study/registry/inputs/records.tsv.gz",
            "README.md": STORED.parent / "README.md",
            "NOTICE.md": ROOT / "NOTICE.md",
            "independent/README.md": STORED.parent / "independent/README.md",
            "independent/bridge_theorem.md": STORED.parent / "independent/bridge_theorem.md",
        }
    )
    pack(paths, dest, "TIBO-G26-extensions")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", type=Path)
    ap.add_argument("--tables", type=Path)
    ap.add_argument("--write-index", type=Path, help="write a separate TSV to a new path")
    opt = ap.parse_args()
    if bool(opt.out) != bool(opt.tables):
        ap.error("--tables and --out go together")
    db = Registry()
    data = disputed(db)
    if opt.write_index:
        with opt.write_index.open("xb") as f:
            f.write(data)
    else:
        check_bytes(data, STORED / "disputed.tsv")
    if opt.out:
        package(db, opt.tables, opt.out)


if __name__ == "__main__":
    main()
