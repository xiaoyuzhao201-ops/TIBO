"""Assemble G11 measurements by exact membership, before assigning any name.

The search, full omission, projected topology and per-locus tests are separate.
The original G11 use of a published-topology exclusion is retained for comparison.
G23 uses a different registration and different acceptance rule.
"""
from collections import defaultdict
from hashlib import sha256
from pathlib import Path
import argparse
import gzip
import json
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from tibo.systematics import rows, ensure, tsv, dump, check_file
from tibo.systematics.compare import signature
from tibo.systematics.genetic import match, project
from tibo.systematics.registry import registered_inputs
from tibo.systematics.tree import Index

PANELS = {"nuclear": ("z24", "z24retained", "z24cut", "z24raw"),
          "chen": ("chen", "chen50"), "onekp": ("onekp", "onekpraw")}
STARTS = ("guided", "average", "nj", "search", "internal", "alternative-1", "alternative-2")


def save(path, text):
    raw = gzip.compress(text.encode(), compresslevel=7, mtime=0)
    with path.open("xb") as f:
        f.write(raw[:9] + b"\xff" + raw[10:])


def half(source, i):
    folder = source / "heldout" / str(i)
    meta = json.loads((folder / "summary.json").read_text())
    result = {}
    for r in rows(folder / "edges.tsv.gz"):
        value = "pass" if int(r["passes_all"]) else (
            "incomplete" if int(r["found"]) != meta["representatives"] else "weak")
        key = r["split_sha256"]
        ensure(result.setdefault(key, value) == value, "tie-dependent membership")
    ensure(len(result) == meta["unique_splits"] and
           sum(v == "pass" for v in result.values()) == meta["robust_heldout"], "invalid half count")
    return result


def collect(source, out):
    scores = source / "scores"
    base = Index(rows(scores / "candidate.tsv.gz"))
    trees, keys, register, _, _ = registered_inputs(base)
    ensure(len(register) == 20475 and set(register) == set(base.tips), "unexpected register")
    targets = [k for k in base.pre if k != base.root and base.children[k]]
    ensure(len(targets) == 20473, "incomplete candidate set")
    meta = json.loads((source / "crown/full/step2/summary.json").read_text())
    ensure(meta["ties"] == "3" and meta["missing_neighbours"] == 0, "changed final fit")
    full = next(rows(source / "omissions/searches.tsv"))
    ensure(int(full["optimum"]) == meta["score"] and full["solutions"] == meta["ties"],
           "fit and omission archive disagree")
    starts = defaultdict(dict)
    for r in rows(scores / "starts.tsv.gz"):
        entry = starts[r["node"]]
        ensure(r["start"] not in entry, "duplicate endpoint")
        entry[r["start"]] = ("-" if not r["edge"] else
                             "P" if r["strict_after_any_one"] == "1" else "W")
    ensure(all(tuple(starts[k]) == STARTS for k in targets), "incomplete starting positions")
    halves = [half(source, i) for i in (0, 1)]
    links = {s: match(keys["kew4"], keys[s]) for s in PANELS}
    projections = {s: project(base, trees[s], links[s]) for s in PANELS}
    votes = defaultdict(dict)
    panels = {}
    for group in PANELS.values():
        for name in group:
            folder = source / "peers" / name
            m = json.loads((folder / "summary.json").read_text())
            ensure(m["base"] == check_file(scores / "candidate.tsv.gz") and
                   m["materials"] == check_file(ROOT / "data/extent/roster.tsv.gz"), "panel drift")
            panels[name] = {k: m[k] for k in ("source", "shared", "genes", "materials", "base", "direct")}
            for r in rows(folder / "evidence.tsv.gz"):
                value = ("sister" if not int(r["direct"]) else "unseen" if not int(r["decisive"])
                         else r["robust"] or "open")
                votes[r["node"]][name] = value
    data = []
    tables = [rows(scores / "evidence.tsv.gz"), rows(source / "omissions/branches.tsv.gz"),
              rows(scores / "directions.tsv.gz")]
    for k, q, omit, direction in zip(targets, *tables, strict=True):
        ensure(q["node"] == k == omit["node"] == direction["node"], "misordered clade measurements")
        samples = list(base.descendants(k))
        mask = sum(1 << (int(s[4:]) - 1) for s in samples)
        ensure(mask.bit_count() == len(samples) and mask.bit_length() <= 20475, "invalid sample positions")
        digest = sha256(mask.to_bytes(2560, "little")).hexdigest()
        uid = "tbc" + signature(register[s] for s in samples)
        sides = "".join(starts[k][s] for s in STARTS)
        data.append(dict(node=k, id=uid, samples=len(samples), split=digest,
                         ties=sides[-2:], endpoints=sides[:-2], forced=omit["forced"],
                         halves=omit["halves"], tenths=omit["tenths"], q1=q["q_ab"], genes=q["decisive"],
                         minimum=q["min_without_one"], local=q["strict_after_any_one"],
                         roots=direction["total"], broken=direction["excluded_by"],
                         train0=halves[0].get(digest,"absent"), train1=halves[1].get(digest,"absent"),
                         **{"tree_" + s: projections[s].get(k, ("unassessed",))[0] for s in PANELS},
                         **{name:votes[k].get(name,"absent") for group in PANELS.values() for name in group}))
    save(out / "measurements.tsv.gz", tsv(data))
    save(out / "tree.tsv.gz", tsv(dict(node=k, parent=base.parent[k], sample=base.records[k]["sample"])
                                   for k in base.pre))
    summary = dict(id="G11-r1", fit={k:meta[k] for k in ("score","total","ties","forced","genes",
                    "clusters","tripartitions","allowed_internal","missing_neighbours","genes_sha256")},
                   starts=STARTS, projection={s:len(v) for s,v in links.items()}, panels=panels,
                   heldout=[json.loads((source / "heldout" / str(i) / "summary.json").read_text())
                            for i in range(2)])
    (out / "inputs.json").write_text(dump(summary),encoding="utf-8")
    paired = []
    for i in range(2):
        first = rows(ROOT / f"data/crossfit/group{i}-heldout.tsv")
        second = rows(source / f"heldout/{i}/heldout.tsv")
        for a, b in zip(first, second, strict=True):
            ensure((a["locus"],a["total"]) == (b["locus"],b["total"]), "held-out panel mismatch")
            paired.append(dict(training_fold=i,locus=a["locus"],total=a["total"],
                               g10=a["shared"],g11=b["shared"]))
    (out / "heldout.tsv").write_text(tsv(paired),encoding="utf-8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    args.out.mkdir(parents=True)
    collect(args.archive, args.out)
