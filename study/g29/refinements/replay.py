"""G29. Reconstruct the binary equal-cost results from public trees and the user's Chen archive."""

import argparse
import csv
import gzip
import hashlib
import io
import json
import sys
from collections import Counter, defaultdict
from functools import lru_cache
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path("study/marine_inputs").resolve()))
import parsimony as dp
from inputs import load

FOCAL = {"tbm014958", "tbm009509"}
ROOTS = (0, 1, None)
TREATMENTS = ("native", "masked", "one")


def check(ok, reason):
    if not ok:
        raise ValueError(reason)


def tab(cols, rows):
    out = io.StringIO()
    w = csv.writer(out, delimiter="\t", lineterminator="\n")
    w.writerow(cols.split())
    w.writerows(rows)
    return out.getvalue().encode("ascii")


def numbers(indices):
    return ",".join(map(str, sorted(indices)))


def structure(view, items, values, treatment):
    seen = set()
    used = set()
    parents = {}
    grouped = defaultdict(list)
    tips = {}
    conflicts = affected = 0
    for r in items:
        i, j = r["id"], r["parent"]
        check(
            i not in parents and (j in parents if j else not parents), ("tree", view, i)
        )
        parents[i] = j
        if j:
            grouped[j].append(i)
        if not r["unit"]:
            check(not r["records"] and not r["coding"], "unlabeled internal")
            continue
        records = set(r["records"].split(","))
        coding = set(r["coding"].split(","))
        check(
            records <= values.keys()
            and coding <= values.keys()
            and not records & seen
            and not coding & used,
            "record universe",
        )
        seen.update(records)
        used.update(coding)
        if coding & FOCAL:
            affected += 1
            check((coding & FOCAL) == coding and records <= FOCAL, "focal union")
        labels = {values[z] for z in coding} - {""}
        if coding & FOCAL:
            if treatment == "masked":
                labels = set()
            if treatment == "one":
                labels = {"1"}
        conflicts += len(labels) > 1
        tips[i] = int(next(iter(labels))) if len(labels) == 1 else "?"
    check(affected <= 1 and set(tips) == set(parents) - set(grouped), "topology")
    counts = Counter(tips.values())
    nodes = {}
    for k in reversed(parents):
        if k in tips:
            nodes[k] = tips[k]
        else:
            nodes[k] = tuple(sorted((nodes[z] for z in grouped[k]), key=repr))
    return nodes[next(iter(parents))], (
        len(tips),
        counts[0],
        counts[1],
        counts["?"],
        conflicts,
        affected,
    )


@lru_cache(maxsize=200)
def evaluate(tree):
    w = dp.profile(tree)
    check(
        w == dp.profile(tree, use_star=False, method="counted"),
        "alternative terminal decomposition",
    )
    classes, forced = dp.extrema_profile(tree)
    free = min(v[0] for v in classes.values()), max(v[1] for v in classes.values())
    ans = {}
    for root in ROOTS:
        raw = dp.merge(w[0], w[1], w[4], w[5]) if root is None else w[6 + root]
        vectors = {s: sorted(g for g, _ in dp.unpack(s, mask)) for s, mask in raw}
        lower, upper = free if root is None else forced[root]
        hard, h = dp.minimum(tree, root)
        joint, j = dp.minimum(tree, root, True)
        check(
            joint == lower == min(vectors) and upper == max(vectors) and upper <= hard,
            "cost bounds",
        )
        check(vectors[joint] == sorted(g for g, _ in j), "joint ties")
        ans[root] = (
            (
                hard,
                numbers(g for g, _ in h),
                joint,
                numbers(g for g, _ in j),
                upper,
                sum(map(len, vectors.values())),
            ),
            vectors,
        )
    return ans


def run(path, archive):
    data = load(Path("."), archive)
    labels = {r["record"]: r["marine"] for r in data}
    check(
        len(data) == len(labels) == 576
        and set(labels.values()) <= {"", "0", "1"}
        and all(labels[x] == "0" for x in FOCAL),
        "coding",
    )
    views = defaultdict(list)
    with gzip.open(path, "rt", encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            views[r["view"]].append(r)
    check(len(views) == 39, "view register")
    totals = []
    spectra = []
    for view, items in views.items():
        print(view, flush=True)
        for treatment in TREATMENTS:
            tree, meta = structure(view, items, labels, treatment)
            result = evaluate(tree)
            for root in ROOTS:
                k = [view, treatment, "free" if root is None else root]
                scores, records = result[root]
                totals.append([*k, *meta, *scores])
                for cost, gains in records.items():
                    spectra.append([*k, cost, numbers(gains)])
    report = tab(
        "view treatment root leaves zero one unknown conflicts affected hard hard_gains joint joint_gains worst vectors",
        totals,
    )
    records = tab("view treatment root cost gains", spectra)
    hashes = {
        k: hashlib.sha256(v).hexdigest()
        for k, v in [
            ("nodes.tsv", gzip.decompress(path.read_bytes())),
            ("spectra.tsv", records),
            ("summary.tsv", report),
        ]
    }
    print(
        "rows",
        len(totals),
        len(spectra),
        "profiles",
        evaluate.cache_info().currsize,
        flush=True,
    )
    return {
        "summary.tsv": report,
        "spectra.tsv.gz": records,
        "hashes.json": (json.dumps(hashes, indent=2, sort_keys=True) + "\n").encode(),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("nodes", type=Path)
    parser.add_argument("chen", type=Path)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    data = run(args.nodes, args.chen)
    if args.output:
        args.output.mkdir(exist_ok=True, parents=True)
    for k, v in data.items():
        if args.output:
            (args.output / k).write_bytes(
                gzip.compress(v, mtime=0) if k.endswith(".gz") else v
            )
        else:
            raw = Path(__file__).with_name(k).read_bytes()
            check(
                v == (gzip.decompress(raw) if k.endswith(".gz") else raw),
                ("result mismatch", k),
            )
    if not args.output:
        print("verified all refinement tables")


if __name__ == "__main__":
    main()
