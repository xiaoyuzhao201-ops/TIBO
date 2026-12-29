"""Exact G62 counts, one-gain intervals and independent comparison to the three-cost spectra."""

import argparse
import gzip
import json
import sys
from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2]))
from study.g42.independent.positions import TREATMENTS, labels
from study.g42.independent.scores import COSTS, ROOTS
from study.g62.independent.canonical import result as unique
from study.g62.independent.pareto import STUDY, check, data, read, result, spectra
from study.g62.independent.slices import bound, clipped
from tibo.benchmark import deliver
from tibo.early_decisions import source
from tibo.systematics import dump, tsv

FOLDER = HERE / "trees"
MAIN = HERE.parent / "results"
CASE = "panel layer representative treatment".split()


def fully_checked(folder, files):
    digests = {r["file"]: r for r in read(folder / "manifest.tsv")}
    for f in files:
        body = gzip.decompress((folder / f).read_bytes())
        check(
            body.count(b"\n") == int(digests[f]["rows"]) + 1
            and sha256(body).hexdigest() == digests[f]["sha256"],
            "bad independent structure",
        )


def interval(state, root):
    """Find the best loss count for one gain; rival slopes give inclusive bounds."""
    feasible = {v for i in range(2) if root in ("free", str(i)) for v in state[i]}
    losses = [y for x, y in feasible if x == 1]
    if not losses:
        return None
    best = min(losses)
    low = max([Fraction(0)] + [Fraction(best - y, x - 1) for x, y in feasible if x > 1])
    stop = [Fraction(y - best) for x, y in feasible if x == 0]
    high = min(stop) if stop else None
    if high is not None and (high <= 0 or high < low):
        return None
    return low, high


def encode(pair):
    return (
        ("-", "-")
        if pair is None
        else (str(pair[0]), str(pair[1]) if pair[1] is not None else "inf")
    )


def cumulative(table):
    points = sorted({p for k in table if k for p in k if p})

    def weight(point):
        return sum(
            n for k, n in table.items() if k and k[0] <= point and (k[1] is None or point <= k[1])
        )

    last = Fraction()
    for p in points:
        yield last, p, 0, weight((last + p) / 2)
        yield p, p, 1, weight(p)
        last = p
    yield last, "inf", 0, weight(last + 1)


def pack(structure, obs, measure, floor=0):
    compute = unique if measure == "trees" else result
    if floor:
        counts, amounts = clipped(compute, structure, obs, floor)
    else:
        counts = compute(structure, obs)
        amounts = spectra(counts)
    base = sum(counts.values())
    groups = {}
    for root in ROOTS:
        table = Counter()
        for key, t in counts.items():
            span = interval(key, root)
            check(not floor or not span or span[0] > floor, "interval inside clipped domain")
            table[span] += t
        for a, b in COSTS:
            r = Fraction(a, b)
            mass = sum(
                n for k, n in table.items() if k and k[0] <= r and (k[1] is None or r <= k[1])
            )
            fixed = amounts[root, f"{a}:{b}"]
            check(
                sum(fixed.values()) == base
                and mass
                == sum(
                    k
                    for (v, ops), k in fixed.items()
                    if any(entry.split(",")[1] == "1" for entry in ops.split("|"))
                ),
                "cost-ratio cross-check",
            )
        groups[root] = table
    return {
        "spectra": [
            (root, cost, n, v, k)
            for (root, cost), bucket in sorted(amounts.items())
            for (n, v), k in sorted(bucket.items())
        ],
        "intervals": [
            (root, left, right, table[item])
            for root, table in groups.items()
            for (left, right), item in sorted((encode(k), k) for k in table)
        ],
        "profiles": [
            (root, str(a), str(b), point, n)
            for root, bucket in groups.items()
            for a, b, point, n in cumulative(bucket)
        ],
        "total": base,
        "frontiers": len(counts),
    }


def key_for(structure, obs):
    parent, anchors, blocks, domains = structure
    fixed = [(k, parent[k], tuple(sorted(anchors[k]))) for k in sorted(parent)]
    payload = [(b, tuple(sorted(us))) for b, us in sorted(blocks.items())]
    cases = sorted(
        tuple((b, tuple(sorted(v))) for b, v in sorted(items.items())) for items in domains.values()
    )
    return sha256(
        json.dumps((fixed, payload, cases, sorted(obs.items())), separators=(",", ":")).encode()
    ).hexdigest()


def calculate(chen, scratch=None, reuse=False, measure="trees"):
    check(measure in ("trees", "pairs"), "invalid count unit")
    fully_checked(
        STUDY / "g42/independent/structure", ["anchors.tsv.gz", "blocks.tsv.gz", "targets.tsv.gz"]
    )
    fully_checked(STUDY / "g57/independent", ["domains.tsv.gz"])
    if scratch is not None:
        scratch.mkdir(exist_ok=reuse, parents=True)
    observed = labels(STUDY, chen)
    reusable = {}
    out = defaultdict(list)
    for case, structure in data():
        ntrees = None
        for treatment in TREATMENTS:
            obs = observed[treatment]
            key = key_for(structure, obs)
            floor = bound(case, treatment)
            if floor:
                key = f"from-{floor}-" + key
            if measure == "trees":
                key = "trees-" + key
            if key not in reusable:
                tmp = scratch / (key + ".json.gz") if scratch else None
                if tmp and reuse and tmp.exists():
                    fresh = json.loads(gzip.decompress(tmp.read_bytes()))
                    check(
                        fresh["input"] == key
                        and fresh["digest"] == sha256(dump(fresh["result"]).encode()).hexdigest(),
                        "stale scratch",
                    )
                    summary = fresh["result"]
                else:
                    summary = pack(structure, obs, measure, floor)
                    if tmp:
                        receipt = dict(
                            input=key,
                            result=summary,
                            digest=sha256(dump(summary).encode()).hexdigest(),
                        )
                        with tmp.open("xb") as f:
                            f.write(gzip.compress(dump(receipt).encode(), mtime=0))
                reusable[key] = summary
            row = reusable[key]
            check(ntrees is None or row["total"] == ntrees, "tree count depends on labels")
            ntrees = row["total"]
            tag = dict(zip(CASE, (*case, treatment), strict=True))
            out["summary"].append(
                dict(**tag, **{measure: ntrees}, frontiers=row["frontiers"], floor=floor)
            )
            for root, cost, value, word, n in row["spectra"]:
                out["spectrum"].append(
                    dict(**tag, root=root, cost=cost, score=value, optima=word, **{measure: n})
                )
            for root, a, b, k in row["intervals"]:
                out["intervals"].append(dict(**tag, root=root, lower=a, upper=b, **{measure: k}))
            for root, a, b, p, n in row["profiles"]:
                out["one_gain"].append(
                    dict(**tag, root=root, lower=a, upper=b, point=p, **{measure: n})
                )
        print(*case, len(reusable), len(out["spectrum"]), flush=True)
    return {k + ".tsv.gz": tsv(v) for k, v in out.items()} | {
        "summary.json": dump(
            {
                "version": "g20261227.62",
                "rows": {k: len(v) for k, v in out.items()},
                "unique_inputs": len(reusable),
                "measure": measure,
            }
        )
    }


def compare(folder, primary):
    measure = json.loads(source(folder, "summary.json").read_text())["measure"]
    check(measure in ("trees", "pairs"), "invalid measure")
    keys = CASE + ["root", "cost", "score", "optima"]

    def entries(directory):
        table = {}
        for r in read(source(directory, "spectrum.tsv.gz")):
            k = tuple(r[i] for i in keys)
            check(k not in table and int(r[measure]) > 0, "duplicate outcome class")
            table[k] = int(r[measure])
        return table

    first = entries(folder)
    second = entries(primary)
    if first != second:
        k = next(i for i in sorted(first.keys() | second.keys()) if first.get(i) != second.get(i))
        raise ValueError((k, first.get(k), second.get(k)))
    print("Exact agreement over", len(first), "binary outcome classes for", measure)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--chen", type=Path)
    cli.add_argument("--measure", choices=("trees", "pairs"), default="trees")
    cli.add_argument("--scratch", type=Path, help="new calculation directory, not a release")
    cli.add_argument(
        "--resume",
        action="store_true",
        help="resume an interrupted run of this same program in the same directory",
    )
    cli.add_argument("--out", type=Path)
    cli.add_argument("--compare", type=Path, default=MAIN)
    cli.add_argument("--read", type=Path)
    a = cli.parse_args()
    if a.read:
        compare(a.read, a.compare)
    elif a.chen:
        check(not a.resume or bool(a.scratch), "need scratch to resume")
        tables = calculate(a.chen, a.scratch, a.resume, a.measure)
        print(deliver(a.out or HERE / a.measure, tables, not a.out))
        if not a.out:
            compare(HERE / a.measure, a.compare)
    else:
        cli.error("supply --chen or --read")
