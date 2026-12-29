"""G107. Cost sensitivity after the verified G69 reference withdrawals."""

import argparse
import gzip
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from pathlib import Path

from study.g62.independent import canonical, pareto

from . import ROOT
from .joint_withdrawal import inputs
from .marine_donors import ANCHORS, BLOCK, NODE, UNIT
from .marine_no_borrowing import load, recodings, reload_domains
from .marine_rates import ROOTS, sets, spans, windows
from .systematics import dump, ensure, rows, tsv

HOME = ROOT / "study/g107"
PARENT = "i10-n00080"
CHOICES = {"base": (NODE,), "outside": (PARENT,), "both": (PARENT, NODE)}


def check_joint():
    keys = {
        r["domain"]: tuple(r["owners"].split(","))
        for r in rows(ROOT / "study/g92/results/domains.tsv")
    }
    cases = list(rows(ROOT / "study/g92/results/cases.tsv"))
    ensure(
        len(cases) == 8
        and all(
            keys[r["domain"]] == CHOICES["both" if r["step"] == "5" else "base"]
            and r["domain"].startswith("d4-")
            for r in cases
        ),
        "G92 domains",
    )


def matches(tables, field):
    # Intersect three complete interval partitions on their common rational breakpoints.
    critical = sorted({Fraction(v["lo"]) for line in tables for v in line if v["lo"] == v["hi"]})
    panels = []
    for a, b in zip([Fraction(0), *critical], [*critical, None], strict=True):
        for x, l, h in [(a + 1 if b is None else (a + b) / 2, a, b), *([(b, b, b)] if b else [])]:
            shared = True
            for line in tables:
                cells = [
                    v
                    for v in line
                    if (v["lo"] == v["hi"] and Fraction(v["lo"]) == x)
                    or (Fraction(v["lo"]) < x and (v["hi"] == "inf" or x < Fraction(v["hi"])))
                ]
                ensure(len(cells) == 1, "partition")
                shared &= cells[0][field] == cells[0]["trees"]
            panels.append(
                {"lo": str(l), "hi": "inf" if h is None else str(h), "trees": 1, "q": int(shared)}
            )
    return spans(panels, "q", True)


def compute(chen):
    check_joint()
    frames = dict(reload_domains())
    base = frames["d4"]
    p, a, b, _ = next(v for k, v in pareto.data() if k == ("g40", "strict", ""))
    obs = list(recodings(load(ROOT, chen)))
    cases = []
    ledger = []
    crosses = []
    native = obs[0][2]
    overlap = {u for r in inputs(72, "causes.tsv.gz", "witness") for u in r["units"].split(",")}
    members = set(base.anchors) | {u for group in b.values() for u in group}
    ensure(
        len(members) == 362
        and len(overlap) == 166
        and not overlap.intersection((*ANCHORS, *b[BLOCK], UNIT)),
        "G72 witness overlap",
    )
    print(
        "G72 overlap",
        len(overlap & members),
        Counter(native.get(u) for u in overlap & members),
        flush=True,
    )
    for label, _, states in obs:
        for design, owners in CHOICES.items():
            domains = {k: frozenset(v) for k, v in {**base.options, BLOCK: owners}.items()}
            table = canonical.result((p, a, b, {0: domains}), states)
            group = []
            for root in ROOTS:
                hist = sets(table, root)
                cells = list(windows(design, root, hist))
                group.append(cells)
                for cell in cells:
                    ledger.append(dict(policy=label, **cell))
                record = {
                    "policy": label,
                    "case": design,
                    "root": root,
                    "fronts": len(hist),
                    "windows": len(cells),
                }
                for k in ("allows_0", "allows_1", "allows_2", "only_2"):
                    for q in ("some", "all"):
                        record[q + "_" + k] = spans(cells, k, q == "all")
                cases.append(record)
                if root == "0":
                    tag = {"base": "d4-092", "outside": "d4-080", "both": "d4-080.092"}[design]
                    expected = next(
                        r
                        for r in rows(ROOT / "study/g92/results/results.tsv")
                        if r["domain"] == tag
                        and r["policy"] == label
                        and (label == "native" or r["terminal"] == "?")
                    )
                    ensure(sum(hist.values()) == int(expected["total"]), "G92 population")
                    tally = Counter()
                    for front, n in hist.items():
                        score = min(sum(v) for v in front)
                        winners = tuple(x for x in front if sum(x) == score)
                        tally[score, winners] += n
                    ensure(
                        len(tally) == int(expected["classes"])
                        and tally[6, ((2, 4), (3, 3), (5, 1))] == int(expected["target"]),
                        "G92 scores",
                    )
                del hist
            crosses.append(
                {
                    "policy": label,
                    "case": design,
                    "allows_2": matches(group, "allows_2"),
                    "only_2": matches(group, "only_2"),
                }
            )
            print(crosses[-1], flush=True)
            del table
    data = {
        "summary.tsv": tsv(cases).encode(),
        "joint.tsv": tsv(crosses).encode(),
        "windows.tsv.gz": tsv(ledger).encode(),
    }
    manifest = {k: sha256(v).hexdigest() for k, v in data.items()}
    data["manifest.json"] = dump(manifest).encode()
    return data


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--chen", type=Path, required=True)
    p.add_argument("--out", type=Path)
    args = p.parse_args()
    if args.out:
        args.out.mkdir()
    for k, v in compute(args.chen).items():
        if args.out:
            (args.out / k).write_bytes(gzip.compress(v, mtime=0) if k.endswith(".gz") else v)
        else:
            body = (HOME / "results" / k).read_bytes()
            ensure(v == (gzip.decompress(body) if k.endswith(".gz") else body), k)
