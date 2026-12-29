"""G95. Test paired replacements on Kew 3.0, keeping each tree and reference pair fixed."""

import argparse
from collections import Counter
from hashlib import sha256
from itertools import product
from pathlib import Path

from . import ROOT
from .kew3 import META, E, S, bridge, release_rows
from .optional_scores import HALVES, classify
from .quartet_rows import integers, leaves
from .seagrass_reference_byqm import BYQM, K3, cuts, direction, regions
from .systematics import dump, ensure, rows, tsv

HOME = ROOT / "study/g95"
OTHER = 8085
MODES = {"base": (S, BYQM), "change_L": (E, BYQM), "change_e": (S, OTHER), "both": (E, OTHER)}


def coverage():
    right, side = regions()
    old = bridge()
    matches = {
        (r["peer"], r["policy"], int(r["left"])): r["right"]
        for r in rows(ROOT / "study/g27/g23/inputs/matching.tsv.gz")
    }
    meta = {int(r["row"]): r for r in rows(META / "audit.tsv.gz") if r["release"] == "3"}
    result = []
    for arm, tips in [("R", right), ("C", side), ("L", {S, E}), ("e", {BYQM, OTHER})]:
        for t in sorted(tips):
            r = meta[t]
            ensure(
                r["terminal"] == "unique" and r["id_multiple"] == r["reused"] == "0",
                "duplicate Kew record",
            )
            g = old.get(t, "")
            z = matches.get(("nuclear", "literal_runs", g), "")
            c = matches.get(("chen", "same_unit", g), "")
            if t == BYQM:
                z, c = "9239", "55"
            result.append(
                {"arm": arm, "k3": t, "source": r["identifier"], "g10": g, "z24": z, "chen": c}
            )
    ensure(meta[OTHER]["identifier"] == "ERR4179985", "replacement")
    ensure(all(r["z24"] for r in result if r["arm"] in ("R", "C")), "Z24 coverage")
    return result


def score(tree, r, c):
    present = leaves(tree)
    parts = cuts(tree)
    hist = {k: Counter() for k in MODES}
    patterns = Counter()
    for x, y in product(r & present, c & present):
        calls = ""
        for mode, (l, e) in MODES.items():
            if {l, e} <= present:
                vote = direction(parts, l, x, e, y)
                hist[mode][vote] += 1
                calls += vote
        if len(calls) == 4:
            patterns[calls] += 1
    return hist, patterns


def compute():
    registration = coverage()
    cases = {}
    for batch in ("full", "without_chen_links"):
        cases[batch] = [
            {
                r["k3"]
                for r in registration
                if r["arm"] == arm and (batch == "full" or not r["chen"])
            }
            for arm in ("R", "C")
        ]
    ensure(cases["without_chen_links"] == [{2825}, {2805, 10115}], "restricted references")
    labels = {str(r["k3"]).encode(): r["k3"] for r in registration}
    ledgers = []
    patterns = []
    for i, locus, raw in release_rows(K3):
        tree = integers(raw, labels)
        present = leaves(tree)
        for batch, (right, side) in cases.items():
            head = {"batch": batch, "position": i - 1, "locus": locus}
            hist, paired = score(tree, right, side)
            for pattern, n in sorted(paired.items()):
                patterns.append(dict(**head, pattern=pattern, count=n))
            for mode, (l, e) in MODES.items():
                n = sum(hist[mode].values())
                ensure(
                    n == int({l, e} <= present) * len(right & present) * len(side & present),
                    "missing arm",
                )
                ledgers.append(
                    dict(
                        **head,
                        mode=mode,
                        nL=int(l in present),
                        ne=int(e in present),
                        nR=len(right & present),
                        nC=len(side & present),
                        joint=int(bool(paired)),
                        **{k: hist[mode][k] for k in "ABCU"},
                    )
                )
    grades = []
    details = []
    for batch, mode, scope in product(cases, MODES, ("own", "joint")):
        entries = []
        for r in ledgers:
            if (
                r["batch"] == batch
                and r["mode"] == mode
                and r["position"] >= 0
                and (scope == "own" or r["joint"])
            ):
                counts = tuple(r[k] for k in "ABCU")
                if sum(counts):
                    entries.append((r["position"], r["locus"], counts))
        summary, parts = classify(entries)
        key = {"batch": batch, "mode": mode, "scope": scope}
        grades.append(dict(**key, **summary))
        for half, part in zip(HALVES, parts, strict=True):
            details.append(dict(**key, half=half, **part))
    files = {}
    for name, data in [
        ("references", registration),
        ("ledger", ledgers),
        ("patterns", patterns),
        ("grades", grades),
        ("details", details),
    ]:
        files[name + ".tsv"] = tsv(data).encode()
    files["manifest.json"] = dump({k: sha256(v).hexdigest() for k, v in files.items()}).encode()
    return files


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    if args.out:
        args.out.mkdir()
    for name, data in compute().items():
        if args.out:
            (args.out / name).write_bytes(data)
        else:
            ensure(data == (HOME / "results" / name).read_bytes(), name)
