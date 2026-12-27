"""Audit published Kew 4.0 branch summaries only. No tree inference or reorientation."""
from collections import Counter, defaultdict
import csv
import gzip
import json
from math import fsum, isfinite
from pathlib import Path

DATA = Path(__file__).resolve().parents[1] / "data" / "kew4"
FOCUS = "k4-n00233"


def table(stem):
    with gzip.open(DATA / (stem + ".tsv.gz"), "rt", encoding="utf-8", newline="") as src:
        yield from csv.DictReader(src, delimiter="\t")


def conditional_pp(scores, steps=8192):
    """Independent midpoint integral at the focal edge only, Yule lambda=0.5."""
    total = fsum(scores)
    # Integrate theta**f * ((1-theta)/2)**(total-f) on [1/3, 1].
    # Common constants cancel in normalization. Only intended for these three scores.
    grid = [(1 + (2*i+1)/steps) / 3 for i in range(steps)]
    masses = [fsum(t**f * ((1-t)/2)**(total-f) for t in grid) for f in scores]
    return [m/fsum(masses) for m in masses]


def audit():
    rows = list(table("kew4"))
    children = defaultdict(list)
    for row in rows:
        children[row["parent"]].append(row["id"])
    families = {r["sample"]: r["family"] for r in table("kew4_samples")}
    groups = {}
    for row in reversed(rows):
        key = row["id"]
        if row["sample"]:
            groups[key] = Counter([families[row["sample"]]])
        else:
            lnode, rnode = children[key]
            groups[key] = groups[lnode] + groups[rnode]

    edges = [r for r in rows if r["scope"] == "internal"]
    counts = Counter(internal=len(edges), weighted_higher=0, iv_higher=0)
    max_error = Counter()
    extreme = []
    fields = ("q1", "q2", "q3", "pp1", "pp2", "pp3", "f1", "f2", "f3",
              "localPP", "astral_iv", "wastral")
    result = {"counts": counts, "max_abs_error": max_error, "abs_gap_ge_0.90": extreme}
    for row in edges:
        key = row["id"]
        if not row["pp1"]:
            counts["no_label"] += 1
            continue
        counts["detailed"] += 1
        values = {k: float(row[k]) for k in fields if row[k]}
        q, pp, f = ([values[k + i] for i in "123"] for k in ("q", "pp", "f"))
        if not all(isfinite(x) for x in q + pp + f):
            raise ValueError(key)
        counts["negative_q_or_f"] += min(q + f) < 0
        counts["alternative_exceeds_q1"] += max(q[1:]) > q[0]
        counts["iv_zero_pp1_positive"] += values["astral_iv"] == 0 < pp[0]
        errors = dict(q_sum=abs(fsum(q)-1), pp_sum=abs(fsum(pp)-1),
                      q_from_f=max(abs(x-y/fsum(f)) for x, y in zip(q, f)),
                      localPP=abs(pp[0]-values["localPP"]),
                      astral_iv=abs(pp[0]-values["astral_iv"]))
        for k, e in errors.items():
            max_error[k] = max(max_error[k], e)
        if key == FOCUS:
            sides = children[key] + [c for c in children[row["parent"]] if c != key]
            result["focus"] = dict(id=key, published=values, total_f=fsum(f),
                                   pp_from_printed_f=conditional_pp(f),
                                   pp_refined=conditional_pp(f, 65536),
                                   left_right_sister=[(c, groups[c]) for c in sides])
        w = values.get("wastral")
        if w is None or not isfinite(w):
            counts["missing_weighted_with_details"] += 1
            continue
        counts["paired"] += 1
        if abs(w - pp[0]) >= 0.9:
            counts["weighted_higher" if w > pp[0] else "iv_higher"] += 1
            counts["gap_and_alternative_exceeds_q1"] += max(q[1:]) > q[0]
            extreme.append([key, w, pp[0], *q])
    if "focus" not in result or max_error["astral_iv"] > 0.005001 or max_error["localPP"]:
        raise ValueError("Check Kew release or node registration")
    return result


if __name__ == "__main__":
    print(json.dumps(audit(), ensure_ascii=False, indent=2, allow_nan=False))
