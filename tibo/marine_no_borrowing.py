"""G83. Remove by-name transfers before grouping, then vary one terminal."""

import argparse
from collections import Counter
from pathlib import Path

from study.marine_inputs.inputs import coding, load

from . import ROOT
from .character import compact
from .marine_joint import restored
from .marine_joint_local import UNIT, reload_domains
from .systematics import ensure, rows, tsv

HOME = ROOT / "study/g83"


def recodings(records):
    for label, kept in [
        ("native", records),
        ("no_same_name", [r for r in records if r["match"] != "same_name"]),
        ("direct", [r for r in records if r["match"] in ("author_sample", "shared_run")]),
    ]:
        states = {
            r["unit"]: int(r["state"])
            for r in coding(kept, "g27")
            if r["field"] == "marine" and r["scope"] == "all"
        }
        ensure(states.get(UNIT) == (1 if label == "native" else None), "changed endpoint")
        yield label, sum(r["marine"] != "" for r in kept), states


def preferences(h):
    # Opposite terminal assignment costs exactly one more if the optimum is unique at this tip.
    mass = {sum(c.values()) for c in h.values()}
    ensure(len(mass) == 1, "different tree weights")
    n = mass.pop()
    scores = {k: sum(s * v for (s, _), v in c.items()) for k, c in h.items()}
    zero = scores["1"] - scores["?"]
    one = scores["0"] - scores["?"]
    ensure(min(zero, one, n - zero - one) >= 0, "unexpected score gap")
    return {"total": n, "only0": zero, "only1": one, "either": n - zero - one}


def calculate(chen):
    groups = list(recodings(load(ROOT, chen)))
    domains = dict(reload_domains())
    saved = {"d4": Counter(), "d5": Counter()}
    for r in rows(ROOT / "study/g77/results/spectrum.tsv"):
        if r["profile"] in saved and r["measure"] == "trees" and r["root"] == "0":
            saved[r["profile"]][int(r["score"]), r["optima"]] = int(r["count"])
    reference = saved["d5"].keys() - saved["d4"].keys()
    ensure(len(reference) == 23, "G77 support")
    census = []
    spectrum = []
    summaries = []
    endpoint = []
    for label, num, states in groups:
        print(label, num, len(states), sum(states.values()), flush=True)
        census.append(
            {
                "policy": label,
                "records": num,
                "zero": len(states) - sum(states.values()),
                "one": sum(states.values()),
                "unknown": 362 - len(states),
            }
        )
        hist = {d: {} for d in saved}
        for value in ("1",) if label == "native" else ("?", "0", "1"):
            obs = {**states} if value == "?" else {**states, UNIT: int(value)}
            key = {"policy": label, "terminal": value}
            for tag, baseline in saved.items():
                raw = restored(domains[tag], obs, "trees")["0"]
                h = Counter({(s, compact(v)): n for (s, v), n in raw.items() if n})
                ensure(
                    sum(h.values()) == sum(baseline.values())
                    and (label != "native" or h == baseline),
                    "different weights",
                )
                hist[tag][value] = h
                spectrum.extend(
                    dict(**key, profile=tag, score=s, optima=v, count=n)
                    for (s, v), n in sorted(h.items())
                )
            a, b = (hist[d][value].keys() for d in ("d4", "d5"))
            ensure(a <= b, "lost tree classes")
            summaries.append(
                dict(
                    **key,
                    d4=len(a),
                    d5=len(b),
                    extra=len(b - a),
                    original_d4=len(a & reference),
                    original_extra=len((b - a) & reference),
                )
            )
            print(summaries[-1], flush=True)
        if label != "native":
            for tag, h in hist.items():
                endpoint.append(dict(policy=label, profile=tag, **preferences(h)))
    return {
        "census": census,
        "spectrum": spectrum,
        "comparisons": summaries,
        "preferences": endpoint,
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--chen", required=True, type=Path)
    p.add_argument("--out", type=Path)
    args = p.parse_args()
    if args.out:
        args.out.mkdir()
    for name, table in calculate(args.chen).items():
        if args.out:
            (args.out / (name + ".tsv")).write_text(tsv(table))
        else:
            ensure(tsv(table) == (HOME / "results" / (name + ".tsv")).read_text(), name)
