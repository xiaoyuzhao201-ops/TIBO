"""G107. Independently count distinct trees at every listed rate and in every open cell."""

import sys
from collections import Counter, defaultdict
from dataclasses import replace
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT))
from study.marine_inputs.inputs import load
from tibo.marine_joint_local import reload_domains
from tibo.resolution_count import reset
from tibo.resolution_unique import distinct, minimal
from tibo.systematics import ensure, rows


def rates(a, b):
    lo = Fraction(a)
    return lo + 1 if b == "inf" else (lo + Fraction(b)) / 2


def audit(chen, folder):
    records = load(ROOT, chen)
    base = dict(reload_domains())["d4"]
    target = next(
        r["block"]
        for r in rows(ROOT / "study/g69/witness/effects.tsv.gz")
        if r["node"] == "i10-n00092"
    )
    pairs = defaultdict(lambda: defaultdict(list))
    saved = defaultdict(list)
    for r in rows(folder / "windows.tsv.gz"):
        k = r["policy"], r["case"]
        pairs[k][rates(r["lo"], r["hi"])].append(r)
        saved[k, r["root"]].append(r)
    labels = {"base": "d4-092", "outside": "d4-080", "both": "d4-080.092"}
    owners = {
        r["domain"]: tuple(r["owners"].split(","))
        for r in rows(ROOT / "study/g92/results/domains.tsv")
    }
    n = 0
    for (policy, case), windows in pairs.items():
        s = replace(base, options={**base.options, target: owners[labels[case]]})
        s.check()
        obs = {}
        for r in records:
            if not r["marine"]:
                continue
            if policy == "direct" and r["material_direct"] != "1":
                continue
            if policy == "no_same_name" and r["match"] == "same_name":
                continue
            value = int(r["marine"])
            ensure(obs.setdefault(r["g27"], value) == value, "state conflict")
        for ratio, matches in windows.items():
            trees = distinct((s, {}), obs, (ratio.numerator, ratio.denominator))
            for row in matches:
                hist = Counter()
                for (_, vectors), count in trees[row["root"]].items():
                    hist[frozenset(g for _, g, _ in vectors)] += count
                expected = {
                    "trees": sum(hist.values()),
                    "min_gain": min(min(k) for k in hist),
                    "max_gain": max(max(k) for k in hist),
                }
                for i in range(3):
                    expected["allows_" + str(i)] = sum(v for k, v in hist.items() if i in k)
                    expected["only_" + str(i)] = hist[frozenset([i])]
                ensure(
                    all(int(row[k]) == v for k, v in expected.items()), f"{policy} {case} {ratio}"
                )
                n += 1
        print(policy, case, len(windows), "distinct ratios checked", flush=True)
        minimal.cache_clear()
        reset()
    origin = {
        r["root"]: r for r in rows(ROOT / "study/g71/results/summary.tsv") if r["case"] == "free"
    }
    for row in rows(folder / "summary.tsv"):
        if row["policy"] == "native" and row["case"] == "base":
            ensure(all(row[k] == v for k, v in origin[row["root"]].items() if k != "case"), "G71")
        group = saved[(row["policy"], row["case"]), row["root"]]
        ensure(
            group[0]["lo"] == "0"
            and group[-1]["hi"] == "inf"
            and int(row["windows"]) == len(group),
            "window range",
        )
        for j, v in enumerate(group):
            ensure(
                (v["lo"] == v["hi"]) == bool(j % 2) and (j == 0 or group[j - 1]["hi"] == v["lo"]),
                "window adjacency",
            )
    print("verified", n, "windows and native G71")


if __name__ == "__main__":
    audit(Path(sys.argv[1]), Path(sys.argv[2]) if len(sys.argv) > 2 else HERE / "results")
