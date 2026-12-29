"""G83. Independently regroup, count from the first split, and test score thresholds."""

import sys
from collections import Counter, defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT))
from study.g40.constraints.history import check, read
from study.g41.constraints.audit import FOCUS
from study.g42.independent.scores import select
from study.g62.independent import canonical, pareto
from study.g62.independent.slices import restrict
from study.marine_inputs.inputs import load


def independently(shape, domain, obs):
    parent, anchors, blocks, _ = shape
    hidden = sorted(
        b for b, v in blocks.items() if len(v) == 1 and v[0] not in obs and FOCUS in domain[b]
    )
    check(len(hidden) >= 2 and len({domain[b] for b in hidden}) == 1, "mobile singleton")

    def run(skip):
        keep = {b: v for b, v in blocks.items() if b not in skip}
        raw = canonical.result((parent, anchors, keep, {0: {b: domain[b] for b in keep}}), obs)
        tally = Counter()
        for profile, n in raw.items():
            tally[select(profile)["0", "1:1"]] += n
        return tally

    base = run(set(hidden))
    one = run(set(hidden[1:]))
    slots, rem = divmod(sum(one.values()), sum(base.values()))
    check(slots > 1 and rem == 0, "insertion ratio")
    # For each newly added leaf, ordinary insertion reproduces the preceding histogram.
    # A new root always gives the first stem histogram, scaled by all prior insertions.
    stem = {k: one[k] - (slots - 1) * base[k] for k in one.keys() | base.keys()}
    check(min(stem.values()) >= 0, "stem")
    factor = 1
    for i in range(len(hidden)):
        for k, v in stem.items():
            base[k] = base[k] * (slots + 2 * i - 1) + factor * v
        factor *= slots + 2 * i
    return +base


def thresholds(scores):
    check(len({sum(v.values()) for v in scores.values()}) == 1, "cohort size")

    def le(k, t):
        return sum(n for (s, _), n in scores[k].items() if s <= t)

    a = b = c = 0
    for t in sorted({s for s, _ in scores["?"]}):
        n = le("?", t) - le("?", t - 1)
        low = le("?", t) - le("1", t)
        high = le("?", t) - le("0", t)
        check(min(low, high, n - low - high) >= 0, "terminal margins")
        a += low
        b += high
        c += n - low - high
    return a, b, c


def verify(chen):
    records = load(ROOT, chen)
    target = next(r["g27"] for r in records if r["record"] == "tbm000134")
    expected = defaultdict(Counter)
    for r in read(HERE / "results/spectrum.tsv"):
        expected[r["policy"], r["profile"], r["terminal"]][int(r["score"]), r["optima"]] = int(
            r["count"]
        )
    pref = {
        (r["policy"], r["profile"]): tuple(int(r[k]) for k in ("only0", "only1", "either"))
        for r in read(HERE / "results/preferences.tsv")
    }
    shape = next(v for (p, l, rep), v in pareto.data() if p == "g40" and l == "strict" and not rep)
    for tag in ["d4", "d5"]:
        d = {
            r["block"]: frozenset(r["owners"].split(","))
            for r in read(HERE.parent / "g77/results/domains.tsv")
            if r["profile"] == tag
        }
        for policy in ("native", "no_same_name", "direct"):
            states = {}
            for r in records:
                if not r["marine"]:
                    continue
                if policy == "no_same_name" and r["match"] == "same_name":
                    continue
                if policy == "direct" and r["material_direct"] != "1":
                    continue
                u, v = r["g27"], int(r["marine"])
                check(states.setdefault(u, v) == v, "conflicting states")
            scores = {}
            for x in "1" if policy == "native" else "?01":
                if x != "1" or policy != "native":
                    states.pop(target, None)
                    if x != "?":
                        states[target] = int(x)
                scores[x] = independently(shape, d, states)
                check(scores[x] == expected.pop((policy, tag, x)), f"{policy} {tag} {x}")
            if policy != "native":
                check(thresholds(scores) == pref.pop((policy, tag)), "margin mismatch")
            print(tag, policy, "verified", flush=True)
    check(not expected and not pref, "unchecked rows")


if __name__ == "__main__":
    with restrict(1, 1, True):
        verify(Path(sys.argv[1]))
