"""Check G74 root contrasts via the upward fixed-rate algorithm used to audit G71."""

import sys
from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
from study.g71.audit import direct
from tibo.marine_projection import coding, ensure, frame, products, rows
from tibo.placement_dp import winners


def main():
    (s,) = (s for (p, l, _), _, s, _ in products() if p == "g40" and l == "strict")
    obs = coding(Path(sys.argv[1]) if len(sys.argv) > 1 else None)
    groups, states, _ = frame(obs)
    raw = HERE / "results"
    rules = defaultdict(lambda: defaultdict(set))
    for r in rows(raw / "rules.tsv"):
        rules[r["profile"]][r["node"]].add((r["x"], r["y"], r["z"]))
    window = defaultdict(list)
    for r in rows(raw / "windows.tsv.gz"):
        window[r["case"], r["root"]].append(r)
    selected = sorted({r["profile"] for r in rows(raw / "summary.tsv")})
    n = 0
    for tag in selected:
        for rate in map(
            Fraction, ("1/2", "1", "3/2", "2", "5/2", "3", "7/2", "4", "5", "7", "8", "15", "16")
        ):
            pair = rate.as_integer_ratio()
            result = direct(s, obs, groups, states, rules[tag], pair)
            for root in ("0", "1", "free"):
                (row,) = (
                    r
                    for r in window[tag, root]
                    if r["lo"] == r["hi"] == str(rate)
                    or Fraction(r["lo"]) < rate
                    and (r["hi"] == "inf" or Fraction(r["hi"]) > rate)
                )
                scale, rem = divmod(int(row["trees"]), sum(result.values()))
                ensure(scale and not rem, "nonuniform distribution")
                freq = Counter()
                for (_, msg), number in result.items():
                    _, vec = winners(msg, root, pair)
                    freq[frozenset(g for _, g, _ in vec)] += scale * number
                for i in range(3):
                    ensure(
                        sum(k for t, k in freq.items() if i in t) == int(row[f"allows_{i}"])
                        and freq[frozenset({i})] == int(row[f"only_{i}"]),
                        "different event count",
                    )
                n += 1
    print("verified", len(selected), n)


if __name__ == "__main__":
    main()
