"""G73. Independent literal withdrawal calculation from the observed quartet counts."""

import gzip
from collections import Counter, defaultdict
from csv import DictReader
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parents[1]
OUT = HERE / "results"
KEY = ("version", "panel", "node", "block", "record")


def rows(path):
    with (gzip.open if path.suffix == ".gz" else open)(path, "rt") as f:
        yield from DictReader(f, delimiter="\t")


def key(r, *extra):
    return tuple(r[x] for x in (*KEY, *extra))


def main():
    if not __debug__:
        raise RuntimeError("requires assertions")
    cells = defaultdict(lambda: defaultdict(Counter))
    for r in rows(HERE / "counts/cells.tsv.gz"):
        if not r["AA"]:
            continue
        for i in "ABCU":
            for j in "ABCU":
                cells[key(r), "O"][int(r["position"])][i + j] = int(r[i + j])
    for r in rows(HERE.parent / "g70/results/pairs.tsv.gz"):
        cells[key(r), "I"][int(r["position"])][r["Kew"] + r["Z24"]] += 1
    profiles = {
        key(r, "window", "question", "source"): r for r in rows(OUT / "profiles.tsv")
    }
    limits = {
        key(r, "window", "question", "source", "half"): r
        for r in rows(OUT / "limits.tsv")
    }
    joint = {key(r, "window", "question"): r for r in rows(OUT / "joint.tsv")}
    n = 0
    for r in rows(OUT / "summary.tsv"):
        case = key(r)
        for q in "OI":
            if q == "I" and (case, q) not in cells:
                assert r["I_available"] == "0" and r["K_dual"] == r["Z_dual"] == ""
                continue
            measured = cells[case, q]
            loci = measured.keys()
            if r["window"] == "both":
                loci = loci & cells[case, "I"].keys() & cells[case, "O"].keys()
            assert len(loci) == int(r[q + "_n"])
            observed = joint.pop(key(r, "window") + (q,))
            for a in "ABCU":
                for b in "ABCU":
                    assert sum(measured[i][a + b] for i in loci) == int(observed[a + b])
            for index, source in enumerate(("K", "Z")):
                identity = key(r, "window") + (q, source)
                p = profiles.pop(identity)
                found = []
                for h, num, code in (
                    ("all", "n", "vote"),
                    ("0", "n0", "half0"),
                    ("1", "n1", "half1"),
                ):
                    limit = limits.pop((*identity, h))
                    data = [measured[i] for i in loci if h == "all" or i % 2 == int(h)]
                    assert int(p[num]) == len(data) == int(limit["n"])
                    direction = "mixed"
                    for t in "ABC":
                        seq = [
                            Fraction(
                                sum(v for s, v in entry.items() if s[index] == t),
                                sum(entry.values()),
                            )
                            for entry in data
                        ]
                        total = sum(seq)
                        low = min((total - v) / (len(seq) - 1) for v in seq)
                        assert low == Fraction(limit[t])
                        if low > Fraction(1, 2):
                            direction = t
                        n += 1
                    assert p[code] == direction
                    found.append(direction)
                result = (
                    found[0] if len(set(found)) == 1 and found[0] != "mixed" else ""
                )
                assert result == p["direction"] == r[source + "_" + q]
                if q == "I":
                    assert int(r[source + "_dual"]) == int(
                        r[source + "_O"] in ("B", "C") and result in ("B", "C")
                    )
    assert not (joint or profiles or limits)
    print(n, "withdrawal limits agree")


if __name__ == "__main__":
    main()
