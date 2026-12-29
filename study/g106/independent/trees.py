"""Verify all four-record joint bins directly by graph distance."""

import argparse
from collections import Counter, defaultdict
from pathlib import Path

from study.g82.independent.trees import matrix, triple
from tibo.published_panels import numerical
from tibo.quartet_rows import integers
from tibo.systematics import rows

ROOT = Path(__file__).resolve().parents[2]


def check(trees):
    pool = {
        int(r["right"])
        for r in rows(ROOT / "g27/g23/inputs/matching.tsv.gz")
        if r["policy"] == "same_unit" and r["peer"] == "nuclear"
    }
    tips = [8594, 8597, 8596, 8595]
    markers = defaultdict(dict)
    refs = defaultdict(set)
    for r in rows(ROOT / "g67/counts/quartets.tsv.gz"):
        if int(r["e"]) not in tips:
            continue
        refs[r["node"]].update(int(r[k]) for k in "LRC")
        if r["vote"]:
            markers[r["panel"], int(r["position"])][r["node"], r["R"]] = None
    for r in rows(ROOT / "g106/counts/observed.tsv.gz"):
        b = markers[r["panel"], int(r["position"])]
        k = r["node"], r["R"]
        assert b[k] is None
        b[k] = r
    visits = 0
    for panel in sorted({p for p, _ in markers}):
        for i, (locus, tree) in enumerate(numerical(trees, panel)):
            if i % 100 == 0:
                print(panel, i, flush=True)
            all_rows = markers.pop((panel, i), {})
            if not all_rows:
                continue
            m = matrix(integers(tree))
            for r in all_rows.values():
                assert locus == r["locus"]
                l, c, q = (int(r[t]) for t in "LCR")
                seen = m(l)
                f = [triple(m, l, q, e, c)[0] if e in seen else None for e in tips]
                bins = Counter(
                    "".join(fn(d) if fn else "---" for fn in f)
                    for d in pool - refs[r["node"]]
                    if d in seen
                )
                assert bins == {v[:12]: int(v[13:]) for v in r["counts"].split(",")}
                visits += bins.total()
    assert not markers
    print(visits, "reference contexts verified")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--trees", type=Path, required=True)
    check(p.parse_args().trees)
