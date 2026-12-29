"""Direct graph-distance check on all observed native quintets."""

import argparse
from collections import Counter, defaultdict
from pathlib import Path

from study.g82.independent.trees import matrix, triple
from tibo.early_decisions import source
from tibo.legacy_outer_counts import PANELS, STUDY
from tibo.published_panels import numerical
from tibo.quartet_rows import integers
from tibo.systematics import ensure, rows


def replay(trees):
    pool = {
        int(r["right"])
        for r in rows(source(STUDY / "g27/g23/inputs", "matching.tsv.gz"))
        if r["peer"] == "nuclear" and r["policy"] == "same_unit"
    }
    refs = defaultdict(set)
    pairs = {}
    for r in rows(source(STUDY / "g67/counts", "quartets.tsv.gz")):
        refs[r["node"]].update(int(r[k]) for k in "LRC")
        if r["vote"]:
            pairs[r["panel"], int(r["position"]), r["node"], r["record"], r["R"]] = r
    by_marker = defaultdict(list)
    for r in rows(source(STUDY / "g85/counts", "observed.tsv.gz")):
        k = r["panel"], int(r["position"]), r["node"], r["record"], r["R"]
        prior = pairs.pop(k)
        ensure(all(prior[c] == r[c] for c in prior if c != "missing"), "G67 pairing")
        by_marker[k[:2]].append(r)
    ensure(not pairs, "lost I pair")
    total = 0
    for p in PANELS:
        for i, (gene, raw) in enumerate(numerical(trees, p)):
            if i % 100 == 0:
                print(p, i, flush=True)
            batch = by_marker.pop((p, i), [])
            if not batch:
                continue
            m = matrix(integers(raw))
            for r in batch:
                read, seen = triple(m, *(int(r[c]) for c in "LReC"))
                counts = Counter(read(d) for d in pool - refs[r["node"]] if d in seen)
                ensure(
                    r["locus"] == gene
                    and all(r["vote"] == t[0] for t in counts)
                    and counts == {s[:3]: int(s[4:]) for s in r["counts"].split(",")},
                    "G85 graph distance mismatch",
                )
                total += counts.total()
    ensure(not by_marker, "missed marker")
    print(total, "native matched quintets")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--trees", type=Path, required=True)
    replay(p.parse_args().trees)
