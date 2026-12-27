"""Look up every clade from a historical fit in the corresponding other registry."""

import argparse
import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from tibo.benchmark import deliver
from tibo.registry import ARCHIVE, FITS, REGISTRATIONS, Registry
from tibo.systematics import dump, ensure


def compare(db, fit, left):
    right = next(p for p in REGISTRATIONS if p != left)
    source = left + "_" + fit
    target = right + "_" + fit
    other = db.registration(target)
    same = set(db.views[target])
    tree = db.tree(target)
    for k in db.views[source]:
        rec = db.groups[k]
        r = {"status": "exact", "mrca": k, "extra_units": 0} if k in same else other.inspect(tree, rec)
        ensure((r["status"] == "exact") == (k in same), "wrong full-set identity")
        out = {"model": fit, "from": left, "to": right, "group": k, "records": len(rec)}
        for name in (
            "status",
            "mrca",
            "extra_units",
            "count",
            "unit",
            "inside",
            "outside",
            "branch",
            "intersection",
            "target_only",
            "other_only",
        ):
            value = r.get(name, "")
            out[name] = ",".join(value) if isinstance(value, list) else value
        yield out


def products(db):
    data = []
    totals = {}
    for fit in FITS:
        c = {}
        for p in REGISTRATIONS:
            checks = list(compare(db, fit, p))
            data += checks
            c[p] = dict(sorted(Counter(row["status"] for row in checks).items()))
        ensure(c["previous"]["exact"] == c["expanded"]["exact"], "asymmetric coverage")
        totals[fit] = c
    return {"comparisons": data, "summary.json": dump(totals)}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", type=Path, help="write into a fresh directory")
    args = p.parse_args()
    tables = products(Registry())
    deliver(args.write or ARCHIVE.parent / "results", tables, args.write is None)
    print(len(tables["comparisons"]), "group × historical model × source policy records")
    print(tables["summary.json"], end="")
