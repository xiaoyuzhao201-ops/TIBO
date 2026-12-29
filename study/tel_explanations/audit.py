"""Check public query outputs against raw TSVs, independent of Ledger's table reader."""

import csv
import gzip
import json
import sys
from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path

HOME = Path(__file__).resolve().parent
ROOT = HOME.parents[1]
sys.path.insert(0, str(ROOT))

from tibo.study_explain import Explanations


def read(n, table, sub="results"):
    path = ROOT / "study" / f"g{n}" / sub / (table + ".tsv")
    stream = path.open(encoding="utf-8") if path.is_file() else gzip.open(str(path) + ".gz", "rt")
    with stream:
        yield from csv.DictReader(stream, delimiter="\t")


def check(condition, context):
    if not condition:
        raise ValueError(context)


def all_references(a):
    positions = {int(r["position"]): r["anchor"] for r in read(66, "anchors")}
    cohorts = defaultdict(list)
    for r in read(66, "cohorts"):
        cohorts[r["layer"], r["mask"]].append(r)
    stats = Counter()
    for r in read(66, "conditions"):
        layer, mask = r["layer"], r["mask"]
        rows = cohorts[layer, mask]
        # Independently expand every explicit anchor and then the complement.
        mapped = {}
        for row in rows:
            if row["anchors"]:
                for pos in map(int, row["anchors"].split(",")):
                    check(pos not in mapped, "anchor in two cohorts")
                    mapped[pos] = row
            else:
                check(row["index"] == "0", "control cohort")
                control = row
        hard = 0
        for i in range(len(positions) + 1):
            anchor = positions[i] if i else "control"
            expected = mapped.get(i, control)
            result = a.explain("joint", layer, mask, anchor)
            facts = result["facts"]
            check(result["basis"][-1]["rows"] == [expected], "reference mapping")
            check(facts["intervention"]["value"] == (anchor if i else None), "zero versus control")
            feasible = expected["conflicts"] == "0"
            check(facts["layer"]["value"] is feasible, "feasibility")
            hard += int(feasible and i != 0)
            stats["hard" if feasible else "infeasible"] += 1
            stats["settings"] += 1
        check(hard == int(r["hard_feasible"]), "withdrawal denominator")
    for r in read(66, "states", "witness"):
        anchor = r["kew"] if r["omit"] == "1" else "control"
        f = a.explain("joint", r["layer"], r["mask"], anchor, r["node"])["facts"]
        field = "membership" if r["conflicts"] == "0" else "deferred_membership"
        check((f[field]["code"] == "same") == (r["ways"] == "1"), "witness membership")
        if r["conflicts"] != "0":
            check(f["membership"]["code"] == "undefined", "diagnostic promoted")
        stats["witnesses"] += 1
    return dict(stats)


def old_tree(a):
    sites = Counter()
    for r in read(70, "quartets", "counts"):
        k = [r[x] for x in ("version", "node", "block", "record", "R", "position")]
        actual = a.explain("site", *k)["facts"]["quartet"]
        if r["vote"]:
            expected = ("unresolved" if r["vote"] == "U" else "resolved", r["vote"])
        elif r["missing"]:
            expected = ("missing_tip", r["missing"])
        else:
            check(r["missing_file"] == "1", "unexplained empty site")
            expected = ("missing_file", None)
        check((actual["code"], actual["value"]) == expected, "site")
        sites[expected[0]] += 1

    # Reconstruct directions from archived exact omission lower bounds, not from profile calls.
    fields = ("version", "panel", "node", "block", "record")
    votes = defaultdict(dict)
    for r in read(70, "limits", "contrast"):
        directions = [d for d in "ABC" if Fraction(r[d]) > Fraction(1, 2)]
        expected = directions[0] if directions else "mixed"
        check(expected == r["direction"], "omission bound")
        k = tuple(r[x] for x in fields)
        votes[k, r["source"], r["window"]][r["half"]] = expected
    available = set()
    versions = set()
    for r in read(70, "coverage", "counts"):
        versions.add(r["version"])
        if not r["missing"]:
            available.add(tuple(r[x] for x in ("version", "node", "block", "record")))
    paths = Counter()
    panels = Counter()
    passed = Counter()
    n = 0
    for r in read(67, "records"):
        for version in sorted(versions):
            k = (version, *(r[x] for x in fields[1:]))
            actual = a.explain("quartet", *k)["facts"]
            n += 1
            check(actual["omission"]["code"] == r["status"], "omission status")
            if (version, *k[2:]) not in available:
                check(actual["coverage"]["code"] == "missing_arm"
                      and actual["comparison"]["value"] is None, "missing arms")
                panels[k[:2]] += 0
                continue
            panels[k[:2]] += 1
            directions = {}
            for source in ("K", "Z"):
                path = []
                for scope in ("native", "loci", "paired"):
                    halves = votes[k, source, scope]
                    check(set(halves) == {"all", "0", "1"}, "split coverage")
                    call = halves["all"]
                    passed_all = call != "mixed" and call == halves["0"] == halves["1"]
                    direction = call if passed_all else None
                    check(actual[scope + "_" + source]["value"] == direction, "window call")
                    path.append(direction or "-")
                paths[" ".join((source, *path))] += 1
                directions[source] = path[-1]
            passed[k[:2]] += all(x != "-" for x in directions.values())
    for k, count in panels.items():
        actual = a.explain("panel", *k)["facts"]
        check(actual["complete"]["value"] == count
              and actual["both"]["value"] == (passed[k] if count else None), "null or zero")
    return dict(sites=dict(sites), combinations=n, observed=sum(panels.values()), paths=dict(paths))


def contains(label, point):
    if label == "-":
        return False
    left, right = label[1:-1].split(",")
    a, b = Fraction(left), Fraction(right)
    return (a < point or (a == point and label.startswith("["))) and (
        point < b or (point == b and label.endswith("]")))


def ratios(a):
    checks = Counter()
    for number in (71, 74):
        by_case = defaultdict(list)
        for r in read(number, "windows"):
            lo = Fraction(r["lo"])
            hi = Fraction(r["hi"]) if r["hi"] != "inf" else lo + 1
            by_case[r["case"]].append((lo, hi, r))
        for s in read(number, "summary"):
            if number == 71:
                facts = a.explain("root", s["case"], s["root"])["facts"]
                cases = [(lo, hi, r) for lo, hi, r in by_case[s["case"]] if r["root"] == s["root"]]
            else:
                facts = a.explain("rate", s["source"], s["case"])["facts"]
                cases = by_case[s["profile"]]
                check(facts["matching"]["code"] == s["status"], "sample status")
                if s["status"] == "untestable":
                    check(all(facts[tag]["value"] is None for tag in ("every_optimum", "at_least_one")),
                          "untestable promoted")
                    checks["untestable"] += 1
                    continue
            # Compare each endpoint and one interior point against all root policies directly.
            breaks = sorted({lo for lo, hi, r in cases if lo == hi})
            points = breaks + [(x + y) / 2 for x, y in zip([Fraction(0)] + breaks, breaks)]
            points.append(breaks[-1] + 1)
            for point in points:
                rows = [r for lo, hi, r in cases if lo == hi == point or
                        (lo < point and (point < hi or r["hi"] == "inf"))]
                check(len(rows) == (1 if number == 71 else 3), "root coverage")
                for tag, column in (("every_optimum", "only_2"), ("at_least_one", "allows_2")):
                    observed = all(r[column] == r["trees"] for r in rows)
                    check(contains(facts[tag]["value"], point) == observed, "interval boundary")
                    checks[f"g{number}_values"] += 1
    return dict(checks)


def audit():
    atlas = Explanations()
    return dict(g66=all_references(atlas), g70=old_tree(atlas), ratios=ratios(atlas))


if __name__ == "__main__":
    print(json.dumps(audit(), indent=2, sort_keys=True))
