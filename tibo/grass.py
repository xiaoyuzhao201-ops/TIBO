"""Review the G35 grass study on published numerical trees, one branch or ordered test at a time."""

import argparse
import json
from collections import Counter
from fractions import Fraction
from functools import cached_property
from itertools import chain
from pathlib import Path

from .grass_counts import CELLS, WORDS, measure, unpack
from .grass_delete import SENSITIVITY
from .grass_profiles import majority
from .grass_result import PRIMARY, ROLES
from .grass_source import HOME, INPUTS, OUTPUT, VERSION
from .grass_trees import COLUMNS, G33, ORDERS, SIDES, Panel
from .registry import verify_files
from .systematics import ensure, rows
from .window_counts import DIRECTIONS, decimal

REPORTS = (
    "profiles",
    "questions",
    "species",
    "splits",
    "contrasts",
    "conditions",
    "cases",
    "decisions",
    "dependence",
)
VERIFY = HOME / "paired_audit/verify"


def independent():
    """Match every primary/split profile to the separately calculated exact fractions."""
    expected = {}
    for r in rows(VERIFY / "sensitivity.tsv.gz"):
        mode = {"single_tree": "native", "with_parts": "grouped"}[r["treatment"]]
        key = mode, r["panel"], r["test"]
        ensure(key not in expected, "repeated independent profile")
        expected[key] = r
    count = 0
    for r in rows(OUTPUT / "profiles.tsv.gz"):
        if r["mode"] not in ("native", "grouped"):
            continue
        code = r["mode"], r["side"], r["test"]
        independent = expected.pop(code)
        ensure(
            all(r[k] == independent[k] for k in ("usable", "vote", "n0", "n1", "half0", "half1")),
            "independent profiles differ",
        )
        for label in ("xz", "xy", "yz", "unresolved", "min_xz", "min_xy", "min_yz"):
            key = label if label.startswith("min") else "share_" + label.replace("unresolved", "u")
            value = independent[key]
            ensure(
                (decimal(Fraction(value)) if value else "") == r[label], "inconsistent exact averages"
            )
        count += 1
    ensure(not expected and count == 384, "incomplete independent profiles")
    parts = {(r["panel"], r["test"], r["gene"]): r for r in rows(VERIFY / "parts.tsv.gz")}
    part_count = len(parts)
    ensure(part_count == 768, "wrong split panel size")
    for r in rows(OUTPUT / "splits.tsv.gz"):
        item = parts.pop((r["side"], r["test"], r["gene"]))
        flags = [int(bool(int(r[k]))) for k in ("first", "second")]
        ensure(
            flags == [int(item[k]) for k in ("first", "second")] and sum(flags) == int(item["n_parts"]),
            "wrong availability of split parts",
        )
        weights = [int(r["weight_" + k]) for k in DIRECTIONS]
        for k, v in zip(("xz", "xy", "yz", "u"), weights, strict=True):
            ensure(
                (str(Fraction(v, sum(weights))) if sum(weights) else "") == item["share_" + k],
                "wrong weighting of split parts",
            )
    ensure(not parts, "unexamined split records")
    counts = Counter()
    for r in rows(CELLS / "paired.tsv.gz"):
        for pattern, v in unpack(r, len(ORDERS[r["mode"]])).items():
            counts[r["mode"], pattern] += v
    for r in rows(CELLS / "native.tsv.gz"):
        if r["gene"] != "species":
            for sign, k in zip(WORDS, DIRECTIONS, strict=True):
                if int(r[k]):
                    counts[r["panel"], sign] += int(r[k])
    ensure(
        {(r["mode"], r["pattern"]): int(r["count"]) for r in rows(VERIFY / "turns.tsv.gz")} == counts,
        "joint totals differ from direct enumeration",
    )
    return {"profiles": count, "parts": part_count, "patterns": len(counts)}


def subset(items, key, value):
    return [r for r in items if r[key] == value]


def locus(q, test, gene, remove=None, quartet=None, members=False):
    """One gene. A selected leaf can only narrow its original arm, never enlarge it."""
    groups = q.questions[test]
    if quartet:
        ensure(len(quartet) == 4 and remove is None, "four distinct original coordinates needed")
        selected = []
        for k, t, arm in zip(COLUMNS, quartet, groups, strict=True):
            ensure(t in q.numbers and q.mask([t]) & arm, "not in " + k + " arm")
            selected.append(q.mask([t]))
        groups = tuple(selected)
    if remove is not None:
        ensure(remove in q.numbers and q.mask([remove]) & sum(groups), "unrelated withdrawal")
        groups = tuple(arm & ~q.mask([remove]) for arm in groups)
    outcomes = []
    # Kew rows on the reduced GPWG universe are diagnostic. They do not replace G33 N.
    for label, sides in chain((("individual", (p,)) for p in SIDES), ORDERS.items()):
        models = tuple(q.trees[s, gene] for s in sides if (s, gene) in q.trees)
        if len(models) != len(sides):
            continue
        sizes, totals, joint, _ = measure(groups, models)
        result = {
            "mode": label,
            "sides": list(sides),
            "sizes": dict(zip(COLUMNS, sizes, strict=True)),
            "values": {
                s: dict(raw_majority=majority(row), **dict(zip(DIRECTIONS, row, strict=True)))
                for s, row in zip(sides, totals, strict=True)
            },
        }
        if members:
            pool = q.pool
            for m in models:
                pool &= m.pool
            result["visible"] = {
                k: q.values(mask & pool) for k, mask in zip(COLUMNS, groups, strict=True)
            }
        if len(sides) > 1:
            result["joint"] = dict(sorted(joint.items()))
        outcomes.append(result)
    ensure(outcomes, "unknown numerical tree or locus")
    return {
        "gene": gene,
        "removed": remove,
        "quartet": quartet,
        "states": dict(zip(WORDS, DIRECTIONS)),
        "panels": outcomes,
    }


class Grass:
    def __init__(self):
        verify_files(INPUTS, ("trees.tsv.gz", "inventory.tsv.gz", "materials.tsv.gz", "source.json"))
        verify_files(SENSITIVITY, ("vectors.tsv.gz", "votes.tsv.gz", "reference.json"))
        verify_files(OUTPUT, ("summary.json", "covered.tsv", *(k + ".tsv.gz" for k in REPORTS)))
        self.summary = json.loads((OUTPUT / "summary.json").read_text())
        self.questions = {r["test"]: r for r in rows(OUTPUT / "questions.tsv.gz")}
        self.cases = list(rows(OUTPUT / "cases.tsv.gz"))
        self.decisions = list(rows(OUTPUT / "decisions.tsv.gz"))
        self.roster = {int(r["left"]): r for r in rows(INPUTS / "materials.tsv.gz")}

    @cached_property
    def trees(self):
        return Panel()

    def query(self, key=None, *, gene=None, remove=None, members=False, quartet=None):
        def table(name, field="test"):
            return subset(rows(OUTPUT / (name + ".tsv.gz")), field, key)

        if not key:
            ensure(not any([gene, remove, members, quartet]), "a test, branch or material is required")
            return {"summary": self.summary, "covered": list(rows(OUTPUT / "covered.tsv"))}
        if key in self.questions:
            question = self.questions[key]
            arms = {k: list(map(int, question[k].split(","))) for k in COLUMNS}
            cases = [r for r in self.cases if any(r[z] == key for z in ROLES)]
            result = {
                "test": key,
                "equivalent": question["equivalent"],
                "cases": cases,
                "sizes": {k: len(v) for k, v in arms.items()},
            }
            if members:
                result["materials"] = {k: [self.roster[t] for t in v] for k, v in arms.items()}
            if gene:
                result["locus"] = locus(self.trees, key, gene, remove, quartet, members)
                return result
            ensure(quartet is None, "--quartet requires --locus")
            if remove is not None:
                ensure(any(remove in tips for tips in arms.values()), "unrelated withdrawal")
                result["material"] = self.roster[remove]
                result["withdrawal"] = [
                    r
                    for r in rows(SENSITIVITY / "votes.tsv.gz")
                    if r["test"] == key and int(r["removed"]) in (0, remove)
                ]
            else:
                result.update(
                    profiles=table("profiles"),
                    species=table("species"),
                    contrasts=table("contrasts"),
                    splits=table("splits"),
                )
            return result
        ensure(not gene and not quartet, "specify an ordered G35 test before choosing a locus")
        if key.startswith("g33-"):
            ensure(
                any(r["test"] == key for r in rows(G33 / "inputs/tests.tsv.gz")), "unknown G33 question"
            )
            ensure(remove is None, "test has no four-zone coverage")
            return {
                "test": key,
                "state": "uncovered",
                "cases": [r for r in self.cases if key in (r[z] for z in ROLES)],
            }
        decision = next((r for r in self.decisions if key in (r["node"], r["id"])), None)
        if decision:
            key = decision["node"]
            cases = subset(self.cases, "node", key)
            tests = {r[k] for r in cases for k in PRIMARY}
            result = {"branch": decision, "cases": cases, "conditions": table("conditions", "node")}
            result["primary"] = [
                r
                for r in rows(OUTPUT / "profiles.tsv.gz")
                if r["test"] in tests and r["side"] == "main" and r["mode"] == "native"
            ]
            affected = table("dependence", "node")
            if remove is not None:
                result["withdrawal"] = subset(affected, "removed", str(remove))
                ensure(result["withdrawal"], "material outside observed primary tests")
                result["material"] = self.roster[remove]
            else:
                result["state_changes"] = [r for r in affected if r["before"] != r["after"]]
            if members:
                result["materials"] = {
                    k: {z: list(map(int, self.questions[k][z].split(","))) for z in COLUMNS}
                    for k in sorted(tests & self.questions.keys())
                }
            return result
        ensure(remove is None, "supply a branch or test for --remove")
        material = next(
            (r for r in self.roster.values() if key in (r["run"], r["record"], r["sample"], r["left"])),
            None,
        )
        ensure(material, "unknown branch, test or material")
        return {
            "material": material,
            "participation": [
                {"test": t, "zone": z}
                for t, r in self.questions.items()
                for z in COLUMNS
                if material["left"] in r[z].split(",")
            ],
        }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("key", nargs="?", help="i10 node, tbc, g33 test, left, record, sample or exact run")
    p.add_argument("--members", action="store_true")
    p.add_argument("--remove", type=int, help="one original G10 left number")
    p.add_argument("--locus", help="same identifier, a split part or species")
    p.add_argument("--quartet", nargs=4, type=int, metavar=("X", "Z", "Y", "D"))
    p.add_argument(
        "--check",
        action="store_true",
        help="rebuild all G35 counts from the published projected topologies",
    )
    p.add_argument(
        "--kew4", type=Path, help="check the generation of matched inputs against a G24 tree bundle"
    )
    args = p.parse_args()
    try:
        if args.check:
            from . import grass_counts, grass_delete, grass_result
            from .grass_trees import original_tables

            ensure(
                not any((args.key, args.remove, args.members, args.locus, args.quartet)),
                "use --check separately",
            )
            if args.kew4:
                original_tables(args.kew4)
            grass_counts.run()
            grass_delete.run()
            grass_result.run()
            result = {"status": "OK", "independent": independent()}
        else:
            ensure(not args.kew4, "--kew4 requires --check")
            result = Grass().query(
                args.key,
                gene=args.locus,
                remove=args.remove,
                members=args.members,
                quartet=args.quartet,
            )
        print(json.dumps({"version": VERSION, "result": result}, ensure_ascii=False, indent=2))
    except (ValueError, KeyError, OSError) as e:
        p.error(str(e))


if __name__ == "__main__":
    main()
