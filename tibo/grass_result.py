"""Apply the registered G35 rule to the G33 candidate list. No taxonomic names enter voting."""

import gzip
import json
from collections import Counter, defaultdict
from hashlib import sha256

from .benchmark import deliver
from .grass_delete import SCOPES, SENSITIVITY
from .grass_profiles import HEADINGS, profiles
from .grass_source import OUTPUT, VERSION
from .grass_trees import COLUMNS, G33, Panel
from .systematics import dump, ensure, rows, tsv

PRIMARY = ("base", "a", "b")
ROLES = (*PRIMARY, "common")
REVERSE = ("xy", "yz")
GROUPS = ("working", "strict", "whole_working", "whole_strict")


def collapse(votes):
    """One contrary full-scope direction is sufficient. Positive calls require complete coverage."""
    if not votes:
        return "not_challenged"
    if any(v in REVERSE for v in votes):
        return "counter"
    if all(v == "missing" for v in votes):
        return "uncovered"
    if "missing" in votes:
        return "partial"
    return "supports" if all(v == "xz" for v in votes) else "insufficient"


def aliases(questions):
    grouped = defaultdict(list)
    for key, (x, z, y, d) in questions.items():
        group = min((x, z, y, d), (z, x, d, y), (y, d, x, z), (d, y, z, x))
        grouped[group].append(key)
    return {k: min(group) for group in grouped.values() for k in group}


def assessments(q, stats):
    """Keep all original ordered contexts, even where the same quartet set occurs several times."""
    equivalence = aliases(q.questions)
    prior = {(r["node"], r["b_sha256"]): r for r in rows(G33 / "results/cases.tsv.gz")}
    cases = []
    principal = defaultdict(list)
    roles = defaultdict(list)

    def observe(test, mode="native", p="main"):
        return stats.get((mode, p, test), {}).get("vote", "missing")

    for r in q.cases:
        node = r["node"]
        earlier = prior[node, r["b_sha256"]]
        moves = [observe(r[field]) for field in PRIMARY]
        principal[node].extend(r[k] for k in PRIMARY)
        for field in ROLES:
            if r[field] in q.questions:
                roles[r[field]].append(field)
        cases.append(
            dict(
                node=node,
                opponent=r["b_sha256"],
                published=r["published"],
                prior=earlier["MN"],
                **{k: r[k] for k in ROLES},
                **{k + "_vote": observe(r[k]) if r[k] else "undefined" for k in ROLES},
                current=collapse(moves),
            )
        )
    ensure(len(cases) == len(prior) and set(roles) == q.questions.keys(), "untraceable test")
    questions = [
        dict(
            test=k,
            equivalent=equivalence[k],
            **{field: roles[k].count(field) for field in ROLES},
            **{
                field: ",".join(map(str, q.values(mask)))
                for field, mask in zip(COLUMNS, arms, strict=True)
            },
        )
        for k, arms in q.questions.items()
    ]
    decisions = []
    treatment = []
    for r in rows(G33 / "results/decisions.tsv.gz"):
        node = r["node"]
        slots = principal.get(node, [])
        unique = sorted(set(slots))
        available = [k for k in unique if observe(k) != "missing"]
        moves = [observe(k) for k in unique]
        direction = collapse(moves)
        ensure(
            len(slots) == 3 * int(r["opponents"]) and len(unique) == int(r["tests"]),
            "lost primary question",
        )
        common = {
            "node": node,
            "id": r["id"],
            "strict_before": r["MN_strict"],
            "working_before": r["MN_working"],
            "prior": r["MN"],
            "disputed": r["disputed"],
            "opponents": len(slots) // 3,
            "covered_opponents": sum(observe(k) != "missing" for k in slots[::3]),
            "complete_opponents": sum(
                all(observe(k) != "missing" for k in slots[i : i + 3]) for i in range(0, len(slots), 3)
            ),
            "slots": len(slots),
            "observed_slots": sum(observe(k) != "missing" for k in slots),
            "total": len(unique),
            "measured": len(available),
            "distinct": len({equivalence[k] for k in available}),
            "xz": moves.count("xz"),
            "xy": moves.count("xy"),
            "yz": moves.count("yz"),
            "mixed": moves.count("mixed"),
            "single": moves.count("single"),
            "missing": moves.count("missing"),
            "state": direction,
        }
        for level in GROUPS:
            name = level.removeprefix("whole_")
            keep = r["MN_" + name] == "1" and direction != "counter"
            common[level] = int(keep and (name == level or r["g28_" + name] == "one"))
        decisions.append(common)
        if available:
            for mode, p in HEADINGS:
                flags = [observe(t, mode, p) for t in unique]
                treatment.append(
                    dict(
                        node=node,
                        mode=mode,
                        side=p,
                        state=collapse(flags),
                        **{k: flags.count(k) for k in ("xz", "xy", "yz", "mixed", "single", "missing")},
                    )
                )
    return cases, questions, decisions, treatment, principal


def dependence(q, principal, answers):
    """A row includes every dose of missingness after withdrawing exactly one registered tip."""
    lookup = defaultdict(dict)
    for r in rows(SENSITIVITY / "votes.tsv.gz"):
        lookup[r["scope"], r["side"], r["test"]][int(r["removed"])] = r["vote"]
    for node in sorted({r["node"] for r in q.relevant}):
        tests = sorted(set(principal[node]))
        pool = 0
        for test in tests:
            pool |= sum(q.questions.get(test, ()))
        for scope, p in SCOPES:
            name = "native" if scope == "native" else "matched"
            present = [lookup[scope, p, t] for t in tests if t in q.questions]
            before = [c[0] for c in present]
            unseen = len(tests) - len(before)
            baseline = collapse(before + ["missing"] * unseen)
            ensure(
                baseline
                == collapse([answers.get((name, p, k), {}).get("vote", "missing") for k in tests]),
                "deletion baseline mismatch",
            )
            for tip in q.values(pool):
                after = [c.get(tip, c[0]) for c in present]
                ensure(
                    all(
                        old != "missing" or new == "missing"
                        for old, new in zip(before, after, strict=True)
                    ),
                    "deletion created a measurement",
                )
                yield {
                    "node": node,
                    "scope": scope,
                    "side": p,
                    "removed": tip,
                    "before": baseline,
                    "after": collapse(after + ["missing"] * unseen),
                    "total": len(tests),
                    "measured": len(after) - after.count("missing"),
                    "missed": after.count("missing") - before.count("missing"),
                    "counter": sum(r in REVERSE for r in after),
                    "xz": after.count("xz"),
                    "changed": sum(x != y for x, y in zip(before, after, strict=True)),
                }


def unchanged(decisions):
    """Reuse frozen G33 topology files only after exact membership and content comparison."""
    source = G33 / "results"
    manifest = json.loads((source / "manifest.json").read_text())
    evidence = {}
    for key in GROUPS:
        selected = {r["node"]: r["id"] for r in decisions if r[key]}
        values = list(rows(source / (key + ".tsv.gz")))
        anchor = "target" if key.startswith("whole") else "id"
        current = {r["source"]: r[anchor] for r in values if not r["sample"] and r["parent"]}
        ensure(
            current == selected
            and len(selected) == sum(not r["sample"] and bool(r["parent"]) for r in values),
            "new topology needed, cannot reuse G33",
        )
        files = {}
        for suffix in (".tsv.gz", ".nwk"):
            path = source / (key + suffix)
            raw = path.read_bytes()
            if suffix.endswith(".gz"):
                raw = gzip.decompress(raw)
            ensure(sha256(raw).hexdigest() == manifest[path.name]["sha256"], "G33 tree changed")
            files["study/g33/results/" + path.name] = manifest[path.name]
        evidence[key] = {
            "groups": len(selected),
            "terminals": sum(bool(r["sample"]) for r in values),
            "files": files,
        }
    return evidence


def run(out=OUTPUT, verify=True):
    q = Panel()
    answers, species, split, comp = profiles(q)
    cases, questions, decisions, variants, principal = assessments(q, answers)
    removals = list(dependence(q, principal, answers))
    covered = [r for r in decisions if r["measured"]]
    primary = [r for r in questions if any(r[k] for k in PRIMARY)]
    views = unchanged(decisions)
    summary = {
        "version": VERSION,
        "base": "g20261227.33",
        "cases": len(cases),
        "topics": len(questions),
        "classes": len({r["equivalent"] for r in questions}),
        "primary": len(primary),
        "primary_classes": len({r["equivalent"] for r in primary}),
        "contexts": {k: sum(r[k] for r in questions) for k in ROLES},
        "nodes": Counter(r["state"] for r in decisions),
        "occupied": len(covered),
        "context_decisions": Counter(r["current"] for r in cases),
        "additional_contractions": [
            r["node"] for r in covered if r["state"] == "counter" and r["working_before"] == "1"
        ],
        "shared_counters": [
            r["node"] for r in covered if r["state"] == "counter" and r["prior"] == "counter"
        ],
        "profiles": {
            m + "." + s: Counter(answers[m, s, k]["vote"] for k in q.questions) for m, s in HEADINGS
        },
        "views": views,
    }
    return deliver(
        out,
        {
            "questions": questions,
            "profiles": list(answers.values()),
            "species": species,
            "splits": split,
            "contrasts": comp,
            "conditions": variants,
            "cases": cases,
            "decisions": decisions,
            "covered.tsv": tsv(covered),
            "dependence": removals,
            "summary.json": dump(summary),
        },
        verify,
    )


if __name__ == "__main__":
    from argparse import ArgumentParser
    from pathlib import Path

    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, help="generate in a new directory instead of verifying")
    options = parser.parse_args()
    print(run(options.out or OUTPUT, options.out is None))
