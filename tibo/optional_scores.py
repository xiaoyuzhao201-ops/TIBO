"""G39 scores and exact single-target membership. No vote is inferred from absent material."""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path

from .benchmark import deliver
from .optional_counts import CELL, cells
from .optional_input import AUDIT, HOME, LAYERS, NODE, PRIMARY, STUDY, Design
from .systematics import dump, ensure, rows, tsv

RESULTS = HOME / "results"
HALVES = ("all", "even", "odd")


def part(entries):
    """Direct rational calculation, independent of the companion integer-LCM scores."""
    n = len(entries)
    total = [Fraction() for _ in range(4)]
    largest = [Fraction(-1)] * 3
    remove = [""] * 3
    for _, locus, votes in entries:
        den = sum(votes)
        ensure(
            den > 0 and len(votes) == 4 and min(votes) >= 0, "unmeasured locus passed to G39 judge"
        )
        for j, v in enumerate(votes):
            share = Fraction(v, den)
            total[j] += share
            if j < 3 and share > largest[j]:
                largest[j], remove[j] = share, locus
    ensure(sum(total) == n, "vote total")
    decision = "mixed" if n > 1 else "single" if n else "missing"
    details = {}
    for j, d in enumerate("ABCU"):
        details["mean_" + d] = format(float(total[j] / n), ".15g") if n else ""
        if j < 3:
            lo = (total[j] - largest[j]) / (n - 1) if n > 1 else None
            details["min_" + d] = format(float(lo), ".15g") if lo is not None else ""
            details["withdraw_" + d] = remove[j] if n > 1 else ""
            if lo is not None and 2 * lo > 1:
                ensure(decision == "mixed", "two majority directions")
                decision = d
    return dict(n=n, vote=decision, **details)


def classify(entries):
    children = [part(entries)] + [part([r for r in entries if r[0] % 2 == i]) for i in range(2)]
    main, even, odd = children
    v = main["vote"]
    unanimous = v if v in ("A", "B", "C") and even["vote"] == odd["vote"] == v else ""
    summary = {
        "n": main["n"],
        "vote": v,
        "n_even": even["n"],
        "even": even["vote"],
        "n_odd": odd["n"],
        "odd": odd["vote"],
        "unanimous": unanimous,
    }
    return summary, children


def audit_line(frozen, fresh):
    ensure(all(str(fresh[k]) == v for k, v in frozen.items()), f"independent mismatch: {frozen}")


def verify_rows(name, generated):
    for frozen, fresh in zip(rows(AUDIT / (name + ".tsv.gz")), generated, strict=True):
        audit_line(frozen, fresh)


def validate_roles(p):
    a, b, c = p["O"], p["I"], p["Ostar"]
    ensure(
        (a[0], a[1], a[2]) == (b[2], b[0] + b[1], b[3]) == c[:3]
        and all(i <= j for i, j in zip(c, a, strict=True)),
        "O/I coverage or Ostar nesting",
    )
    if "Iprojected" in p:
        l, r, i = p["O579"], p["O584"], p["Iprojected"]
        ensure(
            b[1] == 0
            and i[:4] == (l[1], r[1], a[0], a[2])
            and l[1] + r[1] == a[1]
            and all(x + y == z for x, y, z in zip(l[4:], r[4:], a[4:], strict=True)),
            "OneKP single-anchor additivity",
        )


def profiles(d):
    prior = list(rows(STUDY / "expand_scope/focus.tsv.gz"))
    grade, evidence = [], []
    for panel, groups in cells(d):
        samples = d.samples(panel)
        series = defaultdict(list)
        for i, (gene, by_q) in enumerate(groups):
            for j, u in enumerate(samples):
                p = {q: CELL.unpack_from(buf, j * CELL.size) for q, buf in by_q.items()}
                validate_roles(p)
                joint = bool(sum(p["O"][4:]) and sum(p["I"][4:]))
                for q, cell in p.items():
                    if sum(cell[4:]):
                        entry = (i, gene, cell[4:])
                        series[u, q, "own"].append(entry)
                        if q in ("O", "I") and joint:
                            series[u, q, "joint"].append(entry)
        for r in prior:
            if r["panel"] != panel:
                continue
            u = r["unit"]
            ensure(
                samples[u] == (r["record"], int(r["tip"])) and u in d.options[r["layer"]],
                "different survey identity",
            )
            for q, field in (("O", "direct_out"), ("I", "direct_in"), ("Ostar", "near_out")):
                ensure(len(series[u, q, "own"]) == int(r[field]), "different survey coverage")
            ensure(len(series[u, "O", "joint"]) == int(r["direct_both"]), "joint coverage")
        questions = d.questions(panel)
        for unit, (record, tip) in samples.items():
            for q in questions:
                for window in ("own", "joint") if q in ("O", "I") else ("own",):
                    keys = {"panel": panel, "question": q, "unit": unit, "window": window}
                    summary, details = classify(series[unit, q, window])
                    grade.append({**keys, **summary})
                    for subset, data in zip(HALVES, details, strict=True):
                        evidence.append(dict(**keys, record=record, tip=tip, subset=subset, **data))
    verify_rows("grades", grade)
    return grade, evidence


def membership(grade):
    """A is compatible with a necessary split. Only B or C can challenge that split."""
    tests = defaultdict(lambda: defaultdict(set))
    for r in grade:
        if r["panel"] not in PRIMARY or r["question"] not in ("O", "I") or r["window"] != "own":
            continue
        for policy, key in (("split", "unanimous"), ("full", "vote")):
            if r[key] in ("B", "C"):
                tests[policy, r["unit"]][r["question"]].add(r["panel"] + "-" + r[key])
    return tests


def status(inside, outside):
    if inside and outside:
        return "conflict"
    return "in" if inside else "out" if outside else "free"


def solve(d, layer, policy, tests):
    options = sorted(d.options[layer])
    reasons = defaultdict(lambda: {"O": [], "I": []})
    for u in options:
        for q in tests[policy, u]:
            reasons[d.blocks[u]][q].append(u)
    members, states = [], {}
    for u in options:
        b = d.blocks[u]
        source = reasons[b]
        own = tests[policy, u]
        state = states[b] = status(source["I"], source["O"])
        members.append(
            {
                "layer": layer,
                "policy": policy,
                "unit": u,
                "block": b,
                "O": ",".join(sorted(own.get("O", ()))),
                "I": ",".join(sorted(own.get("I", ()))),
                "block_status": state,
                "direct": status(own.get("I"), own.get("O")),
                "exclude_sources": ",".join(source["O"]),
                "include_sources": ",".join(source["I"]),
            }
        )
    freq = Counter(states.values())
    bounds = []
    for treatment in ("all", "defer_conflicts"):
        row = {
            "layer": layer,
            "policy": policy,
            "treatment": treatment,
            "in_blocks": freq["in"],
            "out_blocks": freq["out"],
            "conflict_blocks": freq["conflict"],
            "undirected_blocks": freq["free"],
        }
        if treatment == "all" and freq["conflict"]:
            bounds.append(
                dict(**row, ways=0, n_low="", n_high="", low="", high="", fixed_362="infeasible")
            )
            continue
        lower = d.low | {u for u in options if states[d.blocks[u]] == "in"}
        upper = d.low | {u for u in options if states[d.blocks[u]] != "out"}
        choices = {d.blocks[u] for u in upper - lower}
        ensure(len(choices) == freq["free"] + freq["conflict"], "block count")
        verdict = "excluded" if lower != d.low else "required" if lower == upper else "optional"
        bounds.append(
            dict(
                **row,
                ways=1 << len(choices),
                n_low=len(lower),
                n_high=len(upper),
                low=d.group(lower),
                high=d.group(upper),
                fixed_362=verdict,
            )
        )
    return members, bounds


def contrast(hard, other):
    v = other["vote"]
    if v not in ("A", "B", "C"):
        return v
    if other["question"][0] != hard["question"]:
        return "other_necessary" if v == "A" else "opposite_requirement"
    if v == "A":
        return "necessary"
    return "same" if v == hard["vote"] else "alternative"


def contrasts(grade):
    by_unit = defaultdict(list)
    for r in grade:
        by_unit[r["unit"]].append(r)
    for r in grade:
        if (
            r["panel"] not in PRIMARY
            or r["window"] != "own"
            or r["question"] not in ("O", "I")
            or r["unanimous"] not in ("B", "C")
        ):
            continue
        u = r["unit"]
        source = {"unit": u, "source": r["panel"], "test": r["question"], "direction": r["vote"]}
        for other in by_unit[u]:
            if other == r:
                continue
            yield dict(
                **source,
                panel=other["panel"],
                question=other["question"],
                window=other["window"],
                vote=other["vote"],
                split=other["unanimous"],
                relation=contrast(r, other),
            )
        for panel in PRIMARY:
            if all(k["panel"] != panel for k in by_unit[u]):
                yield dict(
                    **source,
                    panel=panel,
                    question="",
                    window="",
                    vote="",
                    split="",
                    relation="unregistered",
                )


def run(out=None):
    d = Design()
    grade, evidence = profiles(d)
    tests = membership(grade)
    members, bounds = [], []
    for layer in LAYERS:
        for policy in ("split", "full"):
            m, b = solve(d, layer, policy, tests)
            members.extend(m)
            bounds.extend(b)
    verify_rows("members", members)
    verify_rows("bounds", bounds)
    compared = list(contrasts(grade))
    overview = {
        "node": NODE,
        "profiles": len(grade),
        "subsets": len(evidence),
        "member_rows": len(members),
        "bounds": len(bounds),
        "comparisons": len(compared),
        "contrasts": dict(sorted(Counter(r["relation"] for r in compared).items())),
    }
    results = {
        "profiles": evidence,
        "bounds.tsv": tsv(bounds),
        "members.tsv": tsv(members),
        "contrasts": compared,
        "summary.json": dump(overview),
    }
    return deliver(out or RESULTS, results, out is None)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, help="new directory, default verifies")
    print(run(parser.parse_args().out))
