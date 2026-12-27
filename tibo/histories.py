"""G29 observation and transition ledgers. Use an original Chen attachment for a full rebuild."""

import itertools
import json
from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256

from . import ROOT
from .character import (
    FORMS,
    GAP,
    RATES,
    ROOTS,
    best4,
    compact,
    four,
    frontiers,
    optimum,
    regimes,
    scores,
)
from .habitat_trees import EELGRASS, HOME, PAIRS, PRIMARY, TREES, VERSION
from .registry import verify_files
from .systematics import dump, ensure, rows, tsv
from .systematics.compare import signature
from .systematics.tree import Index

RESULTS = HOME / "results"
SCOPES = ("all", "screened", "direct", "direct_screened")
TRAITS = ("marine", "marine_broad", "submerged")
TREATMENTS = ("native", "masked", "one")


def as_set(s):
    return frozenset(s.split(",")) if s else frozenset()


class Slice:
    """One empirical rooted tree. Source records and labeling records are disjoint across leaves."""

    def __init__(self, records, info):
        self.name = name = info["view"]
        self.info = info
        ensure(all(r["view"] == name for r in records), "mixed views")
        t = self.tree = Index(dict(r, sample=r["unit"]) for r in records)
        self.records = {}
        self.coding = {}
        self.units = {}
        self.steps = {}
        known = set()
        for k in t.pre:
            r = t.records[k]
            self.steps[k] = int(r["steps"])
            ensure(
                self.steps[k] >= int(k != t.root) and (self.steps[k] == 0) == (k == t.root),
                "bad path length",
            )
            if not t.children[k]:
                ensure(k == r["unit"], "leaf mismatch")
                raw = as_set(r["records"])
                values = as_set(r["coding"])
                ensure(
                    raw and raw <= values and known.isdisjoint(values), "ambiguous observation source"
                )
                self.records[k] = raw
                self.coding[k] = tuple(sorted(values))
                known.update(values)
                self.units.update(dict.fromkeys(raw, k))
            else:
                ensure(
                    not r["records"] and not r["coding"] and k == "a29-" + signature(t.descendants(k)),
                    "bad induced group identity",
                )
        ensure(
            len(known) == int(info["coding"])
            and len(self.units) == int(info["records"])
            and "tbg" + signature(self.units) == info["material"]
            and len(t.leaf) == int(info["units"])
            and len(t.pre) - len(t.leaf) - 1 == int(info["groups"]),
            "tree dimensions",
        )
        ensure(sha256("\n".join(sorted(t.pre)).encode()).hexdigest() == info["topology"], "tree ID")
        self.ruppia = next((self.units[k] for k in PAIRS if k in self.units), None)
        ensure(all(self.units.get(k, self.ruppia) == self.ruppia for k in PAIRS), "Ruppia replicates")
        self.treatments = {}

    def bind(self, evidence):
        """Known labels agree or are explicitly left unknown at unit level."""
        for field in (*TRAITS, "author_form"):
            for scope in SCOPES:
                obs = {}
                conflicts = []
                statuses = Counter()
                for u, ks in self.coding.items():
                    values = set()
                    for record in ks:
                        r = evidence[record]
                        if ("direct" in scope and r["material_direct"] != "1") or (
                            "screened" in scope and r["issue"]
                        ):
                            continue
                        value = r[field]
                        if field == "author_form":
                            if value not in FORMS:
                                continue
                            state = FORMS.index(value)
                        elif value:
                            ensure(value in ("0", "1"), "invalid binary trait")
                            state = int(value)
                        else:
                            continue
                        values.add(state)
                        statuses[r["match"]] += 1
                    if len(values) == 1:
                        obs[u] = values.pop()
                    if len(values) > 1:
                        conflicts.append(u)
                self.treatments[field, scope] = (obs, sorted(conflicts), dict(sorted(statuses.items())))
        return self

    def narrow(self, treatment):
        result = self.treatments["marine", "all"][0].copy()
        ensure(treatment in TREATMENTS, "treatment name")
        if self.ruppia:
            ensure(result.get(self.ruppia) == 0, "unexpected Ruppia coding")
            if treatment == "masked":
                del result[self.ruppia]
            if treatment == "one":
                result[self.ruppia] = 1
        return result

    def shape(self, obs, paths=False):
        t = self.tree
        form = {}
        for k in reversed(t.pre):
            values = form[k] = (
                tuple(form.pop(c) for c in t.children[k]) if t.children[k] else obs.get(k)
            )
            if paths:
                for _ in range(self.steps[k] - 1):
                    values = form[k] = (values,)
        return form[t.root]

    def trace(self, obs, treatment):
        """Enumerate joint changes along selected root-to-tip paths, without multiplying marginals."""
        t = self.tree
        cost = {}
        for k in reversed(t.pre):
            if not t.children[k]:
                value = obs.get(k)
                cost[k] = tuple(0 if value in (None, p) else GAP for p in (0, 1))
            else:
                cost[k] = tuple(
                    sum(min(cost[c][p], 1 + cost[c][1 - p]) for c in t.children[k]) for p in (0, 1)
                )
        ensure(cost[t.root][0] == optimum(frontiers(self.shape(obs)))[0], "path cost disagrees")
        profiles = []
        edges = []
        for target in (*PAIRS, EELGRASS):
            if target not in self.units:
                continue
            unit = self.units[target]
            branch = t.path(unit)
            histories = [(0, ())]
            for pos, child in enumerate(branch[1:], 1):
                next_histories = []
                pairs = set()
                for p, past in histories:
                    goal = min(cost[child][p], 1 + cost[child][1 - p])
                    for q in (0, 1):
                        if cost[child][q] + int(p != q) == goal:
                            pairs.add(f"{p}{q}")
                            next_histories.append((q, past + ((pos,) if q != p else ())))
                histories = next_histories
                ensure(
                    histories and len(histories) == len(set(histories)), "incorrect path enumeration"
                )
                edges.append(
                    {
                        "view": self.name,
                        "treatment": treatment,
                        "record": target,
                        "unit": unit,
                        "step": pos,
                        "child": child,
                        "origin": t.records[child]["origin"],
                        "pairs": ",".join(sorted(pairs)),
                    }
                )
            patterns = sorted({s for _, s in histories})
            ensure(
                all(q == len(s) % 2 and (unit not in obs or q == obs[unit]) for q, s in histories),
                "endpoint",
            )
            profiles.append(
                {
                    "view": self.name,
                    "treatment": treatment,
                    "record": target,
                    "unit": unit,
                    "length": len(branch) - 1,
                    "alternatives": len(patterns),
                    "changes": "|".join(",".join(map(str, h)) or "-" for h in patterns),
                }
            )
        return profiles, edges


def slices(directory=TREES):
    verify_files(directory, ["nodes.tsv.gz", "views.tsv", "summary.json"])
    meta = json.loads((directory / "summary.json").read_text())
    data = defaultdict(list)
    for r in rows(directory / "nodes.tsv.gz"):
        data[r["view"]].append(r)
    result = {}
    for info in rows(directory / "views.tsv"):
        name = info["view"]
        result[name] = Slice(data.pop(name), info)
    ensure(
        not data and len(result) == meta["views"] == 39 and meta["version"] == VERSION, "missing views"
    )
    return result


def load(chen):
    from study.marine_inputs.inputs import load as source

    observed = {r["record"]: r for r in source(ROOT, chen)}
    ensure(len(observed) == 576, "source records")
    return {name: tree.bind(observed) for name, tree in slices().items()}


def vectors(analysis):
    return {"score": analysis[0], "optima": compact(analysis[1])}


def evidence_name(obs):
    return "no_observations" if not obs else "one_state" if len(set(obs.values())) == 1 else "observed"


def score_space(data, view, obs, root):
    """Check whether suppressing real unary paths changed the binary equal-cost solution."""
    shape = data.shape(obs)
    hard = frontiers(shape)
    soft = frontiers(shape, True)
    score, best = optimum(hard, root)
    ensure(
        (score, best) == optimum(frontiers(data.shape(obs, paths=True)), root),
        "unary suppression affected equal-cost counts in " + view,
    )
    lowest, witness = optimum(soft, root)
    options = scores(shape, root)
    ensure(options and options[0] == lowest and max(options) <= score, "refinement consistency")
    return {
        "observed": len(obs),
        "positive": sum(obs.values()),
        "evidence": evidence_name(obs),
        "hard": score,
        "hard_optima": compact(best),
        "joint": lowest,
        "joint_optima": compact(witness),
        "costs": ",".join(map(str, options)),
        "worst": options[-1],
    }


def compare_rates(front, root):
    """Check the switch intervals at every endpoint and a point in each gap."""
    result = regimes(front, root)
    cuts = sorted({Fraction(x) for row in result for x in row[-2:] if x != "inf" and x != "0"})
    qs = [Fraction(0), *cuts, max(cuts, default=0) + 1]
    tests = [
        *cuts,
        *((a + b) / 2 for a, b in itertools.pairwise(qs)),
        *(Fraction(*x) for x in RATES.values()),
    ]
    for rate in tests:
        chosen = {
            (r, x, y)
            for r, x, y, a, b in result
            if Fraction(a) <= rate and (b == "inf" or rate <= Fraction(b))
        }
        all_pairs = {
            (r, x, y): rate * x + y
            for r in (range(2) if root == "free" else [int(root)])
            for x, y in front[r]
        }
        best = min(all_pairs.values())
        ensure(chosen == {k for k, c in all_pairs.items() if c == best}, "cost switch disagreement")
    return result


def hard_tables(tree, tables):
    for (field, scope), (obs, conflicts, via) in tree.treatments.items():
        key = {"view": tree.name, "field": field, "scope": scope}
        shape = tree.shape(obs)
        count = Counter(obs.values())
        tables["observations"].append(
            dict(
                **key,
                observed=len(obs),
                unknown=len(tree.records) - len(obs),
                evidence=evidence_name(obs),
                conflicts=",".join(conflicts),
                counts=",".join(str(count[i]) for i in range(4 if field == "author_form" else 2)),
                source_counts=json.dumps(via, separators=(",", ":")),
            )
        )
        if field == "author_form":
            for label in ("equal", "ordered"):
                profile = four(shape, label == "ordered")
                for root in ROOTS:
                    tables["exact"].append(
                        dict(**key, root=root, cost=label, **vectors(best4(profile, root)))
                    )
            continue
        front = frontiers(shape)
        full = frontiers(tree.shape(obs, paths=True))
        for i, points in enumerate(front):
            tables["frontiers"].append(dict(**key, root=i, points=compact(points)))
        for root in ROOTS:
            ensure(optimum(front, root) == optimum(full, root), "unary paths change equal-cost counts")
            for rate in RATES:
                tables["exact"].append(
                    dict(**key, root=root, cost=rate, **vectors(optimum(front, root, rate)))
                )
            for r, x, y, low, high in compare_rates(front, root):
                tables["regimes"].append(
                    dict(**key, root=root, actual_root=r, gains=x, losses=y, low=low, high=high)
                )


def mask_table(tree, all_masks, tables):
    obs = tree.narrow("native")
    baseline = [optimum(frontiers(tree.shape(obs), soft)) for soft in (False, True)]
    stats = [Counter(), Counter()]
    detail = Counter()
    for leaf in sorted(obs):
        masked = obs.copy()
        del masked[leaf]
        sides = [optimum(frontiers(tree.shape(masked), soft)) for soft in (False, True)]
        all_masks.append(dict(view=tree.name, unit=leaf, **vectors(sides[0])))
        for soft, (ref, now) in enumerate(zip(baseline, sides, strict=True)):
            ensure(now[0] <= ref[0], "removing an observation raised cost")
            change = "score" if now[0] != ref[0] else "directions" if now[1] != ref[1] else "same"
            stats[soft][change] += 1
            if change != "same":
                tables["influences"].append(
                    dict(
                        view=tree.name,
                        unit=leaf,
                        records=",".join(sorted(tree.records[leaf])),
                        model=("hard", "joint")[soft],
                        change=change,
                        **vectors(now),
                    )
                )
            if leaf == tree.ruppia:
                stats[soft]["ruppia"] = change
            detail[soft, now[0], compact(now[1]), change] += 1
    for i, label in enumerate(("hard", "joint")):
        s = stats[i]
        tables["masking"].append(
            dict(
                view=tree.name,
                model=label,
                tests=len(obs),
                unchanged=s["same"],
                changed_score=s["score"],
                changed_directions_only=s["directions"],
                ruppia=s.get("ruppia", "absent"),
                **vectors(baseline[i]),
            )
        )
    for (i, c, w, change), n in sorted(detail.items()):
        tables["masked_classes"].append(
            {
                "view": tree.name,
                "model": ("hard", "joint")[i],
                "score": c,
                "optima": w,
                "change": change,
                "units": n,
            }
        )


def transitions(tree, tables, all_masks):
    hard_tables(tree, tables)
    mask_table(tree, all_masks, tables)
    for case in TREATMENTS:
        obs = tree.narrow(case)
        for root in ROOTS:
            table = dict(
                view=tree.name,
                treatment=case,
                root=root,
                ruppia=tree.ruppia or "",
                **score_space(tree, tree.name, obs, root),
            )
            tables["sensitivity"].append(table)
        traces, edges = tree.trace(obs, case)
        tables["paths"].extend(traces)
        tables["edges"].extend(edges)


def check_independent(records, output=None):
    """Use the independent program's specified sorted TSV convention."""
    if output:
        output.mkdir(parents=True, exist_ok=False)
    ref = json.loads((HOME / "independent/summary.json").read_text())
    seen = {}
    for k, table in records.items():
        head, *body = tsv(table).splitlines(keepends=True)
        data = (head + "".join(sorted(body))).encode("utf-8")
        seen[k] = {"rows": len(body), "sha256": sha256(data).hexdigest()}
        if output:
            (output / (k + ".tsv")).write_bytes(data)
    ensure(seen == ref["tables"], "independent comparison failed")
    return seen


def soft_review(records, base):
    header = ("view", "treatment", "root")
    summary = {tuple(r[x] for x in header): r for r in rows(base / "summary.tsv")}
    data = defaultdict(dict)
    for item in rows(base / "spectra.tsv.gz"):
        key = tuple(item[x] for x in header)
        score = int(item["cost"])
        gains = tuple(map(int, item["gains"].split(",")))
        ensure(
            score not in data[key]
            and gains
            and all(0 <= g <= score for g in gains)
            and tuple(sorted(set(gains))) == gains,
            "invalid gains",
        )
        data[key][score] = set(gains)
    ensure(len(summary) == len(data) == len(records) == 351, "soft comparison coverage")
    results = []
    for r in records:
        key = tuple(str(r[x]) for x in header)
        ref = summary.pop(key)
        cases = data.pop(key)
        for f in ("hard", "joint", "worst"):
            ensure(str(r[f]) == ref[f], "different cost")
        ensure(
            int(ref["one"]) == int(r["positive"])
            and int(ref["zero"]) + int(ref["one"]) == int(r["observed"])
            and int(ref["affected"]) == int(bool(r["ruppia"])),
            "different mask",
        )
        ensure(
            set(map(int, r["costs"].split(","))) == cases.keys(), "per-refinement score disagreement"
        )
        for method in ("hard", "joint"):
            actual = {int(v.split(",")[1]) for v in r[method + "_optima"].split("|")}
            ensure(actual == set(map(int, ref[method + "_gains"].split(","))), "gains mismatch")
            if method == "joint":
                ensure(actual == cases[int(r["joint"])], "first spectrum differs")
        n = sum(map(len, cases.values()))
        ensure(int(ref["vectors"]) == n, "vector count")
        gains = {x for seq in cases.values() for x in seq}
        losses = {score - g for score, seq in cases.items() for g in seq}
        results.append(
            {
                "view": key[0],
                "treatment": key[1],
                "root": key[2],
                "vectors": n,
                "min_gain": min(gains),
                "max_gain": max(gains),
                "min_loss": min(losses),
                "max_loss": max(losses),
            }
        )
    ensure(not data and not summary, "duplicate key")
    return results


def compute(chen, output=None, reference=HOME / "refinements"):
    trees = load(chen)
    tables = defaultdict(list)
    all_masks = []
    for tree in trees.values():
        transitions(tree, tables, all_masks)
    native = [
        {k: r[k] for k in ("view", "record", "child", "pairs")}
        for r in tables["edges"]
        if r["treatment"] == "native"
    ]
    checks = check_independent({"exact": tables["exact"], "masked": all_masks, "paths": native}, output)
    tables["range"] = soft_review(tables["sensitivity"], reference)
    details = describe(tables, checks, trees)
    tables["summary.json"] = dump(details)
    return tables


def describe(tables, checks, trees):
    main = [r for r in tables["sensitivity"] if r["treatment"] == "native" and r["root"] == "0"]
    key = {r["view"]: r for r in main}
    by_model = {}
    for kind in ("hard", "joint"):
        subset = [r for r in tables["masking"] if r["model"] == kind]
        by_model[kind] = {
            field: sum(r[field] for r in subset)
            for field in ("tests", "unchanged", "changed_score", "changed_directions_only")
        }
    return {
        "version": VERSION,
        "views": len(trees),
        "topologies": len({x.info["topology"] for x in trees.values()}),
        "independent": checks,
        "records": {name: len(data) for name, data in tables.items()},
        "masking": by_model,
        "primary": [key[n] for n in PRIMARY],
        "unary_suppression": "equal_cost_binary_optima_unchanged",
        "scope": "induced rooted trees",
        "proof": "observational histories conditional on labels, roots and costs",
    }
