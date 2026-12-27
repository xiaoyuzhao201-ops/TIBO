"""TEL records for G29 optima on the induced, rooted, unrefined trees.

Only the binary counts determine total cost. Four-state rows retain the
directions incident to state 3; changes among 0/1/2 are charged separately.
Document validation uses no files. The builder uses only bound public tables.
"""

import re
from collections import defaultdict
from itertools import chain, pairwise, product

from .registry import VIEWS
from .validate import require

FORM = "author_form"
BINARY = ("marine", "marine_broad", "submerged")
COVERAGE = ("all", "direct", "screened", "direct_screened")
RATES = ("1:1", "1:2", "2:1")
DIRECTIONS = ("fromLand", "fromEmergent", "fromSubmerged", "exits")
PUBLISHED = ("kew4", "nuclear", "chen", "onekp")


def _views():
    """G29 view -> (kind, policy, full tree if declared in TEL)."""
    out = {k: ("published", k, None) for k in PUBLISHED}
    out["g10"] = ("locus_fit", "kew4", None)
    for v in VIEWS:
        out[v] = ("historical", v.split("_")[0], "class." + v)
    for level in ("working", "strict"):
        for g in ("g23", "g24", "g25", "g27"):
            layer = "challenged" if (g, level) == ("g23", "strict") else level
            stem = "g27.g25" if g == "g27" else g
            out[f"{g}_{layer}"] = ("anchor", "kew4", f"class.{stem}.{layer}")
        out[f"g27_{level}_linked"] = out[f"g27_{level}"]
        out[f"g26_{level}"] = ("one_history", "expanded", "class.g26.expanded_joint." + level)
        out[f"g28_{level}"] = ("unique", "g27", "class.g28." + level)
        out[f"g28_{level}_min"] = ("minimal_witness", "g27", None)
    return out


VIEWS29 = _views()


def _sample(r, idx):
    sample = r["sampling"]
    n = sample["units"]
    linked = sample["linked"]
    require(
        n == r["observed"] + r["unknown"]
        and 1 < n <= sample["records"] <= sample["coding"]
        and (linked or sample["records"] == sample["coding"])
        and (not linked or sample["kind"] == "anchor")
        and (sample["kind"] not in ("published", "locus_fit", "anchor") or n == sample["records"])
        and n + sample["outside"] <= sample["full"]
        and (sample["boundary"] == "exact") == (sample["outside"] == 0)
        and re.fullmatch(r"tbg[0-9a-f]{20}", sample["material"]),
        "history sampling extent",
    )
    if r["study"] == "plan.g29":
        key = (sample["kind"], sample["policy"], r.get("classification"))
        require(
            VIEWS29.get(r["view"]) == key
            and linked == r["view"].endswith("_linked")
            and r["coverage"] in COVERAGE,
            "wrong G29 treatment or tree",
        )
    if "classification" in r:
        tree = idx[r["classification"]]
        require(
            tree["study"] in idx[r["study"]]["prior"]
            and tree["terminals"] == sample["full"]
            and (tree["space"] == "anchors") == (sample["kind"] == "anchor"),
            "unrelated history classification",
        )


def _condition(r, idx, states):
    require(
        idx[r["study"]]["geometry"] == "histories"
        and (r["observations"] == "observed") == bool(r["observed"])
        and sum(r["stateCounts"].values()) == r["observed"],
        "inconsistent observed states",
    )
    _sample(r, idx)
    actual = {o["root"] for o in r["optima"]}
    allowed = set(map(str, range(states))) if r["root"] == "free" else {r["root"]}
    require(actual and actual <= allowed, "incorrect optimal root")
    if not r["observed"]:
        require(r["score"] == 0 and actual == allowed, "unobserved root alternatives")


def _ties(rows, cost, fields):
    """Every fixed root winning a free comparison contributes all its ties."""
    by = {}
    for r in rows:
        key = (r["study"], r["view"], r["traitCode"], r["coverage"], cost(r))
        roots = by.setdefault(key, {})
        require(r["root"] not in roots, "duplicate history parameters")
        roots[r["root"]] = r
    for roots in by.values():
        if "free" not in roots:
            continue
        free = roots["free"]
        for k, fixed in roots.items():
            if k == "free":
                continue
            options = {tuple(o[j] for j in fields) for o in free["optima"] if o["root"] == k}
            expected = {tuple(o[j] for j in fields) for o in fixed["optima"]}
            require(
                free["score"] <= fixed["score"]
                and options == (expected if free["score"] == fixed["score"] else set()),
                "incorrect free-root optimum",
            )


def forms(items, idx):
    """Direct marine entries and exits are an incomplete projection of an optimum."""
    grouped = defaultdict(dict)
    for r in items:
        _condition(r, idx, 4)
        ordered = r["cost"] == "ordered"
        counts = r["stateCounts"]
        known = {int(k) for k, v in counts.items() if v}
        # Assign all internals and unobserved tips the same root. In free
        # mode every such constant choice provides a valid upper bound.
        for root in range(4) if r["root"] == "free" else [int(r["root"])]:
            upper = sum(counts[str(k)] * (abs(k - root) if ordered else int(k != root)) for k in known)
            require(r["score"] <= upper, "form score above root assignment")
        for o in r["optima"]:
            root = int(o["root"])
            a, b, c, d = (o[k] for k in DIRECTIONS)
            # Every new marine component must include an observed marine
            # tip. Otherwise lowering it to 2 (ordered) or relabeling it to
            # its parent (equal) strictly improves cost. The dual argument
            # relabels a tip-free nonmarine component to 3 after an exit.
            require(
                a + b + c <= counts["3"]
                and d <= r["observed"] - counts["3"]
                and (root == 3 or a + b + c or not (d or counts["3"]))
                and (root != 3 or d or not (a + b + c or r["observed"] - counts["3"])),
                "unreachable marine direction",
            )
            # Each non-root state must be reached by at least one change.
            # Exits explain at most d of the required nonmarine states.
            # The path to the first marine entry contains no marine edge.
            sources = {k for k, v in enumerate((a, b, c)) if v}
            nodes = known | sources | {root}
            span = max(nodes) - min(nodes) if ordered else len(nodes) - 1
            floor = 3 * a + 2 * b + c + d if ordered else a + b + c + d
            extra = max(0, len(nodes - {root, 3}) - d)
            if sources and root != 3:
                first = min(abs(k - root) if ordered else int(k != root) for k in sources)
                extra = max(extra, first)
            require(max(span, floor + extra) <= r["score"], "form score below necessary changes")
        key = (r["study"], r["view"], r["coverage"], r["root"])
        grouped[key][r["cost"]] = r["score"]
    for costs in grouped.values():
        if len(costs) == 2:
            require(costs["equal"] <= costs["ordered"] <= 3 * costs["equal"], "inconsistent form costs")
    _ties(items, lambda r: r["cost"], DIRECTIONS)


def history_context(doc, idx):
    """Enforce one tree extent per view and one observation panel per treatment."""
    seen = {}
    observed = {}
    binary = doc["historyProfiles"]
    for r in chain(binary, doc["formProfiles"]):
        require(("sampling" in r) == ("stateCounts" in r), "missing history sampling context")
        tag = r["study"], r["view"]
        info = (r.get("classification"), r.get("sampling"))
        require(seen.setdefault(tag, info) == info, "changed history view")
        panel = tag + (r["traitCode"], r["coverage"])
        counts = (r["observed"], r["unknown"], r.get("stateCounts"))
        require(observed.setdefault(panel, counts) == counts, "changed history observations")
    for (study, view), (_, sample) in seen.items():
        if study == "plan.g29" and view.endswith("_linked"):
            direct = seen.get((study, view.removesuffix("_linked")))
            if direct:
                require(
                    direct[1]
                    and sample
                    and dict(direct[1], linked=True, coding=sample["coding"]) == sample,
                    "linked coding changed tree or material",
                )
    for r in binary:
        require(r["traitCode"] != FORM, "four-state trait in binary profile")
        if r["study"] == "plan.g29":
            require(
                "sampling" in r
                and r["traitCode"] in BINARY
                and f"{r['costGain']}:{r['costLoss']}" in RATES,
                "wrong binary G29 treatment",
            )
        if "sampling" not in r:  # Standalone generic TEL examples may omit the G29 fields.
            continue
        _condition(r, idx, 2)
        n0, n1 = r["stateCounts"]["0"], r["stateCounts"]["1"]
        for o in r["optima"]:
            require(
                o["gains"] <= n1
                and o["losses"] <= n0
                and (o["root"] == "1" or o["gains"] or not n1)
                and (o["root"] == "0" or o["losses"] or not n0),
                "unreachable binary direction",
            )
    _ties(binary, lambda r: (r["costGain"], r["costLoss"]), ("gains", "losses"))


def _samples(files):
    """Check every induced leaf against the raw occurrence register, without names."""
    from .histories import Slice

    records = {r["record"]: r for r in files.read("tel16.records")}
    focus = {r["record"] for r in files.read("marine_inputs.locators")}
    require(len(focus) == 576 and focus <= records.keys(), "missing G29 focus records")
    members = defaultdict(set)
    for k, r in records.items():
        for policy in ("previous", "expanded", "scoped"):
            members[policy, r[policy]].add(k)
    nodes = defaultdict(list)
    for n in files.read("g29.trees.nodes"):
        nodes[n["view"]].append(n)
    out = {}
    for v in files.read("g29.trees.views"):
        name = v["view"]
        require(name in VIEWS29 and name not in out and name in nodes, "wrong G29 view list")
        kind, policy, _tree = VIEWS29[name]
        linked = name.endswith("_linked")
        require(
            (v["kind"], v["policy"], v["linked"]) == (kind, policy, str(int(linked))),
            "wrong G29 source or linkage",
        )
        # Slice checks the induced topology hash, clade, unit, record and
        # coding counts, distinct records across units and material hash.
        t = Slice(nodes.pop(name), v)
        require(t.tree.records[t.tree.root]["origin"] == v["mrca"], "induced ancestor mismatch")
        individual = policy in PUBLISHED
        use = {k for k in focus if records[k]["study"] == policy} if individual else focus
        require(t.units.keys() == use, "wrong induced material")
        for unit, raw in t.records.items():
            col = "scoped" if policy == "g27" else policy
            expected = {unit} if individual else members[col, unit]
            coding = members["scoped", records[unit]["scoped"]] if linked else expected
            require(
                raw == expected and list(t.coding[unit]) == sorted(coding) and coding <= focus,
                "incomplete history unit or wrong coding records",
            )
        s = dict(
            kind=kind,
            policy=policy,
            linked=linked,
            material=v["material"],
            mrca=v["mrca"],
            topology=v["topology"],
            boundary=v["boundary"],
            outside=int(v["outside_count"]),
            **{k: int(v[k]) for k in ("full", "units", "records", "coding")},
        )
        out[name] = s
    require(not nodes and out.keys() == VIEWS29.keys(), "missing G29 view")
    return out


def _points(value, size):
    rows = [tuple(map(int, q.split(","))) for q in value.split("|")]
    require(
        rows == sorted(set(rows)) and all(len(r) == size and min(r) >= 0 for r in rows),
        "invalid history vectors",
    )
    return rows


def _binary_optimum(front, key, root, rate):
    gain, loss = map(int, rate.split(":"))
    candidates = [
        (x * gain + y * loss, (int(k), x, y))
        for k in ("0", "1")
        if root in ("free", k)
        for x, y in front[(*key, k)]
    ]
    score = min(x for x, _ in candidates)
    return score, [p for x, p in candidates if x == score]


def assemble_histories(doc, files):
    """Reproduce the 39 × 132 fixed-tree parameter rows and their observations."""
    samples = _samples(files)
    observations = {}
    for r in files.read("g29.results.observations"):
        key = (r["view"], r["field"], r["scope"])
        n = 4 if r["field"] == FORM else 2
        counts = dict(zip(map(str, range(n)), map(int, r["counts"].split(",")), strict=True))
        require(key not in observations and min(counts.values()) >= 0, "invalid observation counts")
        observations[key] = {
            "observations": r["evidence"],
            "observed": int(r["observed"]),
            "unknown": int(r["unknown"]),
            "stateCounts": counts,
        }
    require(
        observations.keys() == set(product(samples, (*BINARY, FORM), COVERAGE)), "G29 observations grid"
    )
    front = {}
    for r in files.read("g29.results.frontiers"):
        key = (r["view"], r["field"], r["scope"], r["root"])
        points = _points(r["points"], 2)
        require(
            key not in front and all(a < c and b > d for (a, b), (c, d) in pairwise(points)),
            "invalid binary frontier",
        )
        front[key] = points
    require(front.keys() == set(product(samples, BINARY, COVERAGE, ("0", "1"))), "G29 frontier grid")
    pending = {
        (*key, root, cost)
        for key in observations
        for root in ("0", "1", "free")
        for cost in (("equal", "ordered") if key[1] == FORM else RATES)
    }
    binary = []
    four = []
    for r in files.read("g29.results.exact"):
        view, trait, scope, root, cost = cell = tuple(
            r[k] for k in ("view", "field", "scope", "root", "cost")
        )
        require(cell in pending, "unknown or repeated fixed-tree case")
        pending.remove(cell)
        key = cell[:3]
        score = int(r["score"])
        profile = dict(
            id="h29." + ".".join(cell).replace(":", "-"),
            study="plan.g29",
            evidence=["ev16.g29"],
            view=view,
            traitCode=trait,
            coverage=scope,
            root=root,
            score=score,
            sampling=samples[view].copy(),
            **observations[key],
        )
        profile["stateCounts"] = profile["stateCounts"].copy()
        if tree := VIEWS29[view][2]:
            profile["classification"] = tree
        if trait == FORM:
            optima = [
                dict(root=str(k), **dict(zip(DIRECTIONS, v, strict=True)))
                for k, *v in _points(r["optima"], 5)
            ]
            four.append(dict(profile, cost=cost, optima=optima))
        else:
            points = _points(r["optima"], 3)
            require(
                (score, points) == _binary_optimum(front, key, root, cost), "binary frontier mismatch"
            )
            x, y = map(int, cost.split(":"))
            optima = [{"root": str(k), "gains": a, "losses": b} for k, a, b in points]
            binary.append(dict(profile, costGain=x, costLoss=y, optima=optima))
    require(not pending and len(binary) == 4212 and len(four) == 936, "missing G29 fixed-tree case")
    doc["historyProfiles"].extend(binary)
    doc["formProfiles"].extend(four)
