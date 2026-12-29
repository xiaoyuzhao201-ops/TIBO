"""Verify later branch decisions against fixed G33 arms, coverage, marker counts and topology."""

from collections import defaultdict
from itertools import product
from math import prod
from operator import itemgetter

from .grass_counts import margins, unpack
from .kew_prior import expand
from .study_followup_scope import ARMS, RESOLVED, panel, read_manifest, series_at
from .validate import require
from .window_counts import DIRECTIONS, exact

LAYERS = ("working", "strict", "whole_working", "whole_strict")
PRIMARY = ("base", "a", "b")
ROLES = (*PRIMARY, "common")
VERSIONS = {"1": "1.1", "2": "2.1", "3": "3.0", "4": "4.0"}


def index(files, role, *keys):
    by = itemgetter(*keys)
    return {by(r): r for r in files.read(role)}


def agrees(row, **expected):
    require(
        all(str(v) == row[k] for k, v in expected.items()),
        "changed observation " + str(expected)[:160],
    )


def check_grass(files, genes):
    # Only the main native, single-part marker panel can change a branch.
    original = set(int(r["left"]) for r in files.read("kew3_pair.pairs"))
    grass = {int(r["left"]) for r in files.read("g35.inputs.materials") if r["main"] == "1"}
    projected = index(files, "g35.results.questions", "test")
    keep = set()
    for matrix in files.read("g33.inputs.matrix"):
        arms = expand(matrix, original)
        intersection = {k: sorted(arms[k] & grass) for k in ARMS}
        if all(intersection.values()):
            key = matrix["test"]
            keep.add(key)
            agrees(projected[key], **{k: ",".join(map(str, v)) for k, v in intersection.items()})
    require(keep == projected.keys(), "wrong GPWG question overlap")

    votes = defaultdict(list)
    for r in files.read("g35.counts.native"):
        if r["panel"] == "main" and r["gene"] in genes:
            v = tuple(int(r[k]) for k in DIRECTIONS)
            require(min(v) >= 0 and sum(v) == prod(int(r[k]) for k in ARMS), "GPWG count total")
            if sum(v):
                votes[r["test"]].append((genes[r["gene"]], v))
    current = {}
    for r in files.read("g35.results.profiles"):
        if r["mode"] == "native" and r["side"] == "main":
            agrees(r, **exact(votes[r["test"]])[0])
            current[r["test"]] = r["vote"]
    require(current.keys() == keep, "missing GPWG test")
    return current


def check_early(doc, files, genes, scores):
    """Check release order against G34 and the actual three-way G37 integer arrays."""
    require(
        list(files.read("g36.results.contexts")) == list(files.read("g34.results.contexts")),
        "G36 changed G34 question roles",
    )
    baseline = {r["test"]: r for r in doc["quartetTransitions"]}
    ledger = index(files, "g36.inputs.ledger", "version", "gene")
    recorded = index(files, "g36.results.margins", "mode", "gene", "test", "version")
    profiles = index(files, "g36.results.profiles", "mode", "test", "version")
    treatments = ("134", "234", "1234", "234x", "1234x")
    quantities = defaultdict(list)
    joint = {}
    for r in files.read("g36.counts.windows"):
        mode, gene, test = r["mode"], r["gene"], r["test"]
        require(mode in treatments and test in baseline and gene in genes, "unknown G36 cell")
        versions = [VERSIONS[i] for i in mode.removesuffix("x")]
        missing = ",".join(v for v in versions if ledger[v, gene]["missing_file"] == "1")
        sizes = tuple(int(r[k]) for k in ARMS)
        require(r["missing"] == missing and (not missing or not any(sizes)), "G36 missing file")
        cells = unpack(dict(r, cells=r["counts"]), len(versions))
        for v, counts in zip(versions, margins(cells, len(versions)), strict=True):
            if cells:
                agrees(
                    recorded.pop((mode, gene, test, v)),
                    xz=counts[0],
                    xy=counts[1],
                    yz=counts[2],
                    u=counts[3],
                    n=sum(counts),
                )
                quantities[mode, test, v].append((genes[gene], counts))
            if mode in ("134", "234"):
                joint[mode, v, test, gene] = sizes + counts
    require(not recorded, "unexpected measured G36 marker")
    comparison = index(files, "g36.results.comparison", "mode", "test")
    for mode, test in product(treatments, baseline):
        votes = {}
        for k in mode.removesuffix("x"):
            v = VERSIONS[k]
            obs = quantities[mode, test, v]
            result = exact(obs)[0]
            agrees(profiles.pop((mode, test, v)), **result)
            votes["k" + k] = result["vote"]
            if mode in ("134", "234"):
                agrees(scores["m" + mode + "_" + k, test], **result)
        r = comparison.pop((mode, test))
        b = baseline[test]
        before = (b["matchedRight"], b["matchedLeft"])
        old = before[0] != before[1] and set(before) <= set(RESOLVED)
        new = votes["k3"] != votes["k4"] and {votes["k3"], votes["k4"]} <= set(RESOLVED)
        status = (
            "missing"
            if not obs
            else ("retained" if new else "lost")
            if old
            else "new"
            if new
            else "not_opposed"
        )
        agrees(
            r,
            M3=before[0],
            M4=before[1],
            M_opposed=int(old),
            opposed=int(new),
            status=status,
            usable=len(obs),
            choices=sum(sum(c) for _, c in obs),
            **votes,
        )
    require(not profiles and not comparison, "unexpected G36 test")
    info = read_manifest(files)
    for mode in ("134", "234"):
        for k in mode:
            raw = panel(files.base, info, "m" + mode + "_" + k)
            for t in baseline:
                cells = series_at(raw, info["tests"].index(t), len(info["tests"]))
                for gene, cell in zip(info["genes"], cells, strict=True):
                    require(
                        cell == joint.pop((mode, VERSIONS[k], t, gene)),
                        "G36 / G37 integer mismatch",
                    )
            del raw
    require(not joint, "unmapped three-release condition")


def grass_state(votes):
    if not votes:
        return "not_challenged"
    if {"xy", "yz"}.intersection(votes):
        return "counter"
    if set(votes) == {"missing"}:
        return "uncovered"
    if "missing" in votes:
        return "partial"
    return "supports" if set(votes) == {"xz"} else "insufficient"


def scope_flags(x, y):
    reverse = {"xy", "yz"}
    return dict(
        counter=int(x == y and x in reverse),
        opposite=int(x != y and {x, y} <= set(RESOLVED)),
        either=int(bool({x, y} & reverse)),
        one=int((x in reverse) != (y in reverse)),
        support=int(x == y == "xz"),
    )


def screen(rows):
    if not rows:
        return "not_challenged"
    for flag, label in (("counter", "counter"), ("opposite", "opposite"), ("either", "one_scope")):
        if any(r[flag] == "1" for r in rows):
            return label
    if not any(int(r["n_native"]) for r in rows):
        return "uncovered"
    if not any(int(r["n_shared"]) for r in rows):
        return "native_only"
    if not all(int(r["n_shared"]) for r in rows):
        return "partial"
    return "supports" if all(r["support"] == "1" for r in rows) else "insufficient"


def check_screen(doc, files, grass, scores):
    comparisons = index(files, "g37.results.comparison", "early", "test")
    usages = defaultdict(set)
    positions = index(files, "g37.results.conditions", "node", "b_sha256", "role", "early")
    earlier = index(files, "g35.results.cases", "node", "opponent")
    by_node = defaultdict(set)
    for r in files.read("g33.inputs.cases"):
        subject, opponent = r["node"], r["b_sha256"]
        a = earlier.pop((subject, opponent))
        agrees(
            a,
            published=r["published"],
            current=grass_state([grass.get(r[k], "missing") for k in PRIMARY]),
        )
        for zone in ROLES:
            t = r[zone]
            agrees(a, **{zone: t, zone + "_vote": grass.get(t, "missing") if t else "undefined"})
            if not t:
                continue
            usages[t].add(zone)
            if zone in PRIMARY:
                by_node[subject].add(t)
            for v in "12":
                check = positions.pop((subject, opponent, zone, v))
                agrees(
                    check,
                    **dict(comparisons[v, t], primary=int(zone in PRIMARY)),
                    published=r["published"],
                )
    require(not positions and not earlier, "extra opposition context")
    require(set(comparisons) == set(product("12", usages)), "unpaired early question")
    for (v, t), r in comparisons.items():
        n, m = scores["n" + v, t], scores[f"m{v}34_{v}", t]
        agrees(
            r,
            n_native=n["usable"],
            n_shared=m["usable"],
            native=n["vote"],
            shared=m["vote"],
            native0=n["half0"],
            native1=n["half1"],
            shared0=m["half0"],
            shared1=m["half1"],
            k3=scores[f"m{v}34_3", t]["vote"],
            k4=scores[f"m{v}34_4", t]["vote"],
            primary=int(bool(usages[t].intersection(PRIMARY))),
            **scope_flags(n["vote"], m["vote"]),
        )
    before = index(files, "g35.results.decisions", "node")
    after = index(files, "g37.results.decisions", "node")
    require(
        before.keys() == after.keys() == {d["node"] for d in doc["branchDecisions"]},
        "branch scope drift",
    )
    for d in doc["branchDecisions"]:
        node = d["node"]
        tests = by_node[node]
        a, b = before[node], after[node]
        require(d["tests"] == len(tests), "G33 primary set changed")
        first = grass_state([grass.get(t, "missing") for t in tests])
        agrees(
            a,
            id=d["group"],
            state=first,
            prior=d["decision"],
            total=len(tests),
            working_before=int(d["keepWorking"]),
            strict_before=int(d["keepStrict"]),
        )
        paired = [comparisons[v, t] for v, t in product("12", tests)]
        current = screen(paired)
        agrees(
            b,
            id=d["group"],
            g33=d["decision"],
            g35=first,
            state=current,
            questions=len(paired),
            double=sum(int(r["counter"]) for r in paired),
            either=sum(int(r["either"]) for r in paired),
            native=sum(bool(int(r["n_native"])) for r in paired),
            shared=sum(bool(int(r["n_shared"])) for r in paired),
        )
        for key in LAYERS:
            level = key.removeprefix("whole_")
            exists = d["keep" + level.title()] and first != "counter"
            if level != key:
                exists &= any(e["layer"] == level and e["status"] == "one" for e in d["extensions"])
            require(
                a[key] == b["before_" + key] == str(int(exists))
                and b[key] == str(int(exists and current != "counter")),
                "inconsistent contraction",
            )
    return before, after


def classifications(doc, files, before, after):
    original = {r["id"]: r for r in doc["classifications"]}
    changed = index(files, "g37.results.parents", "layer", "id")
    for layer in LAYERS:
        old = index(files, "g33.results." + layer, "id")
        new = index(files, "g37.results." + layer, "id")
        field = "target" if layer.startswith("whole_") else "id"
        suffix = layer.replace("_", ".")
        parent = original["class.g33." + suffix]
        require(new.keys() <= old.keys(), "new branch in contraction")
        for entries, decisions in ((old, before), (new, after)):
            actual = {
                r["source"]: r[field] for r in entries.values() if r["parent"] and not r["sample"]
            }
            expected = {k: r["id"] for k, r in decisions.items() if r[layer] == "1"}
            require(actual == expected, "wrong membership or projection " + layer)
        for k, r in old.items():
            if k not in new:
                require(not r["sample"] and r["parent"], "lost terminal or root")
                continue
            p = r["parent"]
            while p and p not in new:
                p = old[p]["parent"]
            require(new[k] == dict(r, parent=p), "contraction changed label or skipped parent")
            if p != r["parent"]:
                agrees(changed.pop((layer, k)), before=r["parent"], parent=p)
        for tag, window, entries in (("g35", "gpwg", old), ("g37", "early", new)):
            entry = dict(
                parent,
                id=f"class.{tag}.{suffix}",
                study="plan." + tag,
                evidence=["ev16." + tag],
                window=window,
                contractionOf=parent["id"],
                topology="file." + ("g33" if tag == "g35" else "g37") + ".results." + layer,
                groups=len(entries) - 1 - parent["terminals"],
            )
            if "projectionOf" in entry:
                entry["projectionOf"] = f"class.{tag}." + entry["layer"]
            doc["classifications"].append(entry)
            parent = entry
    require(not changed, "unexpected changed parent")


def check_decisions(doc, files):
    genes = {r["gene"]: i for i, r in enumerate(files.read("maundia.loci"))}
    scores = index(files, "g37.profiles.scores", "panel", "test")
    grass = check_grass(files, genes)
    check_early(doc, files, genes, scores)
    before, after = check_screen(doc, files, grass, scores)
    classifications(doc, files, before, after)
