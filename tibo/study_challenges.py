"""Connect original source branches, projected crossings and ordered quartet tests."""

from collections import defaultdict

from .exterior import Layers, listed
from .kew_prior import Tests, crossing_masks, extent, sha, species_tree
from .study_groups import LEVELS
from .study_members import extensions
from .validate import require


def paired_trees(files, groups):
    paired = {}
    runs = {}
    for pair in files.read("kew3_pair.pairs"):
        left = int(pair["left"])
        runs[left] = pair["runs"]
        paired[int(pair["k3_row"])] = left
        require(
            pair["record"] == groups.tips[left]
            and pair["sample"] == f"k4-s{left:05d}"
            and "," not in pair["runs"],
            "unmatched Kew pair",
        )
    require(len(paired) == len(runs) == len(set(runs.values())) == 7239, "non-unique material pairs")
    pool = sum(1 << (k - 1) for k in runs)
    left_tree = Layers(
        (r["node"], r["parent"], (1 << (int(r["left"]) - 1)) & pool if r["left"] else 0)
        for r in files.read("g27.g23.inputs.scaffold")
    )
    source = files.read("kew3.numeric.topologies")
    raw = next(source)
    source.close()
    require(raw["locus"] == "species", "expected Kew 3.0 source tree")
    right_tree, tips, branches = species_tree(raw["tree"].encode("ascii"), paired)
    require(
        left_tree.members[left_tree.names[0]] == pool == right_tree.members[right_tree.names[0]],
        "unequal pairs",
    )
    sizes = extent(10709, right_tree, set(branches))
    by_b = defaultdict(list)
    for key, row in zip(branches[1:], files.read("g33.inputs.published"), strict=True):
        b = right_tree.members[key]
        by_b[b].append(key)
        require(
            row["node"] == key
            and row["parent"] == right_tree.parents[key]
            and int(row["full"]) == sizes[key]
            and int(row["projected"]) == b.bit_count()
            and row["sha256"] == sha(listed(b)),
            "wrong original opponent",
        )
    return pool, left_tree, right_tree, tips, by_b, runs


def project(files, groups):
    pool, left, right, tips, by_b, runs = paired_trees(files, groups)
    candidate = groups.trees["g31.n.working"]
    strict = groups.trees["g31.n.strict"]
    expected = set()
    positions = {}
    for r in files.read("g33.inputs.candidates"):
        node = r["node"]
        a = left.members[node]
        size = a.bit_count()
        opponents = set()
        if size < 2:
            label = "singleton" if size else "empty"
        elif a == pool:
            label = "universe"
        elif a in by_b:
            label = "displayed"
        else:
            opponents = crossing_masks(a, right, tips)
            label = "crossing" if opponents else "compatible"
            expected.update((node, sha(listed(b))) for b in opponents)
        require(
            groups.sources[node] == r["id"]
            and r["parent"] == left.parents[node]
            and r["id"] in candidate
            and (r["id"] in strict) == bool(int(r["strict"]))
            and groups.anchor.n(node) == int(r["full"])
            and int(r["projected"]) == size
            and r["sha256"] == sha(listed(a))
            and label == r["status"]
            and int(r["opponents"]) == len(opponents)
            and int(r["source_opponents"]) == sum(len(by_b[b]) for b in opponents),
            "different Kew projection " + node,
        )
        positions[node] = r
    require(len(positions) == len(candidate), "missing initial candidates")
    competition = defaultdict(list)
    bank = Tests(pool)
    for case in files.read("g33.inputs.cases"):
        node = case["node"]
        names = case["published"].split(",")
        b = right.members[names[0]]
        a = left.members[node]
        require(
            (node, case["b_sha256"]) in expected
            and case["b_sha256"] == sha(listed(b))
            and case["a_sha256"] == positions[node]["sha256"]
            and by_b[b] == names
            and case["id"] == groups.sources[node]
            and case["strict"] == positions[node]["strict"],
            "lost or misplaced opponent",
        )
        expected.remove((node, case["b_sha256"]))
        x, z, y, d = a & b, a & ~b, b & ~a, pool & ~(a | b)
        pa, da = left.nearest(node, d)
        pb, db = right.nearest(names[0], d)
        require(
            pa == case["a_ancestor"]
            and pb == case["b_ancestor"]
            and all(right.nearest(n, d) == (pb, db) for n in names),
            "exterior not from original ancestors",
        )
        trial = {
            "candidate": case["a_sha256"],
            "opponent": case["b_sha256"],
            "branches": names,
            "leftAncestor": pa,
            "rightAncestor": pb,
        }
        for zone, name, outer in (
            ("base", "base", d),
            ("a", "nearLeft", da),
            ("b", "nearRight", db),
            ("common", "common", da & db),
        ):
            key = bank.add(x, z, y, outer)
            require(key == case[zone], "changed test material")
            if key:
                trial[name] = key
        competition[node].append(trial)
    require(not expected, "missing projected challenge")
    for records, role in ((bank.tests, "tests"), (bank.matrix, "matrix")):
        computed = {r["test"]: {k: str(v) for k, v in r.items()} for r in records}
        require(
            len(computed) == len(records)
            and computed == {r["test"]: r for r in files.read("g33.inputs." + role)},
            "changed ordered quartet matrix",
        )
    return positions, competition, {key: arms for arms, key in bank.index.items()}, runs


def panel_records(doc, files):
    coverage = {r["test"]: r["pattern"] for r in files.read("g33.counts.coverage")}
    panels = defaultdict(list)
    for r in files.read("g33.counts.panels"):
        tag, side, w = r["test"], r["side"], r["window"]
        pattern = coverage[tag]
        extra = "B" + ("K" if side == "left" else "Z")
        mask = {"M": "M", "S": "M", "N": "M" + extra, "E": extra}[w]
        require(
            len(pattern) == 353
            and set(pattern) <= set("MBKZ.")
            and all(sum(c in mask for c in pattern[k::2]) == int(r[f"n{k}"]) for k in (0, 1)),
            "different measured locus sets",
        )
        panels[tag].append(
            {
                "side": side,
                "window": w,
                "usable": int(r["usable"]),
                "direction": r["vote"],
                "nEven": int(r["n0"]),
                "nOdd": int(r["n1"]),
                "even": r["half0"],
                "odd": r["half1"],
            }
        )
    require(panels.keys() == coverage.keys(), "panel coverage mismatch")
    for r in files.read("g33.inputs.tests"):
        tag = r["test"]
        doc["quartetPanels"].append(
            dict(
                id=tag,
                evidence=["ev16.g33"],
                study="plan.g33",
                matrix="file.g33.inputs.matrix",
                measurements="file.g33.counts.panels",
                digest=r["sha256"],
                windows=panels.pop(tag),
                **{k: int(r[k]) for k in "xzyd"},
            )
        )
    require(not panels, "panel without an ordered test")


def decision_id(node):
    return "decision." + node


def assemble_challenges(doc, files, groups):
    claims = extensions(files, groups)
    positions, competition, arms, runs = project(files, groups)
    panel_records(doc, files)
    for r in files.read("g33.results.decisions"):
        node = r["node"]
        key = r["id"]
        p = positions.pop(node)
        require(
            all(r[k] == p[k] for k in ("node", "id", "full", "projected", "status", "opponents"))
            and p["strict"] == r["original_strict"],
            "decision context mismatch",
        )
        groups.remember(key, groups.anchor.descendants(node), 10)
        extra = {}
        if r["MN_halves"]:
            extra["halves"] = bool(int(r["MN_halves"]))
        ext = []
        for level in LEVELS:
            keep = bool(int(r["MN_" + level]))
            require(keep == (key in groups.trees["g33." + level]), "decision differs from actual tree")
            if key in groups.trees["g31.n." + level]:
                item = claims[key, level]
                require(
                    r["g28_" + level] == item["status"]
                    and (keep and "unique" in item)
                    == (key in groups.projections["g33.whole." + level]),
                    "membership result differs from display",
                )
                ext.append(item)
        doc["branchDecisions"].append(
            dict(
                id=decision_id(node),
                evidence=["ev16.g28", "ev16.g31", "ev16.g33"],
                study="plan.g33",
                group=key,
                node=node,
                working="class.g33.working",
                strict="class.g33.strict",
                starting="class.g31.n.working",
                priorStrict="class.g31.n.strict",
                sourceStrict=bool(int(r["original_strict"])),
                earlierDispute=bool(int(r["disputed"])),
                projection=r["status"],
                visible=int(r["projected"]),
                opponents=int(r["opponents"]),
                tests=int(r["tests"]),
                matched=r["M"],
                native=r["N"],
                decision=r["MN"],
                keepWorking=bool(int(r["MN_working"])),
                keepStrict=bool(int(r["MN_strict"])),
                comparisons=competition.pop(node, []),
                extensions=ext,
                **extra,
            )
        )
    require(not competition and not positions, "incomplete branch outcomes")
    doc["memberSets"] = [groups.groups[k] for k in sorted(groups.groups)]
    return arms, runs
