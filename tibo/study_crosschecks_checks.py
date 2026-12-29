"""Independent cross-table tests for the new TEL research projections."""

from collections import Counter, defaultdict

from .study_conditions_checks import edge, indexed, key
from .validate import require


def conflicts(files):
    residual = defaultdict(set)
    for r in files.read("g61.results.edges"):
        if (r["mask"], r["window"], r["change"]) == ("7", "base_A", "same"):
            residual[r["panel"]].add(edge(r))
    materials = indexed(files, "g64.results.materials", "record")
    observed = defaultdict(set)
    for r in files.read("g64.results.edges"):
        observed[r["panel"]].add(edge(r))
        shared = set(r["records"].split(",")) & set(r["other_records"].split(","))
        require(shared == set(r["shared"].split(",")) and shared <= materials.keys(),
                "G64 records at both endpoints")
    require(observed == residual, "G64 residual edges")
    for r in files.read("g64.results.summary"):
        require(len(observed[r["panel"]]) == int(r["pairs"]) == int(r["shared"]), "G64 summary")
    native = defaultdict(set)
    for r in files.read("g44.results.edges"):
        if r["layer"] == "working" and r["scope"] == "split":
            native[r["panel"]].add(edge(r))
    choices = defaultdict(dict)
    for r in files.read("g67.results.decisions"):
        choices[r["panel"], r["rule"]][r["node"], r["block"], "in"] = int(r["retained"])
    for r in files.read("g67.results.summary"):
        answers = choices.pop((r["panel"], r["rule"]))
        withdrawn = {k for k, v in answers.items() if not v}
        pairs = native[r["panel"]]
        remaining = sum(pair.isdisjoint(withdrawn) for pair in pairs)
        require(len(answers) == int(r["before"]) and sum(answers.values()) == int(r["kept"])
                and len(pairs) == int(r["original"]) and remaining == int(r["remaining"])
                and int(r["feasible"]) == int(not remaining), "G67 fixed exclusions")
    require(not choices, "G67 missing summary")


def withdrawals(files):
    anchors = indexed(files, "g66.results.anchors", "position")
    groups = defaultdict(dict)
    cohort = key("layer mask")
    for r in files.read("g66.results.cohorts"):
        groups[cohort(r)][int(r["index"])] = r
    baseline = indexed(files, "g46.results.summary", "panel layer mask policy")
    conditions = indexed(files, "g66.results.conditions", "layer mask")
    for k, group in groups.items():
        summary = conditions[k]
        unused = set(anchors)
        for j, r in group.items():
            if j:
                xs = r["anchors"].split(",")
                require(len(xs) == len(set(xs)) == int(r["count"]) and set(xs) <= unused,
                        "G66 repeated reference")
                unused.difference_update(xs)
        control = group[0]
        require(not control["anchors"] and len(unused) == int(control["count"])
                and len(group) == int(summary["classes"]) and len(anchors) == int(summary["cases"])
                and control["conflicts"] == baseline["g40", *k, "split"]["conflicts"] == summary["conflicts_zero"]
                and sum(int(r["count"]) for r in group.values() if r["conflicts"] == "0")
                == int(summary["hard_feasible"]), "G66 controls and complementary cohort")
    zero, stable = defaultdict(set), defaultdict(set)
    for r in files.read("g66.results.members"):
        k = cohort(r)
        group = groups[k]
        masks = [int(r[name], 16) for name in ("loss_mask", "change_mask")]
        require(not masks[0] & masks[1] and int(r["zero_same"]) == int(not ((masks[0] | masks[1]) & 1)),
                "G66 control failure")
        for mask, field in zip(masks, ("lost", "changed"), strict=True):
            n = 0
            while mask:
                bit = mask & -mask
                n += int(group[bit.bit_length() - 1]["count"])
                mask ^= bit
            require(n == int(r[field]), "G66 cohort weights")
        if r["zero_same"] == "1":
            zero[k].add(r["node"])
        if not any(masks):
            stable[k].add(r["node"])
    for k, r in conditions.items():
        require(len(zero[k]) == int(r["zero_same"]) and len(stable[k]) == int(r["all_same"]),
                "G66 fixed members")
    for r in files.read("g66.results.summary"):
        layer, mask = cohort(r)
        active = ("3", "5", "6") if mask == "all" else (mask,)
        separately = stable[layer, "7"].intersection(*(zero[layer, m] for m in active))
        joint = separately.intersection(*(stable[layer, m] for m in active))
        require(len(separately) == int(r["separate"]) and len(joint) == int(r["joint"]),
                "G66 combined withdrawals")


def histories(files):
    original = {(r["score"], r["optima"]): (r["trees"], r["pairs"])
                for r in files.read("g62.results.spectrum")
                if key("panel layer representative treatment root cost")(r)
                == ("g40", "strict", "", "native", "0", "1:1")}
    counts = Counter()
    active = Counter()
    for r in files.read("g65.results.spectrum"):
        case = r["case"]
        if case == "free":
            require(original.pop((r["score"], r["optima"])) == (r["trees"], r["pairs"]),
                    "G65 unrestricted G62 distribution")
        n = int(r["local_pairs"])
        counts[case] += n
        active[case] += int(n > 0)
        require(bool(n) == bool(int(r["trees"])) == bool(int(r["pairs"])), "G65 zero support")
    require(not original, "G65 missing class")
    for r in files.read("g65.results.summary"):
        require(counts[r["case"]] == int(r["local_pairs"]) and active[r["case"]] == int(r["classes"]),
                "G65 restricted counts")
    for r in files.read("g68.results.scenarios"):
        if r["case"] in ("same_source", "full"):
            matched = r["case"] == "full"
            case = r["source"] if matched else "free"
            require(counts[case] == int(r["local_pairs"]) and active[case] == int(r["classes"])
                    and r["status"] == ("testable" if matched else "untestable"),
                    "G68 identity versus name matching")
    rules = indexed(files, "g68.results.rules", "id")
    minima = defaultdict(list)
    for r in files.read("g68.results.minimal"):
        ids = set(r["rules"].split(","))
        require(ids <= rules.keys() and len(ids) == int(r["size"]), "G68 rule references")
        minima[r["test"]].append(ids)
    for r in files.read("g68.results.properties"):
        sets = minima[r["test"]]
        require(len(sets) == int(r["minimal"]) and min(map(len, sets)) == int(r["smallest"])
                and not any(x <= y for i, x in enumerate(sets) for j, y in enumerate(sets) if i != j),
                "G68 incomparable minima")


def check(files):
    conflicts(files)
    withdrawals(files)
    histories(files)
