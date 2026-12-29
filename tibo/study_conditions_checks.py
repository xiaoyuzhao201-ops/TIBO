"""Cross-study consistency checks for the conditional evidence tables.

File digests bind all fields. These checks recompute selected claims from the
tables. They neither re-fit the molecular trees nor re-score raw trait records.
"""

from collections import Counter, defaultdict
from operator import itemgetter

from .validate import loads, require


def key(fields):
    return itemgetter(*fields.split())


def indexed(files, role, fields):
    get = key(fields)
    return {get(row): row for row in files.read(role)}


def edge(row):
    return frozenset((key("node block action")(row), key("other_node other_block other_action")(row)))


def demand_counts(files):
    original = indexed(files, "g44.results.cases", "panel layer scope")
    counts = Counter()
    for r in files.read("g46.normalized.requests"):
        for panel, layer, scope in original:
            if scope == "split" and r[layer] == "1":
                counts[panel, layer, int(r["mask_" + panel])] += 1
    conflicts = defaultdict(list)
    for r in files.read("g46.results.conflicts"):
        conflicts[key("panel layer mask")(r)].append(edge(r))
    summary = indexed(files, "g46.results.summary", "panel layer mask policy")
    for (panel, layer, scope), base in original.items():
        if scope != "split":
            continue
        for mask in range(8):
            group = panel, layer, str(mask)
            hard = summary[*group, "split"]
            deferred = summary[*group, "split_deferred"]
            edges = conflicts[group]
            vertices = set().union(*edges)
            n = sum(counts[panel, layer, m] for m in range(8) if m & mask)
            require(int(hard["requests"]) == n and int(hard["conflicts"]) == len(edges)
                    and int(hard["feasible"]) == int(not edges)
                    and bool(hard["unique"]) == (not edges)
                    and int(deferred["requests"]) == n - len(vertices)
                    and deferred["feasible"] == "1", "G46 hard versus deferred")
            if mask == 7:
                require(hard["requests"] == base["demands"]
                        and deferred["unique"] == base["deferred_unique"], "G44/G46 baseline")


def conflict_sizes(files, study, fields):
    """Expand case bits per edge, counting each deferred endpoint at most once."""
    counts = Counter()
    vertices = defaultdict(set)
    for row in files.read(study + ".results.conflicts"):
        group = key(fields)(row)
        pair = edge(row)
        mask = int(row["mask"], 16)
        if "cases" in row:
            require(mask.bit_count() == int(row["cases"]), "withdrawal case count")
        while mask:
            bit = mask & -mask
            k = group, bit.bit_length() - 1
            counts[k] += 1
            vertices[k].update(pair)
            mask ^= bit
    return counts, vertices


def markers(files, study):
    cross = study == "g49"
    group = key("treatment layer" if cross else "layer")
    counts, vertices = conflict_sizes(files, study, "treatment layer" if cross else "layer")
    fields = ("treatment " if cross else "") + "layer panel position"
    solutions = indexed(files, study + ".results.solutions", fields)
    totals = Counter()
    feasible = Counter()
    seen = set()
    for r in files.read(study + ".results.runs"):
        k = group(r), int(r["case"])
        seen.add(k)
        s = solutions.pop(key(fields)(r))
        require(counts[k] == int(s["conflicts"]) == int(r["conflicts"])
                and int(r["hard_feasible"]) == int(not counts[k])
                and len(vertices[k]) == int(s["deferred"]) == int(r["deferred"])
                and int(s["requests"]) - len(vertices[k]) == int(r["retained"])
                and s["locus"] == r["locus"] and s["newly_unique"] == r["newly_unique"],
                study + " conflict masks and diagnostic solutions")
        totals[r["layer"]] += 1
        feasible[r["layer"]] += int(r["hard_feasible"])
    require(not solutions and counts.keys() <= seen, study + " unpaired withdrawal")
    if cross:
        for r in files.read("g49.results.joint"):
            require(totals[r["layer"]] == int(r["conditions"])
                    and feasible[r["layer"]] == int(r["feasible"]), "G49 combined conditions")


def references(files):
    counts, vertices = conflict_sizes(files, "g54", "layer policy")
    indices = indexed(files, "g54.results.index", "layer policy anchor")
    positions = indexed(files, "g57.positions.index", "layer anchor")
    total = Counter()
    feasible = Counter()
    for r in files.read("g54.results.solutions"):
        group = key("layer policy")(r)
        k = group, int(indices.pop((*group, r["anchor"]))["index"])
        ok = not counts[k]
        require(counts[k] == int(r["conflicts"]) and len(vertices[k]) == int(r["deferred"]),
                "G54 reference conflict masks")
        if r["anchor"]:
            total[group] += 1
            feasible[group] += ok
        if r["policy"] == "split":
            x = positions.pop(key("layer anchor")(r))
            require(int(x["hard_feasible"]) == int(ok)
                    and x["policy"] == ("split" if ok else "split_deferred"),
                    "G57 reference feasibility")
    require(not indices and not positions, "G54/G57 unpaired reference")
    for r in files.read("g54.results.summary"):
        group = key("layer policy")(r)
        require(total[group] == int(r["withdrawals"]) and feasible[group] == int(r["hard_feasible"]),
                "G54 summary excludes controls")


def windows(files):
    original = defaultdict(set)
    for r in files.read("g44.results.edges"):
        if r["layer"] == "working" and r["scope"] == "split":
            original[r["panel"]].add(edge(r))
    changes = defaultdict(set)
    get = key("panel mask window")
    for r in files.read("g61.results.actions"):
        require(r["change"] == "removed", "unexpected new window demand")
        changes[get(r)].add(key("node block action")(r))
    actual = defaultdict(set)
    for r in files.read("g61.results.edges"):
        actual[get(r), r["change"]].add(edge(r))
    feasible = Counter()
    cases = Counter()
    for r in files.read("g61.results.cases"):
        panel = r["panel"]
        k = get(r)
        prior = original[panel]
        retained = {pair for pair in prior if pair.isdisjoint(changes[k])}
        require(actual[k, "same"] == retained and actual[k, "lost"] == prior - retained
                and len(retained) == int(r["conflicts"]) and int(r["feasible"]) == int(not retained)
                and len(set().union(*retained)) == int(r["deferred"]), "G61 window graph")
        cases[panel] += 1
        feasible[panel] += not retained
    for r in files.read("g61.results.summary"):
        p = r["panel"]
        require(cases[p] == int(r["cases"]) and feasible[p] == int(r["feasible"])
                and bool(feasible[p]) == bool(r["hard_unique"]), "G61 missing hard fit")


def check(files):
    demand_counts(files)
    markers(files, "g47")
    markers(files, "g49")
    references(files)
    windows(files)
    from .study_conditions_histories import eminium, old_trees, refinements

    eminium(files)
    refinements(files)
    old_trees(files)
    scope_checks(files)


def scope_checks(files):
    # Empty domains have no observed thresholds. Absence of a threshold row is intentional.
    domain = key("panel layer domain")
    nonempty = {domain(r): r["placements"] for r in files.read("g48.domains.domains")
                if int(r["placements"])}
    measured = Counter()
    for r in files.read("g48.results.thresholds"):
        require(nonempty[domain(r)] == r["placements"], "G48 placements")
        measured[domain(r)] += 1
    require(measured == Counter(dict.fromkeys(nonempty, 24)), "G48 domain coverage")
    roots = Counter()
    proj = key("layer policy panel")
    for r in files.read("g52.results.projections"):
        require(r["extensions"] == "1" and r["placements"] == r["projected"] == r["original"]
                and r["lost"] == r["added"] == "0", "G52 per-root identity")
        roots[proj(r)] += 1
    for r in files.read("g52.results.conditions"):
        require(roots[proj(r)] == int(r["roots"]) and int(r["full_feasible"]) == (not int(r["conflicts"])),
                "G52 root control")
    targets = indexed(files, "g50.results.summary", "scope view panel")
    for r in files.read("g55.results.overview"):
        if r["scope"] == "g50":
            row = targets["all", r["view"], r["panel"]]
            require(dict(row, scope="g50").items() <= r.items(), "G50/G55 target controls")
    joint = Counter()
    maximum = Counter()
    for r in files.read("g56.results.joint"):
        joint[r["layer"]] += 1
        maximum[r["layer"]] += int(r["maximum"])
    for r in files.read("g56.results.subsets"):
        if r["mask"] == "63":
            require(joint[r["layer"]] == int(r["compatible"]) and maximum[r["layer"]] == int(r["maximum"]),
                    "G56 maximal and maximum choices")
    for role in ("g53.results.grades", "g58.results.profiles", "g59.results.grades"):
        for row in files.read(role):
            require(int(row["n"]) == int(row["n_even"]) + int(row["n_odd"])
                    and (row["vote"] == "missing") == (row["n"] == "0"), role + " missing sites")
    shared = [r for r in files.read("g59.counts.ledger")
              if int(r["position"]) >= 0 and "-" not in key("x2 x3 s3")(r)]
    triple = indexed(files, "g59.results.contrasts", "scope drop part")["triple", "0", "all"]
    require(len(shared) == int(triple["observed"]) and all(r["x3"] == r["s3"] for r in shared)
            and sum(r["x2"] != r["x3"] for r in shared) == int(triple["different"]),
            "G59 common quartets")
