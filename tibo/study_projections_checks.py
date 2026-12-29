"""Verify matched windows, deferred edges, donor provenance and domain identities offline."""

from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import product

from .study_conditions_checks import indexed, key
from .validate import require

FIVE = "panel node block record"
QUESTIONS = {"I": "ABC", "left": "ABC", "right": "ABC", "joint": ("BCC", "CCC")}
WINDOWS = ("native", "loci", "paired")
TESTS = ("inner", "marginal", "joined")
BLOCK = "b71926ba5ab2ff614e9e9"
NODE = "i10-n00092"
TARGET = (6, "0,2,4|0,3,3|0,5,1")


def measure(data):
    halves = [list(data), *([i for i in data if i % 2 == h] for h in (0, 1))]
    result = dict(zip(("n", "n0", "n1"), map(len, halves)))
    available = min(map(len, halves)) >= 2
    result.update(available=int(available), quintets=sum(c.total() for c in data.values()))
    for j, (field, answers) in enumerate(QUESTIONS.items()):
        result[field] = ""
        for a in answers:
            label = field + "_" + a
            result[label] = ""
            if not available:
                continue
            shares = {i: Fraction(sum(n for t, n in counts.items() if (t if j == 3 else t[j]) == a),
                                  counts.total()) for i, counts in data.items()}
            parts = [[shares[i] for i in part] for part in halves]
            bound = min((sum(p) - max(p)) / (len(p) - 1) for p in parts)
            result[label] = str(bound)
            if 2 * bound > 1:
                result[field] = a
    return result


def five(files):
    identity = key(FIVE)
    native = defaultdict(lambda: defaultdict(Counter))
    paired = defaultdict(lambda: defaultdict(Counter))
    for r in files.read("g85.counts.observed"):
        counts = native[identity(r)][int(r["position"])]
        for token in r["counts"].split(","):
            triple, n = token.split("=")
            require(len(triple) == 3 and triple[0] == r["vote"] and set(triple) <= set("ABCU")
                    and int(n) > 0, "G85 original triple")
            counts[triple] += int(n)
    for r in files.read("g82.counts.observed"):
        counts = paired[identity(r)][int(r["position"])]
        for part in r["counts"].split(";"):
            if part != "-":
                for token in part.split(","):
                    triple, n = token.split("=")
                    counts[triple[3:]] += int(n)
    full = {identity(r): r for r in files.read("g82.results.profiles")
            if r["source"] == "Z" and r["window"] == "full"}
    profiles = indexed(files, "g85.results.profiles", FIVE + " window")
    eligible = defaultdict(list)
    for original in files.read("g67.results.records"):
        k = identity(original)
        a, b = native.pop(k), paired.pop(k, {})
        require(b.keys() <= a.keys(), "G85 common loci")
        for window, data in zip(WINDOWS, (a, {i: a[i] for i in b}, b), strict=True):
            row = profiles.pop((*k, window))
            grades = measure(data)
            require(all(row[s] == str(v) for s, v in grades.items()), "G85 exposure and bounds")
            require(row["original_I"] == original["direction"], "G85 prior inclusion")
            if window == "native":
                require(row["I"] == row["original_I"], "G85 native direction")
                old = key("original_O original_O_n")(row)
            else:
                require(key("original_O original_O_n")(row) == old, "G85 prior exclusion")
            if window == "paired" and b:
                other = full.pop(k)
                require(all(row[s] == other[s] for s in grades if s != "available"), "G85 paired control")
            direction = row["original_I"]
            hold = direction in ("B", "C") and row["I"] == direction
            calls = (hold, hold and row["left"] == row["right"] == "C",
                     hold and row["joint"] == direction + "CC")
            require(all(row[t] == (str(int(v)) if grades["available"] else "")
                        for t, v in zip(TESTS, calls)), "G85 unavailable versus zero")
            if direction in ("B", "C") and row["original_O"] == "C":
                eligible[(*k[:3], window)].append(row)
    require(not native and not paired and not full and not profiles, "G85 unused profiles")
    return eligible


def graphs(files, eligible):
    edge = key("node block action other_node other_block other_action")
    before, after = defaultdict(set), defaultdict(set)
    for r in files.read("g44.results.edges"):
        if r["layer"] == "working" and r["scope"] == "split":
            before[r["panel"]].add(edge(r))
    group = key("panel window test defer")
    for r in files.read("g85.results.edges"):
        after[group(r)].add(edge(r))
    decisions = indexed(files, "g85.results.decisions", "panel node block window test")
    summaries = indexed(files, "g85.results.summary", "panel window test defer")
    for p, edges in before.items():
        direct = {e[:2] for e in edges if e[:2] == e[3:5]}
        sample = p if p.startswith("z24-") else "z24-loci"
        for window, test in product(WINDOWS, TESTS):
            changed, missing = set(), 0
            for n, block in direct:
                voters = eligible[sample, n, block, window]
                kept = [r for r in voters if r[test] == "1"]
                if kept:
                    state = "retained"
                elif not voters or any(r["available"] == "0" for r in voters):
                    state = "unavailable"
                    missing += 1
                else:
                    state = "not_retained"
                    changed.add((n, block))
                d = decisions.pop((p, n, block, window, test))
                require(d["state"] == state and d["original"] == ",".join(r["record"] for r in voters)
                        and d["confirmed"] == ",".join(r["record"] for r in kept), "G85 retained demands")
            for action in ("in", "out", "both"):
                tag = (p, window, test, action)
                cut = {(*k, a) for k in changed for a in ("in", "out") if action in (a, "both")}
                left = {e for e in edges if not cut.intersection((e[:3], e[3:]))}
                require(after.pop(tag, set()) == left, "G85 deferred edges")
                fields = key("original direct unavailable changed remaining direct_left")
                require(tuple(map(int, fields(summaries.pop(tag)))) ==
                        (len(edges), len(direct), missing, len(changed), len(left),
                         sum(e[:2] == e[3:5] for e in left)), "G85 graph counts")
    require(not after and not decisions and not summaries, "G85 unused decisions")


def materials(files):
    locators = indexed(files, "marine_inputs.locators", "record")
    links = indexed(files, "g89.results.links", "record")
    candidates = indexed(files, "g86.results.candidates", "unit")
    sources = {r["file"][:-4] for r in files.read("g89.results.sources")}
    kinds = {"donor": "author_sample", "anchor": "same_name",
             "shared": "shared_run", "alias": "unknown"}
    donors = {r["unit"] for r in links.values() if r["role"] == "donor"}
    anchors = {}
    seen = set()
    for record, r in links.items():
        route = key("match donor")
        require(route(r) == route(locators[record]) and kinds.get(r["role"]) == r["match"],
                "G89 coding route")
        seen.update(v for v in key("source experiment alias")(r) if v)
        if r["role"] == "anchor":
            candidate = candidates[r["unit"]]
            require(key("records methods donors")(candidate) == key("record match donor")(r)
                    and r["sample"] != links[r["donor"]]["sample"] and r["unit"] not in donors,
                    "G89 recipient identity")
            anchors[record] = r["unit"]
        else:
            require(r["unit"] in donors, "G89 donor block")
            if r["role"] == "alias":
                require(not r["experiment"] and r["source"] == r["alias"] and not r["donor"]
                        and locators[record]["missing"] == "no_matrix", "G89 missing matrix")
            elif r["role"] == "shared":
                fields = key("unit source experiment alias sample")
                require(fields(r) == fields(links[r["donor"]]), "G89 shared run")
    require(len(links) == 6 and len(donors) == 2 and set(anchors) == {"tbm014956", "tbm014957"}
            and seen == sources, "G89 source coverage")
    alias = links["tbm014287"]
    donor = links["tbm014186"]
    require(key("unit alias sample")(alias) == key("unit alias sample")(donor)
            and alias["source"] != donor["source"], "G89 sample versus run")
    for r in files.read("g69.witness.effects"):
        if r["node"] == NODE and r["layer"] == "strict":
            require(r["block"] == BLOCK and set(r["units"].split(",")) == donors,
                    "G89 changing donors")
    return donors, anchors


def domains(files, donors):
    states = {key("z24 chen step")(r): r for r in files.read("g69.witness.states")
              if r["node"] == NODE and r["layer"] == "strict"}
    original = {r["profile"]: r for r in files.read("g77.results.domains")
                if r["block"] == BLOCK and r["profile"] in ("d4", "d5")}
    for row in files.read("g92.results.cases"):
        state = states.pop(key("z24 chen step")(row))
        require(key("ways requests")(row) == key("ways requests")(state)
                and state["conflicts"] == state["deferred"] == "0"
                and row["domain"] == ("d4-080.092" if row["step"] == "5" else "d4-092"),
                "G92 witness projection")
    require(not states, "G92 incomplete projections")
    known = set()
    for r in files.read("g92.results.domains"):
        prior = original[r["background"]]
        owners = r["owners"].split(",")
        require(set(prior["units"].split(",")) == donors and
                all(x in ("i10-n00080", NODE, "i10-n00101") for x in owners)
                and r["domain"] == r["background"] + "-" + ".".join(x[-3:] for x in owners)
                and int(r["g77"]) == (prior["owners"] == r["owners"]), "G92 donor placement")
        known.add(r["domain"])
    return known


def histories(files, known, anchors):
    reference = defaultdict(dict)
    for r in files.read("g83.results.spectrum"):
        reference[key("profile policy terminal")(r)][int(r["score"]), r["optima"]] = int(r["count"])
    changes = indexed(files, "g86.results.changes", "policy unit action")
    first = reference["d4", "native", "1"]
    added = reference["d5", "native", "1"].keys() - first.keys()
    conditions = {("native", "1", "11")}
    for policy in ("direct", "no_same_name"):
        conditions.add((policy, "?", "00"))
        conditions.update((policy, "1", m) for m in ("00", "10", "01", "11"))
    data = indexed(files, "g92.results.histories", "domain policy terminal restore")
    require(set(data) == {(d, *c) for d in known for c in conditions}, "G92 condition grid")
    mass = {}
    for (domain, policy, terminal, mask), r in data.items():
        baseline = data["d4-092", policy, terminal, mask]
        n, new, lost, overlap, hits, total = map(int, key("classes added lost overlap target total")(r))
        require(n == int(baseline["classes"]) + new - lost and 0 <= lost <= int(baseline["classes"])
                and 0 <= overlap <= min(len(added), new) and 0 <= hits <= total
                and total == mass.setdefault(domain, total) > 0, "G92 class balance")
        if domain not in ("d4-092", "d5-092.101"):
            continue
        bg = domain[:2]
        if mask == "00" or policy == "native":
            counts = reference[bg, policy, terminal]
            prior = reference["d4", policy, terminal]
            extra = counts.keys() - prior.keys()
            digest = sha256("".join(f"{s}\t{v}\t{x}\n" for (s, v), x in sorted(counts.items())).encode())
            require((n, new, lost, overlap, hits, total) ==
                    (len(counts), len(extra), len(prior.keys()-counts.keys()), len(extra & added),
                     counts.get(TARGET, 0), sum(counts.values()))
                    and r["sha256"] == digest.hexdigest(), "G92 original spectrum")
        elif mask in ("10", "01"):
            unit = anchors["tbm014956" if mask == "10" else "tbm014957"]
            old = changes[policy, unit, "restore"]
            require(r["sha256"] == old["sha_" + bg] and n == int(old[bg])
                    and hits == int(old["target_" + bg]) and not lost
                    and (new, overlap) == ((0, 0) if bg == "d4" else (int(old["added"]), int(old["common"]))),
                    "G92 restored anchor")
    # Adding one placement forms a union, with duplicate named trees counted once.
    for bg, pair, condition in product(("d4", "d5"), ("080.092", "092.101"), conditions):
        a, b, union = (data[bg + "-" + s, *condition] for s in (*pair.split("."), pair))
        for field in ("classes", "added", "overlap", "target", "total"):
            x, y, z = (int(row[field]) for row in (a, b, union))
            require(max(x, y) <= z <= x + y, "G92 union bounds")
        require(int(union["lost"]) <= min(int(a["lost"]), int(b["lost"])), "G92 union loss")
        if bg == "d4":
            alt = a if pair.startswith("080") else b
            require(key("added overlap")(union) == key("added overlap")(alt) and union["lost"] == "0",
                    "G92 common baseline")


def check(files):
    graphs(files, five(files))
    donors, anchors = materials(files)
    histories(files, domains(files, donors), anchors)
