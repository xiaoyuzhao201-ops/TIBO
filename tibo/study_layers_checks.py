"""Check archived multilayer counts, specimen routes and unknown-state spectra offline."""

from collections import Counter, defaultdict
from fractions import Fraction

from .study_conditions_checks import indexed, key
from .study_retests_checks import CELLS
from .validate import require

BASE = "version panel node block record"


def decode(value):
    if value == "-":
        return None
    values = tuple(map(int, value.split(",")))
    require(len(values) == 16 and min(values) >= 0 and sum(values), "G76 invalid joint cell")
    return values


def layers(files):
    summaries = indexed(files, "g76.results.summary", BASE)
    equal = indexed(files, "g79.results.summary", BASE)
    registration = indexed(files, "g76.counts.layers", "version node step")
    site = key(BASE + " position")
    cells = {site(r): r for r in files.read("g73.counts.cells") if r["AA"]}
    own = {key(BASE)(r): r for r in files.read("g73.results.summary") if r["window"] == "own"}
    require(own.keys() == summaries.keys() == equal.keys(), "G76 matched records")
    measured = Counter()
    for row in files.read("g76.counts.observed"):
        k = site(row)
        ref = cells.pop(k)
        values = list(map(decode, row["counts"].split(";")))
        require(len(values) == int(summaries[k[:-1]]["steps"]) and row["locus"] == ref["locus"],
                "G76 step or locus")
        for i, v in enumerate(values, 1):
            if v:
                measured[k[:-1], str(i), int(k[-1]) % 2] += 1
        merged = list(map(sum, zip(*(v for v in values if v))))
        require(merged == [int(ref[c]) for c in CELLS], "G76 sum by layer")
    require(not cells, "G76 missing observed loci")
    weights = indexed(files, "g79.results.profiles", BASE + " step")
    profiles = indexed(files, "g76.results.profiles", BASE + " step")
    for k, row in summaries.items():
        size = 0
        passed = [[], []]
        for i in range(1, int(row["steps"]) + 1):
            step = str(i)
            layer = registration[k[0], k[2], step]
            size += int(layer["size"])
            p = profiles.pop((*k, step))
            w = weights.pop((*k, step))
            require(key("size sister")(layer) == key("size sister")(p)
                    and str(size) == p["cumulative"] == w["cumulative"], "G76 layer registration")
            require(all(measured[k, step, j] == int(p[f"shell_n{j}"]) for j in (0, 1)),
                    "G76 shell parity")
            require(all(p["near_" + s] == w[s] for s in ("n", "n0", "n1"))
                    and all(p["near_" + s] == w["leaf_" + s] for s in "KZ"), "G79 matched positions")
            for group, r, prefix in ((passed[0], p, "near_"), (passed[1], w, "")):
                group.append(r[prefix + "K"] == r[prefix + "Z"] == "C")
        require(w["n"] == equal[k]["all_n"] == own[k]["O_n"]
                and all(p["near_" + s] == own[k][s + "_O"] and w[s] == equal[k]["full_" + s]
                        for s in "KZ"), "G73 full extent")
        for flags, summary in zip(passed, (row, equal[k])):
            require(flags[-1], "G79 full C")
            first = flags.index(True)
            stable = len(flags) - flags[::-1].index(False) if False in flags else 0
            require(tuple(map(int, key("first_C stable_C lost_after_C")(summary))) ==
                    (first + 1, stable + 1, flags[first:].count(False)), "G79 persistence")
    require(not profiles and not weights, "unknown layer profiles")
    positions = indexed(files, "g79.results.positions", BASE + " window")
    for r in files.read("g79.results.differences"):
        window = positions[key(BASE + " window")(r)]
        require(sum(map(int, key("positive negative tied")(r))) == int(window["n"]) == int(r["n"])
                and Fraction(r["minimum"]) <= Fraction(r["mean"]), "G79 difference")


def materials(files):
    records = indexed(files, "g80.records", "record")
    labels = indexed(files, "marine_inputs.locators", "record")
    samples = indexed(files, "g58.results.materials", "record")
    for record, row in records.items():
        route = key("row match donor")
        require(route(row) == route(labels[record]), "G80 borrowing path")
        if record in samples:
            fields = key("unit sample source")
            require(fields(row) == fields(samples[record]), "G80 sample identity")
    require(len({r["unit"] for r in records.values()}) == len(records) == 3, "G80 material collapse")
    for row in files.read("g77.local.votes"):
        if row["record"] in records:
            require(row["unit"] == records[row["record"]]["unit"], "G80 vote unit")
    for r in files.read("g80.registers"):
        origin = records["tbm014968" if r["version"] == "4.0" else "tbm000134"]
        require(origin["source"] == r["source"], "G80 run versus assembly")


def states(files):
    native = defaultdict(Counter)
    groups = defaultdict(Counter)
    term = key("score optima")
    for r in files.read("g77.results.spectrum"):
        if r["profile"] in ("d4", "d5") and r["measure"] == "trees" and r["root"] == "0":
            native[r["profile"]][term(r)] = int(r["count"])
    extra = native["d5"].keys() - native["d4"].keys()
    for r in files.read("g83.results.census"):
        require(sum(map(int, key("zero one unknown")(r))) == 362, "G83 census")
    for r in files.read("g83.results.spectrum"):
        groups[key("policy terminal profile")(r)][term(r)] = int(r["count"])
    for k, counts in groups.items():
        require(counts.total() == native[k[-1]].total() and min(counts.values()) > 0
                and (k[0] != "native" or counts == native[k[-1]]), "G83 tree counts")
    for r in files.read("g83.results.comparisons"):
        a, b = (groups[r["policy"], r["terminal"], d].keys() for d in ("d4", "d5"))
        require(a <= b and tuple(map(int, key("d4 d5 extra original_d4 original_extra")(r))) ==
                tuple(map(len, (a, b, b-a, a & extra, (b-a) & extra))), "G83 classes")
    for r in files.read("g83.results.preferences"):
        n = native[r["profile"]].total()
        score = [sum(int(t[0]) * c for t, c in groups[r["policy"], x, r["profile"]].items())
                 for x in "?01"]
        zero, one = score[2] - score[0], score[1] - score[0]
        require(min(zero, one, n-zero-one) >= 0 and tuple(map(int, key("total only0 only1 either")(r)))
                == (n, zero, one, n-zero-one), "G83 conditional endpoints")


def check(files):
    layers(files)
    materials(files)
    states(files)
