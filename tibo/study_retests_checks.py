"""Reconcile the paired counts, exact leave-one bounds and conditional spectra."""

from collections import Counter, defaultdict
from fractions import Fraction
from math import prod

from .study_conditions_checks import indexed, key
from .validate import require

CELLS = [a + b for a in "ABCU" for b in "ABCU"]


def grades(rows, side, result, limits):
    votes = []
    for half, suffix, field in (("all", "", "vote"), ("0", "0", "half0"), ("1", "1", "half1")):
        part = [v for i, v in rows.items() if half == "all" or i % 2 == int(half)]
        n = len(part)
        lower = limits[half]
        require(int(lower["n"]) == n == int(result["n" + suffix]), "G73 denominator")
        call = "mixed" if n else "missing"
        for direction in "ABC":
            fractions = [Fraction(sum(v for pair, v in c.items() if pair[side] == direction), c.total())
                         for c in part]
            bound = (sum(fractions) - max(fractions)) / (n - 1) if n > 1 else None
            require(lower[direction] == (str(bound) if bound is not None else ""), "G73 lower bound")
            if bound is not None and 2 * bound > 1:
                call = direction
        require(result[field] == call, "G73 split vote")
        votes.append(call)
    direction = votes[0] if len(set(votes)) == 1 and votes[0] in "ABC" else ""
    require(direction == result["direction"], "G73 consensus")
    return direction


def outer(files):
    base = "version panel node block record"
    group = key(base)
    outer_sites = defaultdict(dict)
    inner_sites = defaultdict(lambda: defaultdict(Counter))
    coverage = indexed(files, "g73.counts.coverage", "version node block record")
    for row in files.read("g73.counts.cells"):
        origin = coverage[key("version node block record")(row)]
        require(not origin["missing"] and row["e"] == origin["e"], "G73 coverage")
        if not row["AA"]:
            require(not any(row[c] for c in CELLS), "partial unmeasured G73 cell")
            continue
        cell = Counter({c: int(row[c]) for c in CELLS})
        require(row["missing_file"] == "0" and row["new_e"] == row["old_e"] == "1"
                and cell.total() == prod(int(row[c]) for c in "ACD") > 0, "G73 quartet extent")
        outer_sites[group(row)][int(row["position"])] = cell
    for row in files.read("g70.results.pairs"):
        inner_sites[group(row)][int(row["position"])][row["Kew"] + row["Z24"]] += 1
    old = indexed(files, "g70.results.summary", base)
    joint = indexed(files, "g73.results.joint", base + " window question")
    calls = indexed(files, "g73.results.profiles", base + " window question source")
    limits = indexed(files, "g73.results.limits", base + " window question source half")
    for row in files.read("g73.results.summary"):
        k = group(row)
        outer_rows, inner_rows = outer_sites[k], inner_sites.get(k, {})
        require(bool(outer_rows) and inner_rows.keys() <= outer_rows.keys()
                and bool(inner_rows) == bool(int(row["I_available"])), "G73 scope")
        selected = {"O": outer_rows}
        if inner_rows:
            selected["I"] = inner_rows
            if row["window"] == "both":
                selected["O"] = {i: outer_rows[i] for i in inner_rows}
            require(key("K_I Z_I")(row) == key("K Z")(old[k]), "G70 inclusion control")
        else:
            require(row["window"] == "own" and not any(key("I_n I_quartets K_I Z_I K_dual Z_dual")(row)),
                    "G73 unmeasured inclusion")
        for question, sites in selected.items():
            identity = *k, row["window"], question
            counts = joint.pop(identity)
            totals = Counter()
            for c in sites.values():
                totals.update(c)
            require(all(int(counts[c]) == totals[c] for c in CELLS)
                    and len(sites) == int(row[question + "_n"])
                    and totals.total() == int(row[question + "_quartets"]), "G73 joint counts")
            for side, source in enumerate(("K", "Z")):
                profile = calls.pop((*identity, source))
                bounds = {h: limits.pop((*identity, source, h)) for h in ("all", "0", "1")}
                require(grades(sites, side, profile, bounds) == row[source + "_" + question],
                        "G73 summary direction")
        for source in ("K", "Z"):
            if inner_rows:
                dual = all(row[source + "_" + q] in ("B", "C") for q in "OI")
                require(dual == int(row[source + "_dual"]), "G73 dual request")
    require(not joint and not calls and not limits, "G73 unpaired results")


def histories(files):
    witness = indexed(files, "g66.witness.states", "layer node mask omit")
    domains = defaultdict(dict)
    for row in files.read("g77.results.domains"):
        domains[row["profile"]][row["block"]] = set(row["owners"].split(","))
    for row in files.read("g77.results.cases"):
        prior = witness.pop(key("layer node mask omit")(row))
        require(key("ways conflicts deferred")(prior) == key("ways conflicts deferred")(row)
                and row["reference"] == (prior["anchor"] if row["omit"] == "1" else "")
                and int(row["hard_feasible"]) == (row["conflicts"] == "0"), "G77 G66 witness")
        require(prod(map(len, domains[row["profile"]].values())) == int(row["placements"]),
                "G77 domain cardinality")
    require(not witness, "G77 missing witness")
    spectra = defaultdict(Counter)
    for row in files.read("g77.results.spectrum"):
        spectra[key("profile measure root")(row)][key("score optima")(row)] = int(row["count"])
    for row in files.read("g77.results.comparisons"):
        a, b, measure, root = key("before after measure root")(row)
        old, new = spectra[a, measure, root], spectra[b, measure, root]
        n, m = old.total(), new.total()
        if (a, b) == ("d2", "d3"):
            common = n + m - spectra["union", measure, root].total()
            intersection = spectra["intersection", measure, root].total()
            require(intersection <= common and (measure == "trees" or intersection == common),
                    "G77 projected intersection")
        else:
            require(old <= new, "G77 nonmonotone expansion")
            common = n
        expected = dict(old=n, new=m, shared=common, lost=n-common, added=m-common,
                        prior_classes=len(old), classes=len(new), old_only=len(old.keys()-new.keys()),
                        new_only=len(new.keys()-old.keys()),
                        reweighted=sum(old[k]*m != new[k]*n for k in old.keys() | new.keys()))
        require(all(int(row[k]) == v for k, v in expected.items()), "G77 counts and relative weights")
    fields = "node panel question unit"
    votes = indexed(files, "g77.local.votes", fields)
    for r in files.read("g40.scores.profiles"):
        k = key(fields)(r)
        if k in votes:
            require(votes.pop(k) == r, "G77 original vote")
    require(not votes, "G77 missing source")
    groups = defaultdict(set)
    case = key("treatment other_blocks owners measure")
    for row in files.read("g77.local.spectrum"):
        require(int(row["count"]) > 0, "G77 inactive local class")
        groups[case(row)].add(key("score optima")(row))
    for row in files.read("g77.local.summary"):
        values = groups.pop(case(row))
        scores = {int(k[0]) for k in values}
        prior = spectra["d4", row["measure"], "0"].keys()
        require(len(values) == int(row["classes"]) and len(values-prior) == int(row["new"])
                and len(prior-values) == int(row["lost"]) and min(scores) == int(row["min_score"])
                and max(scores) == int(row["max_score"]), "G77 local support")
    require(not groups, "G77 unpaired local spectrum")


def check(files):
    outer(files)
    histories(files)
