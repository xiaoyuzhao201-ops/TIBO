"""Recount three-axis outcomes from weighted coordinate classes and reconcile their witnesses."""

from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
from hashlib import sha256
from itertools import product

from .study_conditions_checks import indexed, key
from .study_layers_checks import BASE
from .validate import require


class Roles:
    def __init__(self, files):
        self.weights = defaultdict(Counter)
        self.coords = {}
        for r in files.read("g69.results.roles"):
            layer, axis, i = r["layer"], int(r["bit"]), int(r["index"])
            for s in ("anchor", "kew", "record"):
                require(self.coords.setdefault((layer, axis, r[s]), i) == i, "G69 ambiguous coordinate")
            if r["anchor"]:
                self.weights[layer, axis][i] += 1
            else:
                require(i == 0, "G69 no withdrawal control")
        self.hard = {(r["layer"], int(r["onekp"]), int(r["chen"])): int(r["hard_mask"], 16)
                     for r in files.read("g69.results.compatibility")}
        self.events = {}
        for r in files.read("g69.results.exceptions"):
            bits = int(r["loss_mask"], 16), int(r["change_mask"], 16)
            require(not bits[0] & bits[1], "G69 ambiguous events")
            self.events[r["layer"], r["node"], int(r["onekp"]), int(r["chen"])] = bits

    def lookup(self, r, mask):
        layer, node = r["layer"], r["node"]
        z, o, c = (self.coords[layer, bit, r[field] if mask & bit else ""]
                   for bit, field in ((1, "z24"), (2, "onekp"), (4, "chen")))
        lost, changed = self.events.get((layer, node, o, c), self.events[layer, node, 0, 0])
        return ("lost" if lost >> z & 1 else "changed" if changed >> z & 1 else ""), self.hard[layer, o, c] >> z & 1

    def recount(self, layer, mask, nodes):
        # A genuine withdrawal can be in class zero too. Use the original registration multiplicities.
        z, o, c = (self.weights[layer, b] if mask & b else Counter({0: 1}) for b in (1, 2, 4))
        @lru_cache(None)
        def weight(bits):
            return sum(v for i, v in z.items() if bits >> i & 1) if bits else 0
        totals = defaultdict(Counter)
        for (i, a), (j, b) in product(o.items(), c.items()):
            hard = self.hard[layer, i, j]
            totals[None]["hard"] += a * b * weight(hard)
            for n in nodes:
                lost, changed = self.events.get((layer, n, i, j), self.events[layer, n, 0, 0])
                if lost or changed:
                    totals[n]["lost"] += a * b * weight(lost)
                    totals[n]["changed"] += a * b * weight(changed)
                    totals[n]["hard_failed"] += a * b * weight((lost | changed) & hard)
        totals[None]["cases"] = z.total() * o.total() * c.total()
        return totals


def roles(files):
    axes = Roles(files)
    old = indexed(files, "g49.results.identity", "layer node")
    split = indexed(files, "g54.results.identity", "layer policy node")
    groups = indexed(files, "g69.results.groups", "layer node")
    members = indexed(files, "g69.results.members", "layer node mask")
    failed = defaultdict(list)
    hard_layers, hard_failures = set(), set()
    for (layer, n), r in groups.items():
        a, b = old[layer, n], split[layer, "split", n]
        require(a["original"] == b["original"] == r["original"] and r["g49"] == a["diagnostic_invariant"]
                and r["g54"] == b["stable"], "G69 prior identity")
    for r in files.read("g69.results.summary"):
        layer, mask = r["layer"], int(r["mask"])
        nodes = [n for l, n in groups if l == layer]
        totals = axes.recount(layer, mask, nodes)
        require(all(totals[None][s] == int(r[s]) for s in ("hard", "cases")), "G69 class multiplicities")
        require(int(r["base"]) == len(nodes), "G69 original population")
        if totals[None]["hard"]:
            hard_layers.add(layer)
        same = hard_same = prior = 0
        for n in nodes:
            row = members.pop((layer, n, str(mask)))
            require(all(int(row[v]) == totals[n][v] for v in ("lost", "changed", "hard_failed"))
                    and row["original"] == groups[layer, n]["original"], "G69 member counts")
            hard_same += not totals[n]["hard_failed"]
            if totals[n]["hard_failed"]:
                hard_failures.add((layer, n))
            if int(row["lost"]) + int(row["changed"]):
                failed[layer, n].append(mask)
                require(mask == sum(1 << i for i, v in enumerate(key("z24 onekp chen")(row)) if v)
                        and all(not v or v.startswith("tbu") for v in key("z24 onekp chen")(row)),
                        "G69 actual withdrawals")
                require(axes.lookup(row, mask) == (row["status"], int(row["hard"])), "G69 first failure")
            else:
                require(not any(key("z24 onekp chen status hard")(row)), "G69 no first failure")
                same += 1
                prior += groups[layer, n]["g49"] == groups[layer, n]["g54"] == "1"
        require((int(r["same"]), int(r["with_prior"]), r["hard_same"]) ==
                (same, prior, str(hard_same) if totals[None]["hard"] else ""), "G69 stability")
    require(not members, "G69 omitted mask")
    for k, g in groups.items():
        require(g["failed_masks"] == ",".join(map(str, sorted(failed[k])))
                and int(g["same"]) == (not failed[k]), "G69 failed masks")
        minimum = min((m.bit_count() for m in failed[k]), default=None)
        require(g["min_axes"] == (str(minimum) if minimum else ""), "G69 minimum axes")
        expected = str(int(k not in hard_failures)) if k[0] in hard_layers else ""
        require(g["hard_same"] == expected, "G69 hard membership undefined or inconsistent")
    steps = defaultdict(set)
    original_size, final = {}, {}
    pair = key("layer node mask z24 onekp chen")
    for r in files.read("g69.witness.states"):
        step = int(r["step"])
        status, feasible = axes.lookup(r, step)
        require(feasible == (r["conflicts"] == "0") and (status == "lost") == (int(r["ways"]) > 1)
                and (step == int(r["mask"])) == bool(status), "G69 witness state")
        if not status:
            require(r["low"] == r["high"] == groups[r["layer"], r["node"]]["original"], "G69 control")
            require(r["min_units"] == r["max_units"] and r["ways"] == "1", "G69 unique size")
            require(original_size.setdefault(pair(r), r["min_units"]) == r["min_units"], "G69 size changed")
        else:
            final[pair(r)] = r
        steps[pair(r)].add(step)
    require(len(steps) == 8 and all(v == {i for i in range(8) if i & int(k[2]) == i}
                                    for k, v in steps.items()), "G69 subcombinations")
    blocks = defaultdict(dict)
    effects = {}
    for r in files.read("g69.witness.effects"):
        effects[pair(r) + key("block cause cause_block action")(r)] = r
        blocks[pair(r)][r["block"]] = r
    # All eight minimal witnesses attain the full power set of their changing blocks.
    # This equality is specific to these witnesses and does not apply to general constraints.
    for k, row in final.items():
        original = int(original_size[k])
        sizes = Counter()
        for effect in blocks[k].values():
            sizes[effect["was"]] += len(effect["units"].split(","))
        require(int(row["ways"]) == 2 ** len(blocks[k])
                and int(row["min_units"]) == original - sizes["in"]
                and int(row["max_units"]) == original + sizes["out"]
                and groups[k[:2]]["original"] in (row["low"], row["high"])
                and row["low"] != row["high"], "G69 witness range")
    votes = list(files.read("g69.witness.votes"))
    require({pair(r) + key("block cause cause_block action")(r) for r in votes} == effects.keys()
            and {k[:6] for k in effects} == steps.keys(), "G69 witness effects")
    fields = key("node panel question unit")
    needed = {key("cause panel question unit")(r) for r in votes}
    original = {fields(r): r for r in files.read("g40.scores.profiles") if fields(r) in needed}
    for r in votes:
        effect = effects[pair(r) + key("block cause cause_block action")(r)]
        require(key("was units")(r) == key("was units")(effect), "G69 affected units")
        require(all(r["after_n" + i] == "0" and r["after" + i] == "missing" for i in ("", "0", "1")),
                "G69 witness lacks votes")
        base = original[key("cause panel question unit")(r)]
        require(key("record n vote n0 even n1 odd")(r) == key("record n vote n0 half0 n1 half1")(base),
                "G69 original vote")


def five(files):
    pair = key(BASE + " position R")
    old = indexed(files, "g70.results.pairs", BASE + " position R")
    layers = indexed(files, "g76.results.summary", BASE)
    labels = key("locus Kew Z24")
    loci = {}
    for r in files.read("g82.counts.observed"):
        loci[key(BASE + " position")(r)] = r["locus"]
        require(labels(old.pop(pair(r))) == labels(r)
                and len(r["counts"].split(";")) == int(layers[key(BASE)(r)]["steps"]), "G82 same tips")
    require(not old, "G82 omitted pairs")
    profile = key(BASE + " source window")
    freq = defaultdict(Counter)
    for r in files.read("g82.results.frequencies"):
        freq[profile(r)][r["triple"]] = int(r["count"])
    limits = defaultdict(list)
    for r in files.read("g82.independent.withdrawals"):
        pos = r["drop_position"]
        require(loci.get((*key(BASE)(r), pos)) == r["drop_locus"]
                and r["half"] in ("all", str(int(pos) % 2)), "G82 withdrawal location")
        limits[profile(r), r["triple"]].append((r["half"], r["n"], Fraction(r["minimum"])))
    for r in files.read("g82.results.profiles"):
        k = profile(r)
        counts = freq.pop(k)
        require(counts.total() == int(r["quintets"]), "G82 total")
        for q in ("I", "left", "right"):
            calls = [s for s in "ABC" if 2 * Fraction(r[q + "_" + s]) > 1]
            require(calls == ([r[q]] if r[q] else []), "G82 marginal direction")
        for t in ("BCC", "CCC"):
            parts = limits.pop((k, t))
            v = Fraction(r["joint_" + t])
            require({h for h, _, _ in parts} == {"0", "1", "all"}
                    and all(n == r["n" if h == "all" else "n" + h] for h, n, _ in parts),
                    "G82 withdrawal sample size")
            require(int(r[t]) == counts[t] and len(parts) == 3 and min(x for _, _, x in parts) == v
                    and (v > Fraction(1, 2)) == (r["joint"] == t), "G82 joint withdrawal")
    require(not limits and not freq, "G82 missing profiles")


def recovery(files):
    labels = indexed(files, "marine_inputs.locators", "record")
    candidates = indexed(files, "g86.results.candidates", "unit")
    for row in candidates.values():
        for material, method, donor in zip(*(row[k].split(",") for k in ("records", "methods", "donors")), strict=True):
            original = labels[material]
            require((original["match"], original["donor"] or "-") == (method, donor), "G86 donor")
    reference = indexed(files, "g83.results.comparisons", "policy terminal")["native", "1"]
    masses = Counter()
    original = defaultdict(dict)
    for r in files.read("g83.results.spectrum"):
        if r["policy"] == "native":
            masses[r["profile"]] += int(r["count"])
            original[r["profile"]][int(r["score"]), r["optima"]] = r["count"]
    signatures = {
        d: sha256("".join(f"{s}\t{v}\t{n}\n" for (s, v), n in sorted(hist.items())).encode()).hexdigest()
        for d, hist in original.items()
    }
    for r in files.read("g86.results.changes"):
        require(r["unit"] in candidates and int(r["added"]) == int(r["d5"]) - int(r["d4"])
                and int(r["common"]) <= min(int(r["added"]), int(reference["extra"])), "G86 classes")
        require(int(r["exact_counts"]) == all(r["sha_" + d] == digest for d, digest in signatures.items()),
                "G86 histogram equality")
        require(int(r["exact_extra"]) == (r["added"] == r["common"] == reference["extra"])
                and (r["exact_sets"] != "1" or key("d4 d5")(r) == key("d4 d5")(reference)), "G86 set sizes")
        a, b = map(int, key("target_d4 target_d5")(r))
        require(0 <= a <= masses["d4"] and 0 <= b <= masses["d5"] and int(r["hit"]) == (a == 0 < b)
                and int(r["exact_counts"]) <= int(r["exact_sets"]) <= int(r["exact_extra"]), "G86 target")


def check(files):
    roles(files)
    five(files)
    recovery(files)
