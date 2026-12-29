"""Offline checks for matched observations and open or closed cost intervals."""

from collections import Counter, defaultdict
from fractions import Fraction

from .study_conditions_checks import indexed, key
from .validate import require


def paired(files):
    materials = indexed(files, "g67.counts.materials", "tip")
    for r in files.read("g70.counts.registration"):
        m = materials[r["tip"]]
        require((m["record"], m["accession"]) == (r["record"], r["run"]), "G70 run identity")
    group = key("version panel node block record")
    prior = indexed(files, "g70.counts.quartets", "version node block record R position")
    pairs = defaultdict(list)
    for r in files.read("g70.results.pairs"):
        before = prior[key("version node block record R position")(r)]
        require(before["vote"] == r["Kew"] and before["locus"] == r["locus"]
                and r["Kew"] and r["Z24"], "G70 common measured quartet")
        pairs[group(r)].append(r)
    directions = {}
    for r in files.read("g70.results.profiles"):
        if r["window"] != "paired":
            continue
        rows = pairs[group(r)]
        decision = []
        for tree, tag in (("Kew", "K"), ("Z24", "Z")):
            loci = defaultdict(Counter)
            for row in rows:
                loci[int(row["position"])][row[tree]] += 1
            votes = []
            for parity, suffix in ((None, "vote"), (0, "half0"), (1, "half1")):
                cells = [c for pos, c in loci.items() if parity is None or pos % 2 == parity]
                n = len(cells)
                call = "mixed" if n else "missing"
                if n >= 2:
                    for d in "ABC":
                        shares = [Fraction(c[d], c.total()) for c in cells]
                        if 2 * (sum(shares) - max(shares)) > n - 1:
                            call = d
                count = tag + "_n" + ("" if parity is None else str(parity))
                require(r[tag + "_" + suffix] == call and int(r[count]) == n, "G70 paired grade")
                votes.append(call)
            consensus = votes[0] if len(set(votes)) == 1 and votes[0] in ("A", "B", "C") else ""
            require(r[tag + "_direction"] == consensus, "G70 split direction")
            decision.append(consensus)
        directions[group(r)] = tuple(decision)
    for r in files.read("g70.results.summary"):
        rows = pairs.pop(group(r))
        require(len(rows) == int(r["quartets"]) and len({x["position"] for x in rows}) == int(r["loci"])
                and sum(x["Kew"] != x["Z24"] for x in rows) == int(r["changed"])
                and directions.pop(group(r)) == (r["K"], r["Z"]), "G70 paired summary")
    require(not pairs and not directions, "G70 unmatched profiles")


def intersection(domains):
    """The measured sets in this edition are connected. Refuse to join across a gap."""
    if "-" in domains:
        return "-"
    left = max((Fraction(s[1:-1].split(",")[0]), s.startswith("(")) for s in domains)
    right = min((Fraction(s[1:-1].split(",")[1]), s.endswith("]")) for s in domains)
    a, b = left[0], right[0]
    if a > b or (a == b and (left[1] or not right[1])):
        return "-"
    return ("(" if left[1] else "[") + f"{a},{b}" + ("]" if right[1] else ")")


def interval(rows, field):
    accepted = [i for i, r in enumerate(rows) if r[field] == r["trees"]]
    if not accepted:
        return "-"
    first, last = accepted[0], accepted[-1]
    require(len(accepted) == last - first + 1, "disconnected G71/G74 interval")
    lo, hi = rows[first], rows[last]
    return (("[" if lo["lo"] == lo["hi"] else "(") + lo["lo"] + "," + hi["hi"]
            + ("]" if hi["lo"] == hi["hi"] else ")"))


def windows(files, study):
    by_root = defaultdict(list)
    for r in files.read(study + ".results.windows"):
        group = by_root[r["case"], r["root"]]
        previous = group[-1] if group else None
        require((r["lo"] == "0" if not previous else previous["hi"] == r["lo"])
                and (len(group) % 2 == 1) == (r["lo"] == r["hi"])
                and 0 <= int(r["only_2"]) <= int(r["allows_2"]) <= int(r["trees"]),
                "G71/G74 point or interval")
        group.append(r)
    require(all(rows[-1]["hi"] == "inf" for rows in by_root.values()), "truncated window")
    return by_root


def ratios(files):
    fronts = defaultdict(Counter)
    for r in files.read("g71.results.fronts"):
        fronts[r["case"], r["root"]].update(trees=int(r["trees"]), n=1)
    counts = Counter()
    for r in files.read("g65.results.spectrum"):
        counts[r["case"]] += int(r["trees"])
    grid = windows(files, "g71")
    for r in files.read("g71.results.summary"):
        k = r["case"], r["root"]
        rows = grid[k]
        require(len(rows) == int(r["windows"]) and fronts[k]["n"] == int(r["fronts"])
                and all(int(x["trees"]) == counts[k[0]] == fronts[k]["trees"] for x in rows)
                and interval(rows, "only_2") == r["all_only_2"]
                and interval(rows, "allows_2") == r["all_allows_2"], "G71 fixed root summary")
    profiles = windows(files, "g74")
    scenarios = indexed(files, "g68.results.scenarios", "source case")
    rules = Counter((r["profile"], r["node"]) for r in files.read("g74.results.rules"))
    for r in files.read("g74.results.summary"):
        profile = r["profile"]
        case = r["case"]
        if case != "first":
            s = scenarios.pop((r["source"], case))
            status = "counterfactual" if case == "counterfactual_Ruppia" else s["status"]
            require(status == r["status"] and key("rules92 rules114")(s) == key("rules92 rules114")(r),
                    "G74 sample status")
        for field, node in (("rules92", "i10-n00092"), ("rules114", "i10-n00114")):
            require(rules[profile, node] == int(r[field]), "G74 local constraint count")
        for field in ("only_2", "allows_2"):
            values = []
            for root in ("0", "1", "free"):
                rows = profiles[profile, root]
                value = interval(rows, field)
                if field == "only_2":
                    require(value == r[f"root_{root}_only_2"], "G74 root interval")
                values.append(value)
            require(intersection(values) == r["all_roots_" + field], "G74 root intersection")
    require(not scenarios, "G74 omitted prior scenario")


def check(files):
    paired(files)
    ratios(files)
