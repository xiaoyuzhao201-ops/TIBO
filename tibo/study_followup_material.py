"""Replay registered material switches and optional membership without altering earlier TEL claims."""

from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import groupby, product
from math import prod
from operator import itemgetter

from .grass_counts import WORDS, margins, unpack
from .kew_prior import expand
from .quartet_rows import direction, distances, integers
from .study_followup_decisions import agrees, index
from .study_followup_scope import CELL
from .study_validation import signature
from .validate import require
from .window_counts import DIRECTIONS, decimal, exact

FOCAL = ("18512", "18513")
Z24 = "z24-loci.literal_runs"
PRIMARY = ("34", "34+" + Z24)
LABELS = ("xz", "xy", "yz", "u")


def witness(r, pairs, arms):
    ids = {k: int(r[k]) for k in ("x", "z1", "z2", "y", "d")}
    require(
        (r["z1"], r["z2"]) == FOCAL
        and all(i in arms[k[0]] and pairs[i] == r[k + "_run"] for k, i in ids.items()),
        "wrong G38 witness origin",
    )
    tree = distances(integers(r["tree"].encode("ascii")))
    require(set(tree) == set(ids.values()) and len(tree) == 5, "wrong five-leaf witness")
    code = "".join(
        WORDS[direction(tree, ids["x"], ids[z], ids["y"], ids["d"])] for z in ("z1", "z2")
    )
    require(r["word"] == code, "G38 example disagrees with induced quartets")


def hydrolea_series(files, tests, genes):
    entries = defaultdict(list)
    direct = index(files, "g38.independent.joint", "panel", "gene", "test", "version")
    first = {}
    for r in files.read("g38.counts.switches"):
        scope, v, t, g = r["scope"], r["version"], r["test"], r["gene"]
        key = scope, v, t
        group = entries[key]
        require(
            t in tests and len(group) < len(genes) and g == genes[len(group)],
            "misordered G38 locus",
        )
        n = prod(int(r[k]) for k in "xyd")
        a, b = (tuple(int(r[k + "_" + d]) for d in LABELS) for k in "ab")
        require(
            r["z1"] in ("0", "1")
            and r["z2"] in ("0", "1")
            and min(*a, *b) >= 0
            and sum(a) == n * int(r["z1"])
            and sum(b) == n * int(r["z2"]),
            "invalid G38 sample denominator",
        )
        cells = unpack(dict(r, z=int(r["z1"]) * int(r["z2"]), cells=r["joint"]), 2)
        require(
            not cells or margins(cells, 2) == [a, b],
            "G38 paired margins differ from single-sample counts",
        )
        if scope in PRIMARY:
            other = direct.pop(("34" if scope == "34" else "34z", g, t, "z24" if v == Z24 else v))
            agrees(other, **{k: r[k] for k in ("x", "z1", "z2", "y", "d")}, n=sum(cells.values()))
            for i, j in product(range(4), repeat=2):
                word = WORDS[i] + WORDS[j]
                require(
                    int(other[LABELS[i] + "_" + LABELS[j]]) == cells.get(word, 0),
                    "G38 joint counts",
                )
                if cells.get(word):
                    first.setdefault((*key, word), (g, cells[word]))
        group.append((a, b))
    require(
        not direct and all(len(x) == len(genes) for x in entries.values()), "incomplete G38 grid"
    )
    return entries, first


def check_hydrolea(files):
    contexts = list(files.read("g38.results.contexts"))
    require(
        contexts
        == [
            r
            for r in files.read("g37.results.conditions")
            if r["node"] == "i10-n36051" and r["early"] == "1"
        ],
        "G38 positions differ",
    )
    tests = {r["test"] for r in contexts}
    require(len(tests) == 6, "Hydrolea tests")
    source = index(files, "g37.profiles.scores", "panel", "test")
    require(
        index(files, "g38.results.g37", "panel", "test")
        == {k: r for k, r in source.items() if k[1] in tests},
        "G38 early evidence",
    )
    pairs = {int(r["left"]): r["runs"] for r in files.read("kew3_pair.pairs")}
    for r in files.read("hydrolea_scope.bridge"):
        require(pairs[int(r["left"])] == r["run"], "Hydrolea run mismatch")
    arms = {
        r["test"]: expand(r, set(pairs))
        for r in files.read("g33.inputs.matrix")
        if r["test"] in tests
    }
    genes = [r["gene"] for r in files.read("maundia.loci")]
    entries, first = hydrolea_series(files, tests, genes)
    for r in files.read("g38.witnesses.examples"):
        g, n = first.pop(tuple(r[k] for k in ("scope", "version", "test", "word")))
        agrees(r, gene=g, n=n)
        witness(r, pairs, arms[r["test"]])
    require(not first, "unwitnessed G38 transitions")

    prefix = ("scope", "version", "test")
    recorded = index(files, "g38.results.profiles", *prefix, "window", "sample")
    balances = index(files, "g38.balance.means", *prefix, "baseline")
    for key, rows in entries.items():
        paired = [(i, a, b) for i, (a, b) in enumerate(rows) if sum(a) and sum(b)]
        all_rows = [(i, a, b) for i, (a, b) in enumerate(rows)]
        summaries = {}
        for window, subset in (("paired", paired), ("native", all_rows)):
            for j, sample in enumerate((*FOCAL, "pool")):
                values = [
                    (i, (a, b, tuple(x + y for x, y in zip(a, b, strict=True)))[j])
                    for i, a, b in subset
                ]
                measured = [(i, v) for i, v in values if sum(v)]
                score, means, _ = exact(measured)
                agrees(
                    recorded.pop((*key, window, sample)),
                    choices=sum(sum(v) for i, v in measured),
                    **score,
                )
                summaries[window, sample] = score, means

        final, pool = summaries["native", "pool"]
        for j, sample in enumerate(FOCAL):
            q = balances.pop((*key, sample))
            other = FOCAL[1 - j]
            start, base = summaries["native", sample]
            n, m, c = start["usable"], final["usable"], len(paired)
            extra = [(i, t[1 - j]) for i, t in enumerate(rows) if not sum(t[j]) and sum(t[1 - j])]
            _, additional, _ = exact(extra)
            h = len(extra)
            require(n + h == m, "G38 pool did not preserve native and additional markers")
            agrees(
                q,
                n_base=n,
                n_both=c,
                n_added=h,
                n_pool=m,
                other=other,
                initial=start["vote"],
                pooled=final["vote"],
            )
            for d in DIRECTIONS:
                a, b = (summaries["paired", s][1] for s in (sample, other))
                replacement = Fraction(c, 2 * m) * (b[d] - a[d]) if c else 0
                added = Fraction(h, m) * (additional[d] - base[d]) if h and n else 0
                require(not n or replacement + added == pool[d] - base[d], "G38 mean decomposition")
                for tag, val in (
                    ("substitution", replacement),
                    ("addition", added),
                    ("total", replacement + added),
                ):
                    require(
                        q[tag + "_" + d] == (decimal(val) if n else ""), "wrong G38 mean component"
                    )
    require(not recorded and not balances, "unmapped G38 entries")
    switches = index(files, "g38.results.switches", *prefix, "part")
    for r in files.read("g38.independent.profiles"):
        key = (
            "34" if r["panel"] == "34" else PRIMARY[1],
            Z24 if r["version"] == "z24" else r["version"],
            r["test"],
            r["part"],
        )
        agrees(switches[key], **{k: v for k, v in r.items() if k not in ("panel", "version")})
    require(
        index(files, "g38.results.primary", *prefix)
        == {k[:3]: r for k, r in switches.items() if k[0] in PRIMARY and k[-1] == "all"},
        "changed G38 primary comparison",
    )


TARGET = "i10-n00065"
REGISTERED = ("z24-loci", "onekp-loci")
UNCONTRACTED = "onekp-uncontracted"


def count_groups(files, units):
    """Compare the independent tip-ordered G39 table with the unit-ordered digests."""
    ledger = index(files, "g39.counts.all", "panel", "question")
    selected = index(files, "g39.counts.ledger", "panel", "question")
    primary = files.read("g39.counts.primary")
    order = defaultdict(dict)
    for r in files.read("g39.counts.markers"):
        order[r["panel"]][r["locus"]] = int(r["position"])
    coverage = {key: sha256() for key in ledger}
    by_key = defaultdict(list)
    integers = files.read("g39.independent.cells")
    raw = {}
    contraction = index(files, "g39.onekp.changes", "unit", "locus")
    ranges = defaultdict(list)
    for (panel, locus, q), data in groupby(integers, itemgetter("panel", "locus", "question")):
        key = panel, q
        by_key[key].append(locus)
        lines = sorted(data, key=itemgetter("unit"))
        require(len(lines) == int(ledger[key]["units"]), "G39 incomplete locus")
        group = []
        for r in lines:
            u = r["unit"]
            require(r["node"] == TARGET and r["record"] in units[u], "G39 record outside unit")
            cell = tuple(int(r[k]) for k in ("x", "z", "y", "d", *LABELS))
            require(
                min(cell) >= 0
                and cell[2 if q.startswith("I") else 0] <= 1
                and sum(cell[4:]) == prod(cell[:4]),
                "G39 candidate multiplicity or denominator",
            )
            coverage[key].update(CELL.pack(*cell))
            if key in selected:
                require(r == next(primary, None), "G39 cell differs from principal table")
            if q == "O" and panel == REGISTERED[1]:
                raw[u, locus] = cell
            if q == "O" and panel == UNCONTRACTED:
                contracted = raw.pop((u, locus))
                require(cell[:4] == contracted[:4], "OneKP treatments changed leaf coverage")
                n = sum(cell[4:])
                if n:
                    diff = [x - y for x, y in zip(cell[4:7], contracted[4:7], strict=True)]
                    require(
                        min(diff) >= 0 and sum(diff) == contracted[7] - cell[7],
                        "not a pure contraction",
                    )
                    agrees(
                        contraction.pop((u, locus)),
                        n=n,
                        drop_A=diff[0],
                        drop_B=diff[1],
                        drop_C=diff[2],
                        change_U=sum(diff),
                        pure=1,
                    )
                    ranges[u].append(Fraction(n - contracted[7], n))
            group.append((u, cell[4:]))
        yield panel, q, order[panel][locus], group
    require(next(primary, None) is None and not raw and not contraction, "unconsumed G39 records")
    for key, digest in coverage.items():
        p, q = key
        require(by_key[key] == list(order[p]), "G39 marker order mismatch")
        agrees(ledger[key], node=TARGET, loci=len(order[p]), sha256=digest.hexdigest())
        if key in selected:
            require(selected.pop(key) == ledger[key], "G39 primary treatment mismatch")
    require(set(selected) == {("chen-loci", q) for q in ("O", "I")}, "unexpected unassessed panel")
    for r in selected.values():
        agrees(r, units=0, sha256=sha256().hexdigest())
    for r in files.read("g39.onekp.limits"):
        values = ranges.pop(r["unit"])
        maximum = (sum(values) - max(values)) / (len(values) - 1)
        agrees(
            r,
            loci=len(values),
            max_possible=format(float(maximum), ".15g"),
            below_or_equal=int(2 * maximum <= 1),
        )
    require(not ranges, "missing OneKP bound")


def check_grade(grade, measurements, profiles, label):
    """The G31 LCM method is independent of the fraction-by-fraction G39 scorer."""
    values = exact(measurements)[0]

    def recode(v):
        return {"xz": "A", "xy": "B", "yz": "C"}.get(v, v)

    vote, even, odd = [recode(values[k]) for k in ("vote", "half0", "half1")]
    same = vote if vote in ("A", "B", "C") and vote == even == odd else ""
    agrees(
        grade,
        n=values["usable"],
        vote=vote,
        even=even,
        odd=odd,
        n_even=values["n0"],
        n_odd=values["n1"],
        unanimous=same,
    )
    for part, call, n in (("all", vote, "usable"), ("even", even, "n0"), ("odd", odd, "n1")):
        agrees(profiles.pop((*label, part)), n=values[n], vote=call)


def votes_by_panel(files, units):
    grades = index(files, "g39.independent.grades", "panel", "question", "unit", "window")
    profiles = index(files, "g39.results.profiles", "panel", "question", "unit", "window", "subset")
    streams = count_groups(files, units)
    results = {}
    for panel, chunk in groupby(streams, itemgetter(0)):
        markers = defaultdict(dict)
        for _, q, i, rows in chunk:
            for u, v in rows:
                bucket = markers[u, q]
                if sum(v):
                    bucket[i] = v
        for (u, q), values in markers.items():
            for window in ("own", "joint") if q in ("O", "I") else ("own",):
                label = panel, q, u, window
                raw = grades.pop(label)
                subset = values.keys()
                if window == "joint":
                    subset = subset & markers[u, ("I" if q == "O" else "O")].keys()
                check_grade(raw, [(j, values[j]) for j in sorted(subset)], profiles, label)
                if window == "own" and q in ("O", "I"):
                    results[panel, q, u] = raw
    require(not grades and not profiles, "unconsumed G39 grades")
    return results


def status(inside, outside):
    return "conflict" if inside and outside else "in" if inside else "out" if outside else "free"


def grouped(units, selections):
    lists = sorted(r for u in selections for r in units[u])
    digest = signature(lists)
    return dict(
        id="tbg" + digest[:20],
        signature=digest,
        space="records",
        records=lists,
        evidence=["ev16.g39"],
    )


def check_membership(doc, files):
    from .optional_input import block_chain

    table = index(files, "g28.results.units", "unit")
    blocks = {u: r["block"] for u, r in table.items() if r["block"]}
    units = {u: r["records"].split(",") for u, r in table.items()}
    core = {
        r["unit"] for r in files.read("g29.trees.nodes") if r["view"] == "g28_working" and r["unit"]
    }
    target = next(r for r in doc["branchDecisions"] if r["node"] == TARGET)
    known = {r["id"]: r for r in doc["memberSets"]}
    anchor_records = set(known[target["group"]]["records"])
    fixed = {u for u, r in table.items() if r["anchor"] in anchor_records}
    require(len(core) == 362 and len(fixed) == 301 and fixed <= core, "wrong G29 sample")
    votes = votes_by_panel(files, units)
    actual = index(files, "g39.results.members", "layer", "policy", "unit")
    reference = index(files, "g39.independent.members", "layer", "policy", "unit")
    bounds = index(files, "g39.results.bounds", "layer", "policy", "treatment")
    require(
        bounds == index(files, "g39.independent.bounds", "layer", "policy", "treatment"),
        "G39 independent membership mismatch",
    )
    replacement = index(files, "g39.onekp.sensitivity", "layer")
    sets = {
        r["key"]: set(filter(None, r["units"].split(","))) for r in files.read("g28.results.sets")
    }
    for claim in files.read("g28.results.claims"):
        if claim["node"] != TARGET:
            continue
        layer = claim["layer"]
        required, options = block_chain(claim, sets, blocks)
        require(
            required | fixed == core
            and not core & options
            and grouped(units, core)["id"] == claim["low"]
            and grouped(units, core | options)["id"] == claim["high"],
            "G39 attempted to replace G28 sample bounds",
        )
        for policy, swap in (("split", False), ("full", False), ("split", True)):
            field = "unanimous" if policy == "split" else "vote"
            panels = (REGISTERED[0], UNCONTRACTED) if swap else REGISTERED
            direct = defaultdict(list)
            source = defaultdict(list)
            for u in sorted(options):
                for q, p in product(("O", "I"), panels):
                    vote = votes.get((p, q, u), {}).get(field)
                    if vote in ("B", "C"):
                        direct[u, q].append(p + "-" + vote)
                        if u not in source[blocks[u], q]:
                            source[blocks[u], q].append(u)
            labels = {}
            for u in sorted(options):
                block = blocks[u]
                labels[block] = status(source[block, "I"], source[block, "O"])
                if not swap:
                    key = layer, policy, u
                    observed = actual.pop(key)
                    agrees(observed, **reference.pop(key))
                    agrees(
                        observed,
                        block=block,
                        block_status=labels[block],
                        direct=status(direct[u, "I"], direct[u, "O"]),
                        O=",".join(sorted(direct[u, "O"])),
                        I=",".join(sorted(direct[u, "I"])),
                        include_sources=",".join(source[block, "I"]),
                        exclude_sources=",".join(source[block, "O"]),
                    )
            totals = Counter(labels.values())
            for treatment in ("all",) if swap else ("all", "defer_conflicts"):
                row = replacement.pop(layer) if swap else bounds.pop((layer, policy, treatment))
                agrees(
                    row,
                    policy=policy,
                    treatment=treatment,
                    in_blocks=totals["in"],
                    out_blocks=totals["out"],
                    conflict_blocks=totals["conflict"],
                    undirected_blocks=totals["free"],
                )
                if totals["conflict"] and treatment == "all":
                    agrees(row, ways=0, fixed_362="infeasible", low="", high="")
                    continue
                lower = core | {u for u in options if labels[blocks[u]] == "in"}
                upper = core | {u for u in options if labels[blocks[u]] != "out"}
                agrees(
                    row,
                    n_low=len(lower),
                    n_high=len(upper),
                    ways=1 << (totals["free"] + totals["conflict"]),
                    fixed_362="excluded"
                    if lower != core
                    else "required"
                    if lower == upper
                    else "optional",
                )
                for k, bound in (("low", lower), ("high", upper)):
                    entry = grouped(units, bound)
                    key = entry["id"]
                    require(row[k] == key, "wrong G39 membership fingerprint")
                    if key in known:
                        require(
                            known[key]["records"] == entry["records"], "G39 membership collision"
                        )
                    else:
                        known[key] = entry
                        doc["memberSets"].append(entry)
    require(
        not reference and not actual and not bounds and not replacement, "incomplete G39 bounds"
    )
