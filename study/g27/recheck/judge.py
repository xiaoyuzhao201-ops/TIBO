"""Replay G22-G25 decision rules from the published panels, without project imports."""

import argparse
import csv
import gzip
import io
import json
from collections import Counter, defaultdict
from decimal import Decimal
from hashlib import sha256
from pathlib import Path

HERE = Path(__file__).resolve().parent
Z = ("z24", "z24retained", "z24cut", "z24raw", "paired_kew4", "paired_nuclear")
SOURCES = {"nuclear": Z, "chen": ("chen", "chen50"), "onekp": ("onekp", "onekpraw")}
SCOPES = {
    ("kew4", "all"): "full",
    ("nuclear", "same_unit"): "unit",
    ("nuclear", "literal_runs"): "runs",
    ("chen", "same_unit"): "chen",
    ("onekp", "same_unit"): "onekp",
}
ROLES = ("base", "a", "b", "common", "fresh_a", "fresh_b")
CONTROLS = (
    "only_a",
    "only_b",
    "rest",
    "base_on_a",
    "base_on_b",
    "base_shared",
    "a_shared",
    "b_shared",
)
CROSS = ("node", "branch", "peer", "policy")
DIRECTIONS = ("xz", "xy", "yz")
PROFILES = ("main", "raw_mask", "raw")
HALF = Decimal("0.5")


def check(value, reason):
    if not value:
        raise ValueError(reason)


def rows(path):
    with (gzip.open if path.suffix == ".gz" else open)(
        path, "rt", encoding="utf8", newline=""
    ) as f:
        yield from csv.DictReader(f, delimiter="\t")


def table(root, stage, name, kind="results"):
    return rows(root / f"g{stage}" / kind / (name + ".tsv.gz"))


def xkey(row, names):
    return tuple(row[k] for k in names)


def index(stream, *names):
    lookup = {}
    for r in stream:
        k = xkey(r, names) if len(names) > 1 else r[names[0]]
        check(k not in lookup, ("duplicate", k))
        lookup[k] = r
    return lookup


def match(r, **checks):
    for k, v in checks.items():
        expected = str(int(v)) if isinstance(v, bool) else str(v)
        if r[k] != expected:
            raise ValueError((k, expected, r[k], r))


def assign(target, k, v):
    check(target.setdefault(k, v) == v, ("split or merged", k))


def count(rows, field, value):
    return sum(r[field] == value for r in rows)


def combine(seq):
    seq = list(seq)
    if not seq:
        return "not_tested"
    for code in ("counter", "unavailable", "insufficient"):
        if code in seq:
            return code
    return "supports" if all(t == "supports" for t in seq) else "open"


def paired(labels):
    if any(s in ("xy", "yz") for s in labels):
        return "counter"
    if any(s in ("single", "missing") for s in labels):
        return "insufficient"
    return "supports" if all(s == "xz" for s in labels) else "unresolved"


def majority(r, prefix, labels):
    used = int(r[prefix + "usable"] or 0)
    values = [r[prefix + "min_" + k] for k in labels]
    if used < 2:
        check(not any(values), "unexpected minimum")
        return "single" if used else "missing", "", None
    minimum = [Decimal(x) for x in values]
    check(
        all(0 <= x <= 1 for x in minimum) and sum(x > HALF for x in minimum) <= 1,
        "bad minimum",
    )
    high = max(minimum)
    d = labels[minimum.index(high)]
    return d if high > HALF else "mixed", d, high


def panels(r):
    vote, d, score = majority(r, "", DIRECTIONS)
    n = int(r["usable"])
    check(int(r["n0"]) + int(r["n1"]) == n <= int(r["loci"]), "panel denominator")
    match(r, vote=vote)
    for k in ("0", "1"):
        size = int(r["n" + k])
        valid = (
            ("missing",)
            if not size
            else ("single",)
            if size == 1
            else (*DIRECTIONS, "mixed")
        )
        check(r["half" + k] in valid, "half evidence")
    dirs = (*DIRECTIONS, "unresolved")
    totals = [int(r["count_" + k]) for k in dirs]
    check(min(totals) >= 0 and bool(sum(totals)) == bool(n), "aggregate count")
    if n:
        check(abs(sum(float(r[k]) for k in dirs) - 1) < 1e-12, "panel shares")
    else:
        check(not any(r[k] for k in dirs), "empty proportions")
    return (vote, r["half0"], r["half1"], n), d, score, totals


class Diagnostics:
    def __init__(self):
        self.rows = defaultdict(Counter)
        self.best = {}
        self.ties = []
        self.changes = []
        self.examples = []
        self.mean_changes = []

    def compare(self, category, where, before, after, primary):
        a, ka, va, ia = panels(before)
        b, kb, vb, ib = panels(after)
        stats = self.rows[category]
        stats["panels"] += 1
        stats["changed_integers"] += int(ia != ib)
        stats["changed_minimum"] += int(
            any(before["min_" + k] != after["min_" + k] for k in DIRECTIONS)
        )
        stats["changed_vote"] += int(a[0] != b[0])
        stats["changed_half"] += int(a[1:3] != b[1:3])
        stats["changed_usable"] += int(
            xkey(before, ("n0", "n1")) != xkey(after, ("n0", "n1"))
        )
        stats["changed_leading_direction"] += int(ka != kb)
        if a[3] and b[3]:

            def leaders(row):
                m = max(Decimal(row[d]) for d in DIRECTIONS)
                return ",".join(d for d in DIRECTIONS if Decimal(row[d]) == m)

            l0, l1 = leaders(before), leaders(after)
            if l0 != l1:
                self.mean_changes.append((category, *where, before["side"], l0, l1))
            stats["changed_mean_leader"] += int(l0 != l1)
        stats["changed_mean"] += int(
            any(before[k] != after[k] for k in (*DIRECTIONS, "unresolved"))
        )
        stats["changed_leader_with_majority"] += int(
            ka != kb and (a[0] in DIRECTIONS or b[0] in DIRECTIONS)
        )
        line = (
            category,
            *where,
            before["side"],
            a[3],
            b[3],
            ka,
            va,
            kb,
            vb,
            *a[:3],
            *b[:3],
        )
        if a[:3] != b[:3] or ka != kb or a[3] != b[3]:
            self.changes.append(line)
        if where[0] in ("i10-n19175", "i10-n40424", "i10-n28323"):
            self.examples.append(
                (
                    *line,
                    *(
                        r[key]
                        for r in (before, after)
                        for key in ("xz", "xy", "yz", "unresolved")
                    ),
                )
            )
        if va == HALF or vb == HALF:
            check(va == vb, "changed boundary")
            self.ties.append(line)
            stats["displayed_half"] += 1
        for version, val in (("expanded", va), ("scoped", vb)):
            if val is not None and val != HALF:
                key = version, category, primary, "above" if val > HALF else "below"
                value = abs(val - HALF)
                if key not in self.best or self.best[key][0] > value:
                    self.best[key] = (value, line)
        return a, b


def initial(roots, audit):
    basis = [index(table(root, 23, "candidates", "inputs"), "node") for root in roots]
    old, current = basis
    states = index(rows(audit / "initial/decisions.tsv.gz"), "node")
    literal = index(rows(audit / "initial/literal_runs.tsv.gz"), "node")
    changed = index(rows(audit / "scope/ledgers/tree.tsv.gz"), "node")
    check(
        old.keys() == current.keys() == states.keys() == literal.keys()
        and len(old) == 20473,
        "G22 list",
    )
    scopes = index(rows(audit / "scope/ledgers/g22.tsv.gz"), "policy", "node")
    actual = set()
    for r in rows(audit / "initial/observations.tsv.gz"):
        n, p, s = r["node"], r["policy"], r["panel"]
        ref = states if p == "same_unit" else literal
        expected = scopes[p, n]
        key = p, n, s
        check(key not in actual, "duplicate observation")
        actual.add(key)
        for version, field in (("old", "before"), ("new", "after")):
            prefix = version + "_"
            vote, _, _ = majority(r, prefix, ("ab", "ac", "bc"))
            vote = vote if vote in ("ab", "ac", "bc") else ""
            label = expected[field]
            if label.startswith("direct"):
                label = vote or ("undecided" if int(r[prefix + "usable"]) else "unseen")
            match(r, **{prefix + "state": label, prefix + "vote": vote})
            match(ref[n], **{("old_" if version == "old" else "") + s: label})
    expected = {
        (p, n, s)
        for (p, n), r in scopes.items()
        if r["after"] != "absent"
        for s in (Z if p == "same_unit" else Z[-2:])
    }
    check(actual == expected, "initial coverage")
    scored = [{}, {}]
    for n, base in old.items():
        local = base["gate"] == "candidate"
        passed = (
            base["starts"] == base["passing_starts"] == "3"
            and base["forced"] == "353"
            and int(base["original_genes"]) >= 2
            and Decimal(base["min_without_one"] or "0") > HALF
        )
        check(passed == local, "G10 local " + n)
        keep = [set(), set()]
        for side in (0, 1):
            record = basis[side][n]
            ref = states[n]
            history = (
                changed[n][("before", "after")[side]]
                if n in changed
                else base["tree_nuclear"]
            )
            match(record, id=base["id"], tree_nuclear=history, local=local)
            match(ref, id=base["id"])
            topics = {
                "nuclear": history,
                "chen": base["tree_chen"],
                "onekp": base["tree_onekp"],
            }
            conflict = "conflict" in topics.values()
            screen = (
                base["gate"]
                if not local
                else "identifier_conflict"
                if conflict
                else "retained_shared"
                if "shared" in topics.values()
                else "retained_local"
            )
            values = {k: ref[("" if side else "old_") + k] for k in Z}
            for k in ("chen", "chen50", "onekp", "onekpraw"):
                values[k] = base[k]
            if not side:
                values = {k: base[k] for k in record if k in values}
            for k in Z:
                check(values[k] == ref[("" if side else "old_") + k], "G22 source")
            direct = sum(v not in ("absent", "changed_sister") for v in values.values())
            tested = sum(v in ("ab", "ac", "bc", "undecided") for v in values.values())
            positive = {
                peer
                for peer, fields in SOURCES.items()
                if all(values[k] == "ab" for k in fields)
            }
            negative = {k for k, v in values.items() if v in ("ac", "bc")}
            safe = local and not negative
            verified = safe and bool(positive)
            published = local and not conflict
            match(
                record,
                **values,
                screen=screen,
                published=published,
                both=verified and published,
                no_contrary=safe,
                genetic=verified,
                direct=direct,
                tested=tested,
            )
            for key, target in (("confirming", positive), ("opposing", negative)):
                check(
                    set(filter(None, record[key].split(","))) == target,
                    ("wrong initiator", n, key),
                )
            scored[side][n] = {
                "id": base["id"],
                "local": local,
                "crossed": conflict,
                "safe": safe,
                "genetic": verified,
            }
            keep[side] = set(record) - {
                "screen",
                "published",
                "tree_nuclear",
                "both",
                "no_contrary",
                "genetic",
                "direct",
                "tested",
                "confirming",
                "opposing",
                *Z,
            }
        check(
            keep[0] == keep[1] and all(base[k] == current[n][k] for k in keep[0]),
            "unintended candidate drift",
        )
    return scored


def bits(spec):
    return sum(1 << (int(x) - 1) for x in spec.split(",") if x)


def matrix(root, stage, tests):
    domains = defaultdict(int)
    for r in table(root, stage, "matching", "inputs"):
        domains[r["peer"], r["policy"]] |= 1 << (int(r["left"]) - 1)
    domains["kew4", "all"] = (1 << 20475) - 1
    result = {}
    for r in table(root, stage, "matrix", "inputs"):
        t = r["test"]
        detail = tests[t]
        x, z, y = (bits(r[k]) for k in ("x", "z", "y"))
        size = domains[detail["peer"], detail["policy"]]
        check(not (x & z or x & y or z & y or (x | z | y) & ~size), "matrix XYZ")
        rem = size & ~(x | z | y)
        if r.get("mode") == "include":
            d = bits(r["d"])
        else:
            d = rem & ~bits(r.get("exclude", r.get("d", "")))
        check(not d & ~rem and t not in result, "matrix D")
        areas = (x, z, y, d)
        match(
            detail,
            **{k: a.bit_count() for k, a in zip("xzyd", areas, strict=True)},
            n=size.bit_count(),
        )
        key = sha256(b"".join(a.to_bytes(2560, "little") for a in areas)).hexdigest()
        result[t] = key
    check(result.keys() == tests.keys(), "matrix coverage")
    return result


def inspect(roots, stage, diag, anchors, identity, tags):
    inputs = [
        index(table(root, stage, "comparisons", "inputs"), "test") for root in roots
    ]
    content = [
        matrix(root, stage, source) for root, source in zip(roots, inputs, strict=True)
    ]
    reports = (
        [index(table(root, stage, "comparisons"), "test", "profile") for root in roots]
        if stage != 25
        else None
    )
    evidence = [
        index(table(root, stage, "evidence"), "test", "profile", "side")
        for root in roots
    ]
    result = [{}, {}]
    check(
        inputs[0].keys() == identity.keys()
        and set(identity.values()) == inputs[1].keys()
        and len(set(identity.values())) == len(identity),
        "test bijection",
    )
    for before, after in identity.items():
        rec0, rec1 = inputs[0][before], inputs[1][after]
        peer, policy = rec0["peer"], rec0["policy"]
        match(rec1, peer=peer, policy=policy)
        profiles = PROFILES if stage != 25 and peer == "nuclear" else ("main",)
        sides = ("left",) if peer == "kew4" else ("left", "right")
        core = stage == 23 and rec0["kind"] == "all" and policy != "overlap"
        for profile in profiles:
            main = profile == "main" and (
                core if stage == 23 else stage == 24 or tags[before] == "near"
            )
            category = f"g{stage}_" + (tags[before] if profile == "main" else profile)
            where = (*anchors[before], peer, policy, profile, before, after)
            stats = [[], []]
            for side in sides:
                a = evidence[0].pop((before, profile, side))
                b = evidence[1].pop((after, profile, side))
                pair = diag.compare(category, where, a, b, main)
                for i in (0, 1):
                    stats[i].append(pair[i])
            for i, t in enumerate((before, after)):
                entries = stats[i]
                if peer == "nuclear":
                    check(entries[0][3] == entries[1][3], "unpaired usable")
                votes = tuple(paired([v[j] for v in entries]) for j in range(3))
                spec = inputs[i][t]
                if reports:
                    row = reports[i].pop((t, profile))
                    match(
                        row,
                        a=entries[0][0],
                        a_loci=entries[0][3],
                        b=entries[1][0] if len(entries) == 2 else "",
                        b_loci=entries[1][3] if len(entries) == 2 else "",
                        verdict=votes[0],
                        first=votes[1],
                        second=votes[2],
                    )
                    if stage == 23:
                        match(row, **spec, primary=main)
                    else:
                        match(row, peer=peer, policy=policy, prior=spec["prior"])
                if spec["d"] == "0":
                    votes = ("unavailable",) * 3
                result[i][t, profile] = votes
    check(not any(evidence) and not (reports and any(reports)), "unused panel")
    return result, content


def stage23(roots, audit, baseline, diag, links):
    questions = [
        index(table(root, 23, "comparisons", "inputs"), "test") for root in roots
    ]
    scope = index(rows(audit / "scope/ledgers/g23.tsv.gz"), "prior_test")
    check(scope.keys() == questions[0].keys() == questions[1].keys(), "G23 coverage")
    primary = defaultdict(list)
    pointers = {}
    tags = {}
    for t, r in scope.items():
        n, b = xkey(r, ("node", "branch"))
        for i in range(2):
            q = questions[i][t]
            match(q, **{k: r[k] for k in (*CROSS, "projected", "kind")})
            match(
                q,
                **{k: int(r[k]) - int(not i and r["added_side"] == k) for k in "xzyd"},
            )
        check(questions[0][t]["witness"] == questions[1][t]["witness"], "witness")
        pointers[t] = n, b
        tag = (
            "three"
            if r["kind"] == "three"
            else "overlap"
            if r["policy"] == "overlap"
            else "main"
        )
        if tag == "main":
            primary[n].append(t)
        tags[t] = tag
    results, hashes = inspect(roots, 23, diag, pointers, {t: t for t in scope}, tags)
    for t, r in scope.items():
        check(hashes[1][t] == r["scope_sha"], "scope G23")
        for profile in PROFILES if r["peer"] == "nuclear" else ("main",):
            links.append(
                (
                    "g23",
                    *xkey(r, CROSS),
                    r["kind"],
                    profile,
                    t,
                    t,
                    *results[0][t, profile],
                    *results[1][t, profile],
                )
            )
    scored = []
    for i, root in enumerate(roots):
        decisions = index(table(root, 23, "decisions"), "node")
        check(decisions.keys() == baseline[i].keys(), "G23 candidate coverage")
        ledger = {}
        for n, r in baseline[i].items():
            tests = [results[i][t, "main"] for t in primary[n]]
            tally = Counter(a[0] for a in tests)
            check(bool(tests) == (r["local"] and r["crossed"]), "missing primary " + n)
            positive = bool(tests) and tally["supports"] == len(tests)
            working = r["safe"] and not tally["counter"]
            replicated = working and r["genetic"]
            strict = replicated and (not r["crossed"] or positive)
            reason = (
                "local_gate"
                if not r["local"]
                else "original_counter"
                if not r["safe"]
                else "quartet_counter"
                if tally["counter"]
                else "no_challenge"
                if not tests
                else "all_supported"
                if positive
                else "open_challenge"
            )
            match(
                decisions[n],
                id=r["id"],
                working=working,
                replicated=replicated,
                challenged=strict,
                crossed=r["crossed"],
                reason=reason,
                comparisons=len(tests),
                support=tally["supports"],
                counter=tally["counter"],
                unresolved=tally["unresolved"],
                insufficient=tally["insufficient"],
                stable_support=tests.count(("supports",) * 3),
                stable_counter=tests.count(("counter",) * 3),
            )
            ledger[n] = {
                "working": working,
                "replicated": replicated,
                "challenged": strict,
                "reason": reason,
                "count": len(tests),
            }
        scored.append(ledger)
    return scored


def assignments24(roots, audit):
    scope = index(rows(audit / "scope/ledgers/g24.tsv.gz"), *CROSS)
    proj = [index(table(root, 24, "projections", "inputs"), *CROSS) for root in roots]
    check(scope.keys() == proj[0].keys() == proj[1].keys(), "G24 projection scope")
    pairs = {}
    tags = {}
    origins = {}
    for key, r in scope.items():
        for i in (0, 1):
            q = proj[i][key]
            match(
                q,
                missing=r["missing"],
                **{k: int(r[k]) - int(not i and r["added_side"] == k) for k in "xzyd"},
            )
            check(bool(q["test"]) == bool(not q["missing"]), "missing G24 arm")
        prior = r["prior_test"]
        check(prior == proj[0][key]["test"], "old G24 identifier")
        if prior:
            assign(pairs, prior, proj[1][key]["test"])
            origins.setdefault(prior, key[:2])
            tags[prior] = "full" if r["peer"] == "kew4" else "aux"
    return scope, proj, pairs, origins, tags


def stage24(roots, audit, baseline, prior, diag, links):
    scope, proj, pairs, origins, tags = assignments24(roots, audit)
    scores, content = inspect(roots, 24, diag, origins, pairs, tags)
    for k, r in scope.items():
        if not r["prior_test"]:
            continue
        q = pairs[r["prior_test"]]
        check(content[1][q] == r["scope_sha"], "G24 membership")
        for profile in PROFILES if r["peer"] == "nuclear" else ("main",):
            t = r["prior_test"]
            links.append(
                (
                    "g24",
                    *k,
                    "all",
                    profile,
                    t,
                    q,
                    *scores[0][t, profile],
                    *scores[1][q, profile],
                )
            )
    ledgers = []
    census = index(table(roots[0], 24, "census", "inputs"), "node")
    check(
        census == index(table(roots[1], 24, "census", "inputs"), "node"),
        "changed Kew census",
    )
    check(
        census.keys() == {n for n, c in baseline[0].items() if c["local"]},
        "G24 local selection",
    )
    for i, root in enumerate(roots):
        groups = defaultdict(dict)
        for (n, b, peer, policy), r in proj[i].items():
            groups[n, b][SCOPES[peer, policy]] = r["test"]
        rows24 = index(table(root, 24, "checks"), "node", "branch")
        check(groups.keys() == rows24.keys(), "G24 opposition")
        tests = defaultdict(list)
        for (n, b), ids in groups.items():

            def compare(profile, column, ids=ids, i=i):
                f = scores[i][ids["full"], "main"][column]
                peer = [
                    scores[i][t, profile if label in ("unit", "runs") else "main"][
                        column
                    ]
                    for label, t in ids.items()
                    if t and label != "full"
                ]
                alt = combine(peer) if peer else "unavailable"
                return combine((f, alt)), f, alt

            verdict, f, p = compare("main", 0)
            calculated = {
                "full_verdict": f,
                "paired_verdict": p,
                "main": verdict,
                "first": compare("main", 1)[0],
                "second": compare("main", 2)[0],
                "raw": compare("raw", 0)[0],
                "raw_mask": compare("raw_mask", 0)[0],
            }
            match(rows24[n, b], **ids, **calculated)
            tests[n].append(dict(calculated, runs=bool(ids["runs"])))
        results = index(table(root, 24, "decisions"), "node")
        check(results.keys() == baseline[i].keys(), "G24 candidate coverage")
        decisions = {}
        for n, source in baseline[i].items():
            cohort = tests[n]
            before = prior[i][n]
            status = "outside" if n not in census else "crossed" if cohort else "shared"
            shown = census[n]["shared"] if n in census else ""
            check(bool(shown) == (status == "shared"), "G24 shared")
            if n in census:
                match(census[n], status=status, id=source["id"], rivals=len(cohort))
            outcome = combine(t["main"] for t in cohort)
            working = before["working"] and outcome != "counter"
            strict = before["challenged"] and (
                status == "shared" or outcome == "supports"
            )
            reason = (
                "outside"
                if status == "outside"
                else "previous_counter"
                if not before["working"]
                else "shared"
                if status == "shared"
                else "kew_challenge_counter"
                if outcome == "counter"
                else "projection_gap"
                if outcome == "unavailable"
                else "all_supported"
                if outcome == "supports"
                else "inconclusive"
            )
            halves = bool(cohort) and all(
                t["first"] == t["second"] == "supports" for t in cohort
            )
            raw = combine(t["raw"] for t in cohort)
            masked = combine(t["raw_mask"] for t in cohort)
            match(
                results[n],
                id=source["id"],
                kew=status,
                kew_shared=shown,
                g23_working=before["working"],
                g23_strict=before["challenged"],
                other_cross=source["crossed"],
                rivals=len(cohort),
                projected=len(cohort) - count(cohort, "paired_verdict", "unavailable"),
                runs=count(cohort, "runs", True),
                all_runs=bool(cohort) and all(t["runs"] for t in cohort),
                full_support=count(cohort, "full_verdict", "supports"),
                full_counter=count(cohort, "full_verdict", "counter"),
                peer_counter=count(cohort, "paired_verdict", "counter"),
                supports=count(cohort, "main", "supports"),
                counter=count(cohort, "main", "counter"),
                open=count(cohort, "main", "open"),
                unmeasured=count(cohort, "main", "insufficient"),
                unavailable=count(cohort, "main", "unavailable"),
                main=outcome,
                raw_mask=masked,
                raw=raw,
                halves=halves,
                reason=reason,
                working=working,
                strict=strict,
            )
            decisions[n] = {
                "working": working,
                "strict": strict,
                "main": outcome,
                "reason": reason,
                "count": len(cohort),
                "raw": raw,
                "mask": masked,
                "halves": halves,
            }
        ledgers.append(decisions)
    return ledgers, pairs


def near_scope(roots, audit, renamed):
    key = ("origin", *CROSS)
    facts = index(rows(audit / "scope/ledgers/g25.tsv.gz"), *key)
    tests = index(rows(audit / "scope/ledgers/queries.tsv.gz"), "prior_g25")
    identity = {t: r["projected_g25"] for t, r in tests.items()}
    entries = [index(table(root, 25, "contexts", "inputs"), *key) for root in roots]
    check(entries[0].keys() == entries[1].keys() == facts.keys(), "G25 contexts")
    context_names = {}
    ref = {}
    roles = defaultdict(set)
    pointers = {}
    for k, r in facts.items():
        ids = []
        for version in (0, 1):
            record = entries[version][k]
            test = r["prior_test"]
            if version and r["origin"] == "g24":
                test = renamed[test]
            match(
                record,
                test=test,
                **{
                    a: r[a]
                    for a in (
                        "ancestor_a",
                        "ancestor_b",
                        "fresh_ancestor_a",
                        "fresh_ancestor_b",
                    )
                },
            )
            for name in ROLES:
                before = r["prior_" + name]
                value = identity[before] if version else before
                check(value == record[name], "G25 question")
                match(
                    tests[before],
                    added_side=r[name],
                    peer=r["peer"],
                    policy=r["policy"],
                )
                roles[before].add(name)
                pointers.setdefault(before, (r["node"], r["branch"]))
            code = "|".join(record[name] for name in ROLES[:4])
            ids.append("ctx-" + sha256(code.encode("ascii")).hexdigest()[:20])
        assign(context_names, *ids)
        ref.setdefault(ids[0], k)
    check(
        len(set(context_names.values())) == len(context_names) == 3321,
        "G25 unique contexts",
    )
    tags = {
        t: "near" if r & {"a", "b"} else "base" if "base" in r else "other"
        for t, r in roles.items()
    }
    return entries, tests, identity, pointers, tags, context_names, ref


def controls(roots, diag, entries, identity, ref):
    panels = [
        index(table(root, 25, "controls"), "context", "view", "side") for root in roots
    ]
    outcomes = [{}, {}]
    for past, present in identity.items():
        key = ref[past]
        _, node, b, peer, policy = key
        for name in CONTROLS:
            voted = [[], []]
            fields = []
            for side in ("left",) if peer == "kew4" else ("left", "right"):
                a = panels[0].pop((past, name, side))
                c = panels[1].pop((present, name, side))
                verdicts = diag.compare(
                    "g25_" + name,
                    (node, b, peer, policy, name, past, present),
                    a,
                    c,
                    False,
                )
                for i, judge in enumerate(verdicts):
                    voted[i].append(judge[0])
                fields.append((a, c))
            for i, context in enumerate((past, present)):
                r = entries[i][key]
                size = {
                    "only_a": int(r["da"]) - int(r["overlap"]),
                    "only_b": int(r["db"]) - int(r["overlap"]),
                    "rest": int(r["remaining"]),
                }
                if size.get(name) == 0:
                    check(set(voted[i]) == {"missing"}, "empty control")
                    vote = "unavailable"
                else:
                    vote = paired(voted[i])
                if peer == "nuclear":
                    check(
                        fields[0][i]["usable"] == fields[1][i]["usable"],
                        "controlled pairing",
                    )
                outcomes[i][context, name] = vote
    check(not any(panels), "surplus control")
    return outcomes


def stage25(roots, audit, baseline, prior, renamed, diag, links):
    entries, tests, identity, pointers, tags, contexts, ref = near_scope(
        roots, audit, renamed
    )
    scores, content = inspect(roots, 25, diag, pointers, identity, tags)
    for t, new in identity.items():
        match(tests[t], old_sha=content[0][t], new_sha=content[1][new])
    ctrls = controls(roots, diag, entries, contexts, ref)
    ledgers = []
    records = []
    for i, root in enumerate(roots):
        model = entries[i]
        evidence = scores[i]
        reports = index(table(root, 25, "contexts"), "origin", *CROSS)
        check(reports.keys() == model.keys(), "G25 context reports")
        aggregate = defaultdict(list)
        for k, r in model.items():
            d, da, db, both = map(int, xkey(r, ("d", "da", "db", "overlap")))
            check(d - da - db + both == int(r["remaining"]), "exterior partition")
            changed = 0 < da < d or 0 < db < d
            cid = (
                "ctx-"
                + sha256(
                    "|".join(r[name] for name in ROLES[:4]).encode("ascii")
                ).hexdigest()[:20]
            )
            values = {name: evidence[r[name], "main"] for name in ROLES}
            expected = {name: t[0] for name, t in values.items()}
            expected.update({name: ctrls[i][cid, name] for name in CONTROLS})
            expected.update(
                {
                    column: combine((values["a"][j], values["b"][j]))
                    for j, column in enumerate(("main", "first", "second"))
                }
            )
            expected.update(
                fresh=combine([expected["fresh_a"], expected["fresh_b"]]),
                common_loci=combine([expected["a_shared"], expected["b_shared"]]),
            )
            match(
                reports[k],
                context=cid,
                contrast=changed,
                shape=r["shape"],
                test=r["test"],
                **expected,
            )
            aggregate[r["node"]].append(
                dict(expected, context=cid, contrast=changed, origin=r["origin"])
            )
        scored = index(table(root, 25, "decisions"), "node")
        disputed = index(table(root, 25, "disputed"), "node")
        check(
            scored.keys() == baseline[i].keys() and disputed.keys() == aggregate.keys(),
            "G25 decision coverage",
        )
        result = {}
        for n, c in baseline[i].items():
            a = aggregate[n]
            t = prior[i][n]
            outcome = combine(r["main"] for r in a)
            working = t["working"] and outcome != "counter"
            strict = t["strict"] and (not a or outcome == "supports")
            changed = count(a, "contrast", True)
            contrast = (
                "not_tested"
                if not a
                else "every"
                if changed == len(a)
                else "some"
                if changed
                else "none"
            )
            halves = (
                all(r["first"] == r["second"] == "supports" for r in a) if a else ""
            )
            fresh = combine(r["fresh"] for r in a)
            joint = combine(r["common_loci"] for r in a)
            match(
                scored[n],
                id=c["id"],
                kew_cross=bool(t["count"]),
                other_cross=c["crossed"],
                g24_working=t["working"],
                g24_strict=t["strict"],
                g23=count(a, "origin", "g23"),
                g24=count(a, "origin", "g24"),
                contexts=len(a),
                distinct=len({r["context"] for r in a}),
                changed=changed,
                contrast=contrast,
                main=outcome,
                support=count(a, "main", "supports"),
                counter=count(a, "main", "counter"),
                missing=count(a, "main", "unavailable"),
                few=count(a, "main", "insufficient"),
                mixed=count(a, "main", "open"),
                fresh=fresh,
                joint=joint,
                halves=halves,
                working=working,
                strict=strict,
            )
            if a:
                check(scored[n] == disputed[n], "G25 disputed row")
            result[n] = {
                "working": working,
                "strict": strict,
                "main": outcome,
                "fresh": fresh,
                "joint": joint,
                "halves": halves,
                "count": len(a),
            }
        ledgers.append(result)
        records.append(reports)
    diagnostics = []
    for k, past in records[0].items():
        present = records[1][k]
        check(contexts[past["context"]] == present["context"], "context mapping")
        for name in ("main", "fresh", "common_loci", *ROLES, *CONTROLS):
            diagnostics.append((*k, name, past[name], present[name]))
        links.append(
            (
                "g25",
                *k[1:],
                k[0],
                "main",
                past["context"],
                present["context"],
                *xkey(past, ("main", "first", "second")),
                *xkey(present, ("main", "first", "second")),
            )
        )
    return ledgers, diagnostics


def signature(values):
    return sha256("\0".join(sorted(values)).encode("ascii")).hexdigest()


def scaffold(roots):
    first, second = (index(table(r, 23, "scaffold", "inputs"), "node") for r in roots)
    check(first == second and len(first) == 40949, "G10 source")
    used = set()
    children = defaultdict(list)
    for n, r in first.items():
        parent = r["parent"]
        check(not parent or parent in used, "scaffold order")
        children[parent].append(n)
        used.add(n)
    (root,) = children[""]
    members = {}
    for n in reversed(first):
        item = first[n]
        if item["sample"]:
            check(not children[n] and item["id"].startswith("tbm"), "G10 terminal")
            members[n] = frozenset((item["id"],))
        else:
            l, r = children[n]
            members[n] = members[l] | members[r]
            check(
                members[l].isdisjoint(members[r])
                and item["id"] == "tbc" + signature(members[n])[:20],
                "G10 group " + n,
            )
    check(
        len(members[root]) == 20475
        and len({r["id"] for r in first.values()}) == len(first),
        "leaf count and ID",
    )
    return root, first


def check_tree(root, stage, layer, source, judgments):
    top, items = source
    kept = {n for n, r in judgments.items() if r[layer]}
    parents = {}
    hierarchy = defaultdict(list)
    active = {}
    labels = {}
    for n, entry in items.items():
        p = entry["parent"]
        if n in kept or n == top or entry["sample"]:
            parents[n] = active[p] if p else ""
            hierarchy[parents[n]].append(n)
            labels[n] = entry["id"]
            active[n] = n
        else:
            active[n] = active[p]
    tree = index(table(root, stage, layer), "source")
    check(parents.keys() == tree.keys(), "tree selection")
    for n, p in parents.items():
        match(
            tree[n],
            id=labels[n],
            parent=labels[p] if p else "",
            sample=labels[n] if items[n]["sample"] else "",
        )

    def newick(node):
        kids = hierarchy[node]
        if kids:
            return "(" + ",".join(map(newick, kids)) + ")" + labels[node]
        return labels[node]

    expected = (newick(top) + ";").encode("ascii")
    published = (root / f"g{stage}" / "results" / (layer + ".nwk")).read_bytes().strip()
    check(published == expected, "Newick " + layer)
    return (
        len(kept),
        len(hierarchy[top]),
        signature(labels[n] for n in kept),
        sha256(expected).hexdigest(),
    )


def all_trees(roots, baselines, stages):
    source = scaffold(roots)
    for side in (0, 1):
        for n, b in baselines[side].items():
            match(source[1][n], id=b["id"])
    rows = []
    for stage, ledgers in stages.items():
        for layer in (
            ("working", "replicated", "challenged")
            if stage == 23
            else ("working", "strict")
        ):
            report = [
                check_tree(r, stage, layer, source, l)
                for r, l in zip(roots, ledgers, strict=True)
            ]
            added = [
                n
                for n, b in ledgers[1].items()
                if b[layer] and not ledgers[0][n][layer]
            ]
            lost = [
                n
                for n, b in ledgers[0].items()
                if b[layer] and not ledgers[1][n][layer]
            ]
            rows.append(
                (
                    stage,
                    layer,
                    *report[0],
                    *report[1],
                    ",".join(sorted(added)),
                    ",".join(sorted(lost)),
                )
            )
    return rows


def comparisons(links, states):
    counts = Counter()
    basic = {}
    context = {}
    for row in links:
        stage, node, branch, peer, policy, kind, profile = row[:7]
        main0, main1 = row[9], row[12]
        ident = (stage, node, branch, peer, policy, kind)
        if profile == "main":
            basic[ident] = row
        if stage == "g25":
            context[kind, node, branch, peer, policy] = (main0, main1)
    for version, j in (("expanded", 9), ("scoped", 12)):
        for row in links:
            stage, node, branch, peer, policy, kind, profile = row[:7]
            if stage == "g23" and (kind != "all" or policy == "overlap"):
                continue
            tag = (
                stage if stage != "g24" else "g24_full" if peer == "kew4" else "g24_aux"
            )
            ref = basic[row[:6]][j]
            if profile == "main":
                for offset in (1, 2):
                    counts[
                        version, tag, "half_" + str(offset - 1), ref, row[j + offset]
                    ] += 1
            else:
                counts[version, tag, profile, ref, row[j]] += 1
    for origin, node, branch, peer, policy, name, c0, c1 in states:
        if name in ("fresh", "common_loci"):
            for j, version in enumerate(("expanded", "scoped")):
                base = context[origin, node, branch, peer, policy][j]
                counts[version, "g25", name, base, (c0, c1)[j]] += 1
    return [(*k, v) for k, v in sorted(counts.items())]


def timeline(baselines, stages):
    line = []
    for n in sorted(baselines[0]):
        r = baselines[0][n]
        path = []
        for i in (0, 1):
            b = baselines[i][n]
            x, y, z = (stages[k][i][n] for k in (23, 24, 25))
            path.extend(
                (
                    b["safe"],
                    b["genetic"],
                    x["working"],
                    x["replicated"],
                    x["challenged"],
                    x["reason"],
                    x["count"],
                    y["working"],
                    y["strict"],
                    y["reason"],
                    y["count"],
                    z["working"],
                    z["strict"],
                    z["main"],
                    z["count"],
                )
            )
        line.append((n, r["id"], r["local"], r["crossed"], *path))
    return line


def collect(roots, audit):
    diag = Diagnostics()
    links = []
    baselines = initial(roots, audit)
    a = stage23(roots, audit, baselines, diag, links)
    b, renamed = stage24(roots, audit, baselines, a, diag, links)
    c, states = stage25(roots, audit, baselines, b, renamed, diag, links)
    stages = {23: a, 24: b, 25: c}
    controls = comparisons(links, states)
    border = [("tie", "both", 0, *r) for r in diag.ties]
    border.extend(
        (label, edition, dist, *r)
        for (edition, category, primary, label), (dist, r) in sorted(diag.best.items())
    )
    changed = [l for l in links if l[9:12] != l[12:15]]
    data = timeline(baselines, stages)
    summary = {
        "panels": dict(diag.rows),
        "totals": {
            k: sum(v[k] for v in diag.rows.values())
            for k in set().union(*(v.keys() for v in diag.rows.values()))
        },
        "g23_main_and_diagnostic": sum(l[0] == "g23" for l in links),
        "g24_all_projected_with_reuse_and_diagnostic": sum(
            l[0] == "g24" for l in links
        ),
        "g25_contexts": sum(l[0] == "g25" for l in links),
        "changed_comparison_rows": len(changed),
        "changed_g25_context_fields": sum(row[-1] != row[-2] for row in states),
        "changed_decision_rows": [r[0] for r in data if r[4:19] != r[19:34]],
        "panel_vote_or_leader_or_n_changed": len(diag.changes),
        "mean_leader_changes": len(diag.mean_changes),
    }
    return {
        "trees": all_trees(roots, baselines, stages),
        "candidates": data,
        "comparisons": links,
        "contexts": states,
        "sensitivity": controls,
        "border": border,
        "examples": diag.examples,
    }, summary


FLOW = "safe genetic g23_work g23_replicated g23_strict g23_reason g23_tests g24_work g24_strict g24_reason g24_tests g25_work g25_strict g25_main g25_contexts"
SAMPLE = "category node branch peer policy profile prior current side old_n new_n old_leading old_min new_leading new_min old_vote old_half0 old_half1 new_vote new_half0 new_half1"
OUTPUT = {
    "trees.tsv": "stage layer old_groups old_fan old_sha old_nwk new_groups new_fan new_sha new_nwk added removed",
    "candidates.tsv.gz": "node id local crossed "
    + " ".join(p + "_" + field for p in ("old", "new") for field in FLOW.split()),
    "comparisons.tsv.gz": "stage node branch peer policy kind profile prior current old_main old_half0 old_half1 new_main new_half0 new_half1",
    "contexts.tsv.gz": "origin node branch peer policy field old new",
    "sensitivity.tsv": "registration source comparison main control rows",
    "border.tsv": "position version distance " + SAMPLE,
    "examples.tsv": SAMPLE
    + " old_xz old_xy old_yz old_unresolved new_xz new_xy new_yz new_unresolved",
}


def emit(filename, values):
    out = io.StringIO()
    writer = csv.writer(out, delimiter="\t", lineterminator="\n")
    cols = OUTPUT[filename].split()
    writer.writerow(cols)
    for row in values:
        check(len(row) == len(cols), "column count " + filename)
        writer.writerow(
            int(value) if isinstance(value, bool) else value for value in row
        )
    return out.getvalue().encode("ascii")


def run():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--old",
        type=Path,
        default=Path("study"),
        help="old root containing g23, g24, g25",
    )
    parser.add_argument(
        "--new",
        type=Path,
        help="revised root containing g23, g24, g25 (default OLD/g27)",
    )
    parser.add_argument(
        "--audit", type=Path, help="root containing initial and scope (default OLD/g27)"
    )
    parser.add_argument(
        "--node",
        help="also print the branch record and its comparison and boundary rows",
    )
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument(
        "--verify", action="store_true", help="verify published results (default)"
    )
    mode.add_argument("--out", type=Path, help="rebuild to a new directory")
    args = parser.parse_args()
    updated = args.new or args.old / "g27"
    evidence = args.audit or args.old / "g27"
    output, summary = collect([args.old, updated], evidence)
    if args.node:
        check(any(r[0] == args.node for r in output["candidates"]), "unknown node")
    if args.out:
        args.out.mkdir(parents=True, exist_ok=False)
    for filename, cols in OUTPUT.items():
        key = filename.split(".")[0]
        entries = output[key]
        data = emit(filename, entries)
        if args.out:
            (args.out / filename).write_bytes(
                gzip.compress(data, mtime=0) if filename.endswith(".gz") else data
            )
        else:
            stored = (HERE / "results" / filename).read_bytes()
            check(
                (gzip.decompress(stored) if filename.endswith(".gz") else stored)
                == data,
                filename,
            )
        print(filename, len(entries), sha256(data).hexdigest())
        if args.node and "node" in cols.split() and key != "contexts":
            col = cols.split().index("node")
            found = [r for r in entries if r[col] == args.node]
            if found:
                print(emit(filename, found).decode("ascii"), end="")
    digest = (json.dumps(summary, indent=2, sort_keys=True) + "\n").encode("ascii")
    if args.out:
        (args.out / "summary.json").write_bytes(digest)
    else:
        check((HERE / "results/summary.json").read_bytes() == digest, "summary")
    print("summary.json", sha256(digest).hexdigest())


if __name__ == "__main__":
    run()
