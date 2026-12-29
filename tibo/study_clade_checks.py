"""Reconcile G72 endpoints, class weights and independently tabulated votes."""

from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256

from .study_combinations_checks import Roles
from .study_conditions_checks import indexed, key
from .validate import require

PANELS = ("z24-loci", "onekp-loci", "chen-loci")
CASE = "layer node clade"
PROFILE = "panel node unit question withdrawn"
GRADE = "n vote n0 half0 n1 half1"


def same(r, **values):
    for k, v in values.items():
        require(r[k] == str(v), f"G72 inconsistent {k}")


def members(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length() - 1
        mask ^= bit


def operations(files):
    actions = indexed(files, "g72.scores.actions", "panel action")
    for a in actions.values():
        for field in ("anchors", "kew", "tips"):
            same(a, count=len(set(a[field].split(",")) - {""}))
    clades = indexed(files, "g72.scores.clades", "clade")
    axes = {}
    strata = defaultdict(list)
    for c, r in clades.items():
        leaves = set(r["kew"].split(","))
        require(2 <= len(leaves) <= 8, "G72 tip range")
        acts = [actions[p, r[p]] for p in PANELS]
        for a in acts:
            require(set(a["kew"].split(",")) - {""} <= leaves, "G72 outside withdrawal")
        axes[c] = tuple(a["anchors"] for a in acts)
        m = len(set(",".join(axes[c]).split(",")) - {""})
        sizes = [int(a["count"]) for a in acts]
        same(r, leaves=len(leaves), matched=m, maximum=max(sizes), roles=sum(sizes))
        strata["all"].append(c)
        strata[
            "2" if len(leaves) == 2 else "3-4" if len(leaves) <= 4 else "5-8"
        ].append(c)
        strata[
            "none"
            if not m
            else "one"
            if m == 1
            else "many_separate"
            if max(sizes) == 1
            else "many_same"
        ].append(c)
    return actions, clades, axes, strata


def changed_profiles(files, actions):
    ledger = Counter()
    for r in files.read("g72.effects.ledger"):
        if r["method"] == "joint":
            ledger[r["panel"]] += int(r["profiles"])
    count = Counter()
    for r in files.read("g72.scores.changes"):
        p = r["panel"]
        require(int(actions[p, r["action"]]["count"]) > 1, "G72 not joint")
        count[p] += 1
    for r in files.read("g72.scores.coverage"):
        p = r["panel"]
        same(
            r,
            changes=count[p],
            multi=sum(q == p and int(a["count"]) > 1 for (q, _), a in actions.items()),
        )
        require(count[p] == ledger[p], "G72 ledger")
    for r in files.read("g72.effects.blocks"):
        a, b = map(int, key("before after")(r))
        require(0 <= a < 8 and 0 <= b < 8, "G72 support mask")
        same(r, altered=int(bool(a) != bool(b)))


def reconcile(files, layer, clades, axes, classes, cohorts, identities):
    roles = Roles(files)
    g54 = {
        r["anchor"]: r
        for r in files.read("g54.results.solutions")
        if r["policy"] == "split" and r["layer"] == layer
    }
    columns = key(
        "requests conflicts deferred forced_in forced_out open newly_unique variables_sha256 new_sha256"
    )
    mapped = {}
    n54 = n69 = 0
    for c, r in clades.items():
        i = classes[c]
        if int(r["matched"]) <= 1:
            anchor = next(filter(None, axes[c]), "")
            require(columns(g54[anchor]) == columns(cohorts[i]), "G72 single reference")
            n54 += 1
        if int(r["maximum"]) <= 1:
            coords = tuple(
                roles.coords[layer, 1 << j, value] for j, value in enumerate(axes[c])
            )
            mapped[i, coords] = True
            n69 += 1
    for i, (z, o, h) in mapped:
        same(cohorts[i], hard_feasible=roles.hard[layer, o, h] >> z & 1)
        for n, (lost, changed) in identities.items():
            a, b = roles.events.get((layer, n, o, h), roles.events[layer, n, 0, 0])
            require(
                (a >> z & 1, b >> z & 1) == (lost >> i & 1, changed >> i & 1),
                "G72 G69 outcome",
            )
    same(
        indexed(files, "g72.results.alignment", "layer")[layer],
        g54=n54,
        g69=n69,
        g69_classes=len(mapped),
        projected_groups=n69 * len(identities),
    )


def outcomes(files, clades, axes, strata):
    old = indexed(files, "g69.results.groups", "layer node")
    groups = indexed(files, "g72.results.groups", "layer node")
    require(groups.keys() == old.keys(), "G72 group keys")
    counter = indexed(files, "g72.results.counterexamples", CASE)
    states = indexed(files, "g72.witness.states", CASE)
    summary = indexed(files, "g72.results.summary", "layer stratum")
    endpoints = defaultdict(list)
    for r in files.read("g72.results.endpoints"):
        endpoints[r["layer"], r["node"]].append((int(r["mask"], 16), r))
    seen = set()
    rank = {
        c: (*map(int, key("leaves matched maximum")(r)), c) for c, r in clades.items()
    }
    for l in ("working", "strict"):
        classes = {
            r["clade"]: int(r["index"])
            for r in files.read("g72.results.index")
            if r["layer"] == l
        }
        require(classes.pop("") == 0 and classes.keys() == clades.keys(), "G72 control")
        cohorts = {
            int(r["index"]): r
            for r in files.read("g72.results.cohorts")
            if r["layer"] == l
        }
        require(set(cohorts) == set(range(len(cohorts))), "G72 indices")
        weights = defaultdict(list)
        for c, i in classes.items():
            weights[i].append(c)
        require(weights.keys() <= cohorts.keys(), "G72 unknown class")
        eligible = 0
        for i, r in cohorts.items():
            hard = int(r["conflicts"] == "0")
            same(r, clades=len(weights[i]), hard_feasible=hard)
            eligible |= hard << i
        scope = {}
        for s, ids in strata.items():
            mask = sum(1 << i for i in {classes[c] for c in ids})
            scope[s] = mask, Counter()
            same(
                summary[l, s],
                clades=len(ids),
                feasible=sum(eligible >> classes[c] & 1 for c in ids),
            )
        identities = {}
        for r in files.read("g72.results.identity"):
            if r["layer"] != l or not r["original"]:
                continue
            n = r["node"]
            lost, changed = (int(r[k + "_mask"], 16) for k in ("loss", "change"))
            identities[n] = lost, changed
            bad = lost | changed
            require(
                not lost & changed and not bad & 1 and bad.bit_length() <= len(cohorts),
                "G72 masks",
            )
            prev = old[l, n]
            same(
                r,
                original=prev["original"],
                g49=prev["g49"],
                lost=sum(len(weights[i]) for i in members(lost)),
                changed=sum(len(weights[i]) for i in members(changed)),
            )
            prior = all(prev[k] == "1" for k in ("g49", "g54", "same"))
            failed = sorted((c for i in members(bad) for c in weights[i]), key=rank.get)
            hard = [c for c in failed if eligible >> classes[c] & 1]
            same(
                groups[l, n],
                original=r["original"],
                prior=int(prior),
                g49=prev["g49"],
                g54=prev["g54"],
                g69=prev["same"],
                same=int(not bad),
                lost=r["lost"],
                changed=r["changed"],
                hard_failed=len(hard) if eligible else "",
                first=next(iter(failed), ""),
                hard_first=next(iter(hard), ""),
                **{
                    "min_" + k: min((rank[c][i] for c in failed), default="")
                    for i, k in enumerate(("leaves", "matched", "maximum"))
                },
            )
            for mask, totals in scope.values():
                totals.update(
                    {
                        "original": 1,
                        "prior": int(prior),
                        "same": int(not mask & bad),
                        "retained": int(prior and not mask & bad),
                        "hard_retained": int(prior and not mask & eligible & bad),
                    }
                )
            if not prior:
                continue
            for c in failed:
                i = classes[c]
                case = l, n, c
                seen.add(case)
                ok = eligible >> i & 1
                same(
                    counter[case],
                    leaves=rank[c][0],
                    matched=rank[c][1],
                    maximum=rank[c][2],
                    hard=ok,
                    state="lost" if lost >> i & 1 else "changed",
                )
                (end,) = [e for m, e in endpoints[l, n] if m >> i & 1]
                same(
                    states[case],
                    hard=ok,
                    kew=clades[c]["kew"],
                    conflicts=cohorts[i]["conflicts"],
                    deferred=cohorts[i]["deferred"],
                    **{
                        k: end[k]
                        for k in ["ways", "min_units", "max_units", "low", "high"]
                    },
                )
        require(
            set(identities) == {n for layer, n in old if layer == l},
            "G72 original denominator",
        )
        for s, (mask, totals) in scope.items():
            same(
                summary[l, s],
                **{
                    **totals,
                    "hard_retained": totals["hard_retained"] if mask & eligible else "",
                },
            )
        reconcile(files, l, clades, axes, classes, cohorts, identities)
    require(seen == states.keys() == counter.keys(), "G72 witness coverage")


def grade(vectors):
    rows = [v for v in vectors if sum(v)]
    n = len(rows)
    if n < 2:
        return [str(n), "single" if n else "missing"]
    for i, letter in enumerate("ABC"):
        xs = [Fraction(v[i], sum(v)) for v in rows]
        if sum(xs) - max(xs) > Fraction(n - 1, 2):
            return [str(n), letter]
    return [str(n), "mixed"]


def markers(files, profiles):
    data = defaultdict(dict)
    for r in files.read("g72.independent.materials.markers"):
        data[key(PROFILE)(r)][int(r["position"])] = r
    require(
        data.keys() == {k for k, r in profiles.items() if r["method"] == "recount"},
        "G72 missing recount",
    )
    for k, rows in data.items():
        require(rows.keys() == set(range(353)), "G72 marker ordinals")
        previous = []
        for prefix, q in (("", (*k[:-1], "")), ("after_", k)):
            vectors = []
            digest = sha256()
            for i in range(353):
                r = rows[i]
                v = [int(r[prefix + j]) for j in ("a", "b", "c", "unresolved")]
                require(
                    min(v) >= 0
                    and (not previous or all(x <= y for x, y in zip(v, previous[i]))),
                    "G72 new quartet",
                )
                digest.update(("\t".join([r["locus"], *map(str, v)]) + "\n").encode())
                vectors.append(v)
            same(profiles[q], vectors_sha256=digest.hexdigest())
            require(
                tuple(grade(vectors) + grade(vectors[::2]) + grade(vectors[1::2]))
                == key(GRADE)(profiles[q]),
                "G72 independent grade",
            )
            previous = vectors


def witnesses(files, actions, clades):
    profiles = indexed(files, "g72.independent.materials.profiles", PROFILE)
    markers(files, profiles)
    originals = {}
    for r in files.read("g40.scores.profiles"):
        k = (*key("panel node unit question")(r), "")
        if k in profiles:
            originals[k] = r
    causes = defaultdict(set)
    seen = set()
    cause = CASE + " block cause cause_block question"
    for r in files.read("g72.witness.votes"):
        p, n, u, q, w = key("panel cause unit question withdrawn")(r)
        pre = p, n, u, q, ""
        post = p, n, u, q, w
        seen.update([pre, post])
        same(
            r,
            withdrawn=actions[p, clades[r["clade"]][p]]["tips"],
            record=originals[pre]["record"],
        )
        require(
            w
            and key(GRADE)(r)
            == key(GRADE)(originals[pre])
            == key(GRADE)(profiles[pre]),
            "G72 before vote",
        )
        require(
            key("after_n after after_n0 after0 after_n1 after1")(r)
            == key(GRADE)(profiles[post]),
            "G72 after vote",
        )
        empty = "0" in r["remaining"].split(",")
        same(r, coverage="empty_role" if empty else "measured")
        same(profiles[pre], method="baseline")
        same(profiles[post], method="empty_role" if empty else "recount")
        if empty:
            same(
                profiles[post],
                vectors_sha256="",
                n=0,
                vote="missing",
                n0=0,
                half0="missing",
                n1=0,
                half1="missing",
            )
        causes[key(cause)(r)].add(r["coverage"])
    require(seen == profiles.keys(), "G72 evidence coverage")
    for name, expected, fields in (("causes", causes, cause), ("states", None, CASE)):
        if expected is None:
            expected = defaultdict(set)
            for k, v in causes.items():
                expected[k[:3]].update(v)
        rows = indexed(files, "g72.witness." + name, fields)
        require(rows.keys() == expected.keys(), "G72 cause keys")
        for k, v in expected.items():
            same(rows[k], coverage=",".join(sorted(v)))


def check_clades(files):
    actions, clades, axes, strata = operations(files)
    changed_profiles(files, actions)
    outcomes(files, clades, axes, strata)
    witnesses(files, actions, clades)
