"""Cross-record constraints in linked TEL documents. No filesystem access here."""

import re
from collections import defaultdict
from decimal import Decimal
from fractions import Fraction
from hashlib import sha256
from pathlib import PurePosixPath

from .quartet_rows import direction, distances, encode, integers
from .study_histories import forms, history_context
from .study_panels import align
from .study_schema import KINDS
from .validate import canonical, dag, require

RECORD = re.compile(r"tbm\d{6}")
UNIT = re.compile(r"tbu[0-9a-f]{20}")
GROUP = re.compile(r"tbg[0-9a-f]{20}")
RESOLVED = ("xz", "xy", "yz")
SIDES = ("Left", "Right")


def signature(records):
    return sha256("\0".join(sorted(records)).encode("ascii")).hexdigest()


def checksum(value):
    return sha256(canonical(value).encode("utf-8")).hexdigest()


def content(doc):
    """Bind declarations and the transitive closure of their evidence and citations."""
    body = {k: doc[k] for k in KINDS if k != "researchBundles"}
    used = {e for group in body.values() for item in group for e in item["evidence"]}
    body["evidence"] = [r for r in doc["evidence"] if r["id"] in used]
    sources = {s["id"]: s for s in doc["sources"]}
    pending = [r["source"] for r in body["evidence"]]
    seen = set()
    while pending:
        sid = pending.pop()
        if sid not in seen:
            seen.add(sid)
            pending.extend(sources[sid].get("dependsOn", ()))
    body["sources"] = [r for r in doc["sources"] if r["id"] in seen]
    return checksum(body)


def safe_path(value):
    p = PurePosixPath(value)
    require(
        p.parts
        and not p.is_absolute()
        and p.as_posix() == value
        and ".." not in p.parts
        and "\\" not in value
        and ":" not in value
        and not any(ord(c) < 32 for c in value),
        "unsafe evidence path",
    )
    return p


def files(items):
    seen = set()
    for r in items:
        path = safe_path(r["file"])
        require(path not in seen, "duplicate research file")
        seen.add(path)
        require((path.suffix == ".gz") == (r["compression"] == "gzip"), "compression suffix")
        features = {k for k in ("rowCount", "columns", "keys") if k in r}
        if r["media"] == "tsv":
            require(
                {"columns", "rowCount"} <= features and set(r.get("keys", ())) <= set(r["columns"]),
                "invalid table keys",
            )
        else:
            require(not features, "non-tabular dimensions")


def registrations(items, idx):
    require(len({r["policy"] for r in items}) == len(items), "duplicate material policy")
    dag(((r["id"], r["predecessor"]) for r in items if "predecessor" in r), "registration")
    shared = set()
    partition_sizes = {}
    columns = {}
    for r in items:
        table = idx[r["table"]]
        require(
            r["anchorCount"] <= r["unitCount"] <= r["recordCount"]
            and table["media"] == "tsv"
            and r["recordCount"] == table["rowCount"]
            and {r["unitColumn"], "record", "study", "sample"} <= set(table["columns"])
            and r["unitColumn"] not in ("record", "study", "sample")
            and table.get("keys") == ["record"],
            "registration cardinality or table mismatch",
        )
        column = table["digest"], r["unitColumn"]
        require(
            columns.setdefault(column, r["partition"]) == r["partition"],
            "contradictory policies for the same registration column",
        )
        shared.add(
            tuple(r[k] for k in ("reference", "recordCount", "anchorCount", "anchors", "universe"))
        )
        require(
            partition_sizes.setdefault(r["partition"], r["unitCount"]) == r["unitCount"],
            "same material partition with different sizes",
        )
    require(len(shared) == 1, "unrelated material universes")


def studies(doc, idx):
    plans = doc["studyPlans"]
    require(len({p["version"] for p in plans}) == len(plans), "repeated study identity")
    dag(((r["id"], j) for r in plans for j in r["prior"]), "study plan")
    used = set()
    for r in plans:
        require(len({b["role"] for b in r["bindings"]}) == len(r["bindings"]), "repeated binding role")
        used.update(b["file"] for b in r["bindings"])
        require(
            ("criterion" in r)
            == (r["geometry"] in {"original_sides", "intersections", "exterior", "replacement"}),
            "wrong quartet criterion",
        )
        require("scopes" in r, "unspecified comparison scope")
        if "alternateRegistrations" in r:
            require(
                "registration" in r and r["registration"] not in r["alternateRegistrations"],
                "invalid registration alternatives",
            )
    require(used == {f["id"] for f in doc["evidenceFiles"]}, "unowned file")
    classes = doc["classifications"]
    dag(
        ((r["id"], r[k]) for r in classes for k in ("contractionOf", "projectionOf") if k in r),
        "classification",
    )
    dimensions = set()
    for r in classes:
        p = idx[r["study"]]
        reg = idx[r["registration"]]
        anchors = r["space"] == "anchors"
        require(
            r["registration"] in (p.get("registration"), *p.get("alternateRegistrations", ()))
            and r["topology"] in {b["file"] for b in p["bindings"]}
            and idx[r["topology"]]["media"] == "tsv",
            "wrong registration or tree assignment",
        )
        table = idx[r["topology"]]
        if "membershipView" in r:
            require(
                not anchors
                and r["membershipView"] == r["window"]
                and "memberColumns" in r
                and set(r["memberColumns"]) <= (set(table["columns"]) - {"id"})
                and table.get("keys") == ["id"]
                and r["groups"] <= table["rowCount"],
                "invalid historical membership view",
            )
        else:
            require(
                "memberColumns" not in r
                and table.get("keys") == ["id"]
                and {"id", "parent", "sample", "source"} <= set(table["columns"])
                and ("projectionOf" not in r or "target" in table["columns"])
                and r["layer"] != "historical"
                and r["groups"] + r["terminals"] + 1 == table["rowCount"],
                "classification dimensions",
            )
        require(
            r["terminals"] == reg["anchorCount" if anchors else "unitCount"]
            and r["root"]
            == ("tbc" if anchors else "tbg") + reg["anchors" if anchors else "universe"][:20]
            and r["groups"] <= r["terminals"] - 2,
            "classification extent",
        )
        tag = (p["version"], r["space"], r["layer"], r["window"])
        require(tag not in dimensions, "duplicate classification scope")
        dimensions.add(tag)
        for relation in ("contractionOf", "projectionOf"):
            if relation in r:
                upstream = idx[r[relation]]["study"]
                require(
                    upstream == r["study"] or upstream in p["prior"],
                    "unregistered classification dependency",
                )
        if "contractionOf" in r:
            before = idx[r["contractionOf"]]
            require(
                all(before[k] == r[k] for k in ("registration", "space", "root"))
                and r["groups"] <= before["groups"],
                "contraction changed material",
            )
        if "projectionOf" in r:
            source = idx[r["projectionOf"]]
            require(
                not anchors
                and source["space"] == "anchors"
                and source["layer"] == r["layer"]
                and source["registration"] == r["registration"]
                and source["groups"] >= r["groups"],
                "incompatible member projection",
            )


def membership(doc, idx):
    known_anchors = set()
    all_records = set()
    for group in doc["memberSets"]:
        items = group["records"]
        require(
            items == sorted(set(items)) and all(RECORD.fullmatch(t) for t in items),
            "invalid record set",
        )
        all_records.update(items)
        sig = signature(items)
        require(
            group["signature"] == sig
            and group["id"] == ("tbc" if group["space"] == "anchors" else "tbg") + sig[:20],
            "member signature mismatch",
        )
        if group["space"] == "anchors":
            known_anchors.update(items)
    seen = set()
    units = defaultdict(dict)
    blocks = defaultdict(dict)
    representable = {}
    for item in doc["reidentifications"]:
        group = idx[item["group"]]
        records = set(group["records"])
        state = item["state"]
        key = (group["id"], item["original"], item["target"], item.get("model"))
        require(
            key not in seen and group["space"] == "records" and item["original"] != item["target"],
            "invalid cross-registration check",
        )
        seen.add(key)
        p = idx[item["study"]]
        require(
            p["geometry"] == "registration" and p.get("registration") == item["target"],
            "wrong transfer plan",
        )
        split = state == "split"
        crossing = state == "crossing"
        require(
            representable.setdefault((group["id"], item["target"]), not split) == (not split),
            "split and complete under one policy",
        )
        require(
            all(
                (k in item) == split for k in ("blockers", "olderViews", "derivedViews", "addedAnchors")
            )
            and all((k in item) == crossing for k in ("common", "onlyGroup", "onlyOther", "opponent"))
            and ("model" in item) == (not split),
            "missing or inapplicable transfer witnesses",
        )
        if split:
            require(item["olderViews"] + item["derivedViews"] > 0, "unlocated old group")
            taken = set()
            minimum = maximum = 0
            for unit in item["blockers"]:
                inside = set(unit["inside"])
                outside = set(unit["outside"])
                # At most one anchor per unit. An anchor known to be inside
                # cannot be added when completing that same unit.
                minimum += bool(outside & known_anchors)
                maximum += not (inside & known_anchors)
                all_members = inside | outside
                require(
                    unit["inside"] == sorted(inside)
                    and unit["outside"] == sorted(outside)
                    and inside <= records
                    and not outside & records
                    and not taken & all_members
                    and all(RECORD.fullmatch(m) for m in all_members)
                    and "tbu" + signature(all_members)[:20] == unit["unit"],
                    "invalid unit cut",
                )
                all_records.update(all_members)
                taken.update(all_members)
                require(
                    blocks[item["target"]].setdefault(unit["unit"], all_members) == all_members,
                    "different members for one unit",
                )
                for t in all_members:
                    require(
                        units[item["target"]].setdefault(t, unit["unit"]) == unit["unit"],
                        "overlapping material units",
                    )
            require(minimum <= item["addedAnchors"] <= maximum, "invalid added anchors")
        if crossing:
            values = {item[k] for k in ("common", "onlyGroup", "onlyOther")}
            require(
                len(values) == 3
                and all(UNIT.fullmatch(x) for x in values)
                and GROUP.fullmatch(item["opponent"])
                and item["opponent"] != item["group"],
                "crossing needs three distinct witnesses",
            )

    for registration in doc["registrations"]:
        reg = registration["id"]
        # Each distinct observed block of k records consumes k-1 merges,
        # even if many different historical groups cut that same block.
        require(
            len(units[reg]) - len(blocks[reg])
            <= registration["recordCount"] - registration["unitCount"]
            and len(blocks[reg]) <= registration["unitCount"],
            "more merged records than the register allows",
        )
        require(
            len(all_records) <= registration["recordCount"]
            and len(known_anchors) <= registration["anchorCount"]
            and all(len(g & known_anchors) <= 1 for g in blocks[reg].values()),
            "incompatible known anchors",
        )
    for branch in doc["branchDecisions"]:
        reg = idx[branch["working"]]["registration"]
        target = set(idx[branch["group"]]["records"])
        for e in branch["extensions"]:
            for field in ("low", "high"):
                if field in e:
                    require(
                        representable.get((e[field], reg), True), "extension splits a registered unit"
                    )
                    bound = idx[e[field]]
                    require(
                        bound["space"] == "records" and set(bound["records"]) & known_anchors == target,
                        "extension bound changed known anchors",
                    )
            if "unique" in e:
                whole = set(idx[e["unique"]]["records"])
                require(
                    whole & known_anchors == target
                    and all(blocks[reg][units[reg][k]] <= whole for k in whole if k in units[reg]),
                    "complete expression changed known members",
                )


def decisions(items, idx):
    seen = set()
    sources = set()
    kept = defaultdict(int)
    removed = defaultdict(int)
    for r in items:
        q = idx[r["study"]]
        category = r["projection"]
        a = idx[r["group"]]
        members = set(a["records"])
        tag = r["study"], r["node"]
        side = r["study"], r["group"]
        require(
            tag not in seen
            and side not in sources
            and a["space"] == "anchors"
            and q["geometry"] == "exterior",
            "invalid decision subject",
        )
        seen.add(tag)
        sources.add(side)
        for next_id, name, level in (
            ("working", "starting", "working"),
            ("strict", "priorStrict", "strict"),
        ):
            tree, before = idx[r[next_id]], idx[r[name]]
            require(
                tree["study"] == r["study"]
                and tree["layer"] == before["layer"] == level
                and tree["space"] == "anchors"
                and tree.get("contractionOf") == before["id"],
                "mismatched comparison trees",
            )
        require(
            idx[r["starting"]]["study"] == idx[r["priorStrict"]]["study"]
            and idx[r["starting"]]["study"] in q["prior"],
            "different or unrelated initial versions",
        )
        require(
            r["visible"] <= len(members)
            and (category == "singleton") == (r["visible"] == 1)
            and (category == "empty") == (r["visible"] == 0),
            "invalid projection size",
        )
        crossed = category == "crossing"
        require(
            (r["opponents"] > 0) == crossed
            and r["tests"] <= 3 * r["opponents"]
            and ("halves" in r) == crossed,
            "projection and test scope",
        )
        votes = {r["matched"], r["native"]}
        if not crossed:
            require(votes == {"not_tested"}, "an untested branch cannot vote")
            status = "not_tested"
        else:
            require(
                "not_tested" not in votes and (r["tests"] or votes == {"insufficient"}),
                "missing comparison",
            )
            status = (
                "counter"
                if "counter" in votes
                else "supports"
                if votes == {"supports"}
                else "insufficient"
            )
        require(
            status == r["decision"]
            and r["keepWorking"] == (status != "counter")
            and r["keepStrict"] == (r["sourceStrict"] and status in ("supports", "not_tested")),
            "incorrect contraction",
        )
        # Decision records may describe only part of a tree. The number
        # retained and the number removed must each fit the declared trees.
        for level, original, retain in (
            ("working", "starting", "keepWorking"),
            ("strict", "priorStrict", "keepStrict"),
        ):
            if level == "strict" and not r["sourceStrict"]:
                continue
            out = r[level]
            (kept if r[retain] else removed)[out] += 1
            require(
                kept[out] <= idx[out]["groups"]
                and removed[out] <= idx[r[original]]["groups"] - idx[out]["groups"],
                "decisions exceed tree counts",
            )
        needed = ["working", "strict"] if r["sourceStrict"] else ["working"]
        require([e["layer"] for e in r["extensions"]] == needed, "missing original layer")
        for e in r["extensions"]:
            require(len(e["ways"]) <= 10000, "oversize decimal count")
            one = e["status"] == "one"
            none = e["status"] == "none"
            require(
                (e["ways"] == "1") == one
                and (e["ways"] == "0") == none
                and ("unique" in e) == one
                and ("low" in e) == ("high" in e) == (not none)
                and ("conflict" in e) == none,
                "invalid extension status",
            )
            require(
                ("proof" in e) == ("hops" in e) and ("conflictingTarget" in e) == ("sharedUnit" in e),
                "unpaired extension witnesses",
            )
            if "proof" in e:
                proof = idx[e["proof"]]
                require(
                    none
                    and proof["media"] == "tsv"
                    and {"target", "step", "level", "hops"} <= set(proof["columns"]),
                    "misplaced conflict proof",
                )
            if "sharedUnit" in e:
                require(
                    not (one or none)
                    and UNIT.fullmatch(e["sharedUnit"])
                    and e["conflictingTarget"] != r["node"],
                    "invalid competition for a supplementary unit",
                )
            if one:
                whole = idx[e["unique"]]
                require(
                    whole["id"] == e["low"] == e["high"]
                    and whole["space"] == "records"
                    and members <= set(whole["records"]),
                    "wrong extension members",
                )
            elif not none:
                low = set(idx[e["low"]]["records"])
                high = set(idx[e["high"]]["records"])
                require(
                    GROUP.fullmatch(e["low"]) and GROUP.fullmatch(e["high"]) and low < high,
                    "nonunique bounds",
                )
                # Each admissible set adds a subset of the optional records.
                # Four bits per decimal digit suffice even for a very wide
                # interval. Decimal also accepts counts beyond int(str)'s limit.
                bits = min(len(high) - len(low), 4 * len(e["ways"]))
                require(Decimal(e["ways"]) <= 1 << bits, "too many extensions for these bounds")

        if len(needed) == 2:
            a, b = r["extensions"]
            aw, bw = a["ways"], b["ways"]
            require(
                (len(aw), aw) <= (len(bw), bw)
                and (aw != bw or (a.get("low"), a.get("high")) == (b.get("low"), b.get("high"))),
                "strict contraction added extension constraints",
            )


def proportion(r):
    require(len(r["numerator"]) <= 4000 and len(r["denominator"]) <= 4000, "oversize fraction")
    a, b = int(r["numerator"]), int(r["denominator"])
    require(b > 0 and 0 <= a <= b, "invalid exact proportion")
    f = Fraction(a, b)
    require((a, b) == (f.numerator, f.denominator), "non-reduced proportion")
    return f


def transitions(items, idx):
    seen = set()
    for r in items:
        tag = (r["study"], r["test"])
        require(
            tag not in seen
            and idx[r["study"]]["geometry"] == "matched_change"
            and r["basis"] in idx[r["study"]]["prior"]
            and idx[r["study"]].get("registration") == idx[r["basis"]].get("registration")
            and all(
                idx[c]["study"] == r["basis"] and idx[c]["projection"] == "crossing"
                for c in r["claims"]
            ),
            "wrong transition scope",
        )
        seen.add(tag)
        panel = idx[r["test"]]
        maximum = panel["x"] * panel["z"] * panel["y"] * panel["d"]
        require(
            0 < r["usable"] <= min(r["loci"], r["choices"])
            and r["switched"] > 0
            and r["choices"] <= maximum * r["usable"]
            and r["choices"]
            == sum(r[k] for k in ("stable", "switched", "toUnresolved", "fromUnresolved", "unresolved"))
            and r["minimumSwitches"] <= r["switched"],
            "transition count identity",
        )
        opposite = (
            all(r["matched" + s] in RESOLVED for s in SIDES) and r["matchedLeft"] != r["matchedRight"]
        )
        require(("directMean" in r) == ("directMinimum" in r) == opposite, "direction pair condition")
        first = r["first"]
        if opposite:
            n = r["usable"]
            mean = proportion(r["directMean"])
            low = proportion(r["directMinimum"])
            # Dropping the largest per-locus fraction gives low. Each
            # fraction is bounded by the number of switched quartets at
            # its locus. A mean of one leaves no other witness type.
            peak = n * mean - (n - 1) * low
            require(
                n >= 2 and r["minimumSwitches"] >= 2 and 0 < low <= mean <= peak <= 1,
                "opposed directions require a common fraction",
            )
            require(
                n * mean <= r["switched"]
                and (
                    mean != 1
                    or (
                        r["switched"] == r["choices"]
                        and (first["left"], first["right"]) == (r["matchedLeft"], r["matchedRight"])
                    )
                ),
                "infeasible direct switches",
            )
            if n == r["choices"]:
                require(peak == 1 and (n * mean).denominator == 1, "one quartet per measured locus")
        ids = [first[x] for x in "xzyd"]
        require(
            len(set(ids)) == 4 and len(first["runs"]) == 4 and first["left"] != first["right"],
            "distinct quartet required",
        )
        for s in ("left", "right"):
            raw = first[s + "Tree"].encode("ascii")
            require(len(raw) <= 512 and re.fullmatch(rb"[\d,()]+;", raw), "invalid witness encoding")
            tree = integers(raw)
            require(encode(tree) == first[s + "Tree"], "noncanonical quartet")
            d = distances(tree)
            require(
                set(d) == set(ids) and direction(d, *ids) == RESOLVED.index(first[s]),
                "witness direction mismatch",
            )


def histories(items, idx):
    seen = set()
    attainable = defaultdict(set)
    for r in items:
        tag = tuple(
            r[x] for x in ("study", "view", "traitCode", "coverage", "root", "costGain", "costLoss")
        )
        require(
            tag not in seen and idx[r["study"]]["geometry"] == "histories", "history profile identity"
        )
        seen.add(tag)
        if "classification" in r:
            tree = idx[r["classification"]]
            require(
                tree["study"] in idx[r["study"]]["prior"]
                and (
                    "sampling" in r
                    or tree["registration"]
                    in (
                        idx[r["study"]].get("registration"),
                        *idx[r["study"]].get("alternateRegistrations", ()),
                    )
                )
                and r["observed"] + r["unknown"] <= tree["terminals"],
                "unrelated history tree",
            )
        require(
            (r["observations"] == "observed") == bool(r["observed"])
            and r["unknown"] + r["observed"] > 0,
            "missing observations are not a negative result",
        )
        require("score" in r and "optima" in r, "incomplete history profile")
        if not r["observed"]:
            require(not r["score"], "unconstrained tips cannot force changes")
            if r["root"] == "free":
                require(
                    {o["root"] for o in r["optima"]} == {"0", "1"},
                    "unobserved free root requires both states",
                )
        if r["root"] == "free":
            # With n1 present tips and n0 absent tips the constant-root
            # assignments cost at most gain*n1 and loss*n0 respectively.
            # Even without the split, ceil(score/gain)+ceil(score/loss) <= n.
            gain, loss = r["costGain"], r["costLoss"]
            need = [(r["score"] + rate - 1) // rate for rate in (gain, loss)]
            require(sum(need) <= r["observed"], "free root exceeds terminal cost bound")
            if "stateCounts" in r:
                counts = r["stateCounts"]
                require(
                    need[0] <= counts["1"] and need[1] <= counts["0"],
                    "free root exceeds observed state bound",
                )
        for pair in r["optima"]:
            # Keeping every internal state at the prescribed root gives
            # a feasible assignment with at most one change per known tip.
            cost = r["costGain"] if pair["root"] == "0" else r["costLoss"]
            require(r["score"] <= cost * r["observed"], "history more costly than changing known tips")
            require(
                pair["gains"] or not pair["losses"] or pair["root"] == "1",
                "loss requires a present state",
            )
            require(
                pair["losses"] or not pair["gains"] or pair["root"] == "0",
                "gain requires an absent state",
            )
            require(
                r["root"] in ("free", pair["root"])
                and r["costGain"] * pair["gains"] + r["costLoss"] * pair["losses"] == r["score"],
                "history score mismatch",
            )
            attainable[tag[:4]].add((pair["root"], pair["gains"], pair["losses"]))

    # Changing costs cannot make a previously feasible assignment
    # disappear. Only reuse it on the same panel and an allowed root.
    for r in items:
        panel = tuple(r[x] for x in ("study", "view", "traitCode", "coverage"))
        for root, gains, losses in attainable[panel]:
            if r["root"] in ("free", root):
                require(
                    r["score"] <= r["costGain"] * gains + r["costLoss"] * losses,
                    "more costly than an attainable history",
                )


def check_studies(doc, idx):
    if not doc["researchBundles"]:
        require(not any(doc[k] for k in KINDS), "orphaned research records")
        return
    require(len(doc["researchBundles"]) == 1, "one coherent research root required")
    bundle = doc["researchBundles"][0]
    from .schema import collections_for

    collections_for(bundle["parent"]["tel"])
    require(doc["taxa"] or doc["release"] == bundle["publicRelease"], "public bundle release identity")
    for field, kind in (
        ("plans", "studyPlans"),
        ("registrations", "registrations"),
        ("classifications", "classifications"),
    ):
        require(bundle[field] == [r["id"] for r in doc[kind]], "bundle reference order")
    require(
        bundle["parent"]["release"] not in (doc["release"], bundle["publicRelease"]),
        "cyclic scientific version",
    )
    files(doc["evidenceFiles"])
    registrations(doc["registrations"], idx)
    studies(doc, idx)
    membership(doc, idx)
    decisions(doc["branchDecisions"], idx)
    align(doc, idx)
    transitions(doc["quartetTransitions"], idx)
    histories(doc["historyProfiles"], idx)
    forms(doc["formProfiles"], idx)
    history_context(doc, idx)
    require(content(doc) == bundle["content"], "linked research content digest")
