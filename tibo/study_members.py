"""Resolve the G28 membership bounds and impossible cases used by later studies."""

from collections import defaultdict

from .placements import filter_intervals, split
from .study_groups import LEVELS
from .study_validation import signature
from .validate import require


def tables(files):
    blocks = defaultdict(set)
    unit_block = {}
    for row in files.read("g28.results.units"):
        if row["anchor"]:
            require(not row["block"], "unexpected block on an anchor unit")
        else:
            k = row["block"]
            blocks[k].add(row["unit"])
            unit_block[row["unit"]] = k
    require(all(k == "b" + signature(m)[:20] for k, m in blocks.items()), "wrong block label")
    subsets = {}
    for row in files.read("g28.results.sets"):
        k = row["key"]
        units = split(row["units"])
        subset = frozenset(unit_block[u] for u in units)
        require(
            k == "e" + signature(units)[:20]
            and int(row["n"]) == len(units)
            and units == set().union(*(blocks[b] for b in subset)),
            "partial or mislabelled block",
        )
        subsets[k] = subset
    proofs = defaultdict(list)
    for step in files.read("g28.independent.certificates"):
        if step["condition"] == "2":
            proofs[step["target"], step["level"]].append(step)
    return blocks, subsets, proofs, unit_block


def certificate(r, steps):
    hops = int(r["hops"])
    require(
        len(steps) == hops + 2
        and steps[0]["rule"] in ("smaller", "anchor_in")
        and steps[-1]["rule"] in ("disjoint", "larger", "anchor_out"),
        "membership certificate endpoints",
    )
    for i, s in enumerate(steps):
        require(
            int(s["step"]) == i
            and int(s["hops"]) == hops
            and s["node"] == r["node"]
            and (i == 0 or s["from"] == steps[i - 1]["to"])
            and (i in (0, hops + 1) or s["rule"] in ("unit", "pure")),
            "disconnected membership conflict",
        )
    return {
        "conflict": f"{r['layer']}/2/{r['target']}",
        "hops": hops,
        "proof": "file.g28.independent.certificates",
    }


def extensions(files, groups):
    reg = groups.regs["scoped"]
    blocks, subsets, proofs, unit_block = tables(files)
    claims = {}
    for r in files.read("g28.results.claims"):
        target, level = r["target"], r["layer"]
        raw = groups.anchor.descendants(r["node"])
        require(
            target == groups.sources[r["node"]]
            and target in groups.trees["g27.g25." + level]
            and len(raw) == int(r["anchors"]),
            "incorrect membership target",
        )
        units = reg.touched(raw)
        entry = {"layer": level, "status": r["status"], "ways": r["ways"]}
        claims[target, level] = entry
        unique = groups.projections["g28." + level].get(target)
        if r["status"] == "none":
            require(
                not r["bands"] and not unique and r["ways"] == "0" and not r["low"] and not r["high"],
                "impossible assignment displayed",
            )
            entry.update(certificate(r, proofs.pop((target, level))))
            continue
        bands = [tuple(subsets[k] for k in seg.split("/")) for seg in r["bands"].split(",")]
        checked, count = filter_intervals(bands, set(), set())
        require(checked == bands and str(count) == r["ways"], "invalid membership interval count")
        for field, mark, extra in (("low", "min", bands[0][0]), ("high", "max", bands[-1][1])):
            all_units = units.union(*(blocks[k] for k in extra))
            full = reg.expand(all_units)
            require(
                len(all_units) == int(r[mark + "_units"]) and len(full) == int(r[mark + "_records"]),
                "complete group size mismatch",
            )
            groups.remember(r[field], full, 28)
            entry[field] = r[field]
        if count == 1:
            require(
                unique == r["low"] == r["high"] and groups.whole[unique] == full,
                "unique group projection",
            )
            entry["unique"] = unique
        else:
            require(not unique, "optional members displayed as fixed")
        if r["conflict"]:
            require(
                unit_block[r["shared_unit"]] in bands[-1][1] and r["conflict"] in groups.sources,
                "shared unit conflict",
            )
            entry.update(conflictingTarget=r["conflict"], sharedUnit=r["shared_unit"])
    require(
        not proofs and set(claims) == {(k, v) for v in LEVELS for k in groups.trees["g27.g25." + v]},
        "missing target or unclaimed conflict",
    )
    return claims
