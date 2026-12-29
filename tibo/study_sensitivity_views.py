"""Recover G41 parent edges from activated complete sets and compare their historical appearances."""

from collections import Counter, defaultdict

from .registry import hierarchy
from .sensitivity_results import PANELS, TAGS
from .study_followup_decisions import agrees, index
from .study_groups import records, tags
from .validate import require


def membership_tree(rows, reg, known, layer, condition):
    """A G41 view stores exact groups and their G10 targets. Parentage follows containment."""
    active = {r["id"]: r for r in rows if condition in tags(r[layer])}
    clades = {k: reg.exact(frozenset(known[k]["records"])) for k in active}
    for r in hierarchy(reg.root, reg.units, clades):
        owner = active.get(r["id"], {})
        yield dict(r, source=owner.get("source", ""), target=owner.get("target", ""))


def activate(table, row, panel, layer, policy):
    """A root or a one-unit terminal needs no activation record."""
    if not row["source"]:
        return
    key = row["id"]
    item = table.setdefault(
        key, dict(id=key, source=row["source"], target=row["target"], working=[], strict=[])
    )
    require(
        item["source"] == row["source"] and item["target"] == row["target"],
        "G41 changed target identity",
    )
    item[layer].append(panel + "." + policy)


def views(design, table):
    export = []
    for k, entry in sorted(table.items()):
        export.append(
            {name: ",".join(v) if isinstance(v, list) else v for name, v in entry.items()}
        )
        require(k in design.known, "unregistered G41 membership")
    return export


def historical(files, known, candidates):
    """Match every listed identity against explicit old expressions and original records."""
    history = {}
    for r in files.read("registry.inputs.clades"):
        k = r["id"]
        if k in candidates:
            require(known[k]["records"] == records(r["records"]), "historical set changed")
            history[k] = r["views"]
    return history


def compare(files, design):
    """Jointly index memberships, retaining newly unique observations absent from the base."""
    available = {
        (r["panel"], r["layer"], r["policy"])
        for r in files.read("g41.results.summary")
        if r["feasible"] == "1"
    }
    shown = defaultdict(dict)
    for row in files.read("g41.results.new"):
        tag = row["panel"], row["layer"], row["policy"]
        require(tag in available, "new group on an infeasible layer")
        shown[tag][row["node"]] = row
    historical_sets = historical(
        files, design.known, {r["id"] for group in shown.values() for r in group.values()}
    )
    candidates = index(files, "g41.results.members", "panel", "layer", "policy", "node")
    stable = index(files, "g41.constraints.stable", "layer", "policy", "node")
    changes = index(files, "g41.constraints.transitions", "panel", "layer", "policy", "node")
    summary = index(files, "g41.results.persistence", "layer", "policy")
    result = []
    counts = []
    for layer, policy in TAGS:
        key = layer, policy
        total = summary[key]
        available_count = sum((p, *key) in available for p in PANELS)
        agrees(total, feasible_panels=available_count)
        full = available_count == len(PANELS)
        panels = {p: shown[p, *key] for p in PANELS}
        old = panels["g40"]
        every = set.intersection(*(set(x) for x in panels.values()))
        union = set.union(*(set(x) for x in panels.values()))
        tally = Counter()
        for node in sorted(union):
            present = {p: groups[node] for p, groups in panels.items() if node in groups}
            identifiers = {r["id"] for r in present.values()}
            require(
                len(identifiers) == 1,
                "different unique groups cannot coexist in this common solution",
            )
            first = next(iter(present.values()))
            member = first["id"]
            past = historical_sets.get(member, "")
            claim = design.claims[layer][node]
            require(bool(past) == (member in claim.history), "G28 historical expression mismatch")
            for p, r in present.items():
                agrees(
                    r,
                    shown=int(bool(past)),
                    id=member,
                    target=claim.target,
                    records=len(design.known[member]["records"]),
                )
            is_base = node in old
            same = node in every
            if same:
                agrees(stable.pop((*key, node)), id=member)
            if is_base:
                tally[bool(past), same] += 1
            lost = defaultdict(list)
            for p in PANELS[1:]:
                if (p in present) == is_base:
                    continue
                item = changes.pop((p, *key, node))
                agrees(
                    item,
                    transition="lost_unique" if is_base else "new_unique",
                    base_id=member if is_base else "",
                    id="" if is_base else member,
                )
                if is_base:
                    after = candidates[p, *key, node]
                    require(
                        after["operation"] == "replace" and after["low"] != after["high"],
                        "missing multiple endpoints",
                    )
                    (end,) = [label for label in ("low", "high") if after[label] == member]
                    lost[end].append(p)
            result.append(
                dict(
                    layer=layer,
                    policy=policy,
                    node=node,
                    target=claim.target,
                    id=member,
                    units=first["units"],
                    records=first["records"],
                    base=int(is_base),
                    displayed=int(bool(past)),
                    views=past,
                    always_same=int(same),
                    unique_count=len(present),
                    unique_in=",".join(present),
                    lost_to_low=",".join(lost["low"]),
                    lost_to_high=",".join(lost["high"]),
                )
            )
        if full:
            agrees(
                total,
                base_new=len(old),
                any_new=len(union),
                always_unique=len(every),
                always_identical=len(every),
            )
        counts.append(
            dict(
                layer=layer,
                policy=policy,
                feasible_panels=available_count,
                base_new=total["base_new"],
                any_new=total["any_new"],
                stable=total["always_identical"],
                displayed=tally[True, True] + tally[True, False] if full else "",
                both=tally[True, True] if full else "",
                displayed_only=tally[True, False] if full else "",
                stable_only=tally[False, True] if full else "",
                neither=tally[False, False] if full else "",
            )
        )
    require(not stable and not changes, "unmatched G41 stability comparison")
    return dict(overlap=counts, history=result)
