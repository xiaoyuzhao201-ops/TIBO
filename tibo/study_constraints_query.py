"""Read layer-wide G40 conditions separately from the earlier single-target evidence."""

from collections import Counter, defaultdict

from .study_constraints import classification
from .validate import require


def no_tree(ledger, name):
    """An infeasible system has no displayable tree, not even for locally feasible nodes."""
    if name.startswith("class.g41.") and "plan.g41" in ledger.index:
        from .study_sensitivity import view_name

        for r in ledger.rows("g41.results.summary"):
            if view_name(r["panel"], r["layer"], r["policy"]) == name:
                if r["feasible"] == "0":
                    raise ValueError(f"{name} infeasible with {r['conflicts']} conflicts, no tree")
                if r["panel"] == "g40":
                    raise ValueError(
                        "G41 baseline reuses " + classification(r["layer"], r["policy"])
                    )
    if not name.startswith("class.g40.") or "plan.g40" not in ledger.index:
        return
    for r in ledger.rows("g40.results.summary"):
        if classification(r["layer"], r["policy"]) == name:
            if r["feasible"] == "0":
                raise ValueError(f"{name} infeasible with {r['conflicts']} conflicts, no tree")
            if r["policy"] == "baseline":
                raise ValueError("G40 baseline reuses g37.whole." + r["layer"])


def profiles(ledger, panel):
    if panel == "g40":
        yield from ledger.rows("g40.scores.profiles")
    else:
        from .sensitivity_counts import REPLACE

        require(panel in REPLACE, "unregistered alternate panel")
        yield from (r for r in ledger.rows("g40.scores.profiles") if r["panel"] != REPLACE[panel])
        yield from (r for r in ledger.rows("g41.scores.profiles") if r["panel"] == panel)


def origins(ledger, paths):
    """Direct evidence for conflict literals. A changed block can involve another unit."""
    selected = defaultdict(set)
    for path in paths:
        for prefix in ("", "other_"):
            action = path[prefix + "action"]
            selected[path[prefix + "node"], path[prefix + "block"], action].add(path["policy"])
    if not selected:
        return []
    blocks = {r["unit"]: r["block"] for r in ledger.rows("g28.results.units")}
    proof = []
    found = set()
    (panel,) = {r.get("panel", "g40") for r in paths}
    for r in profiles(ledger, panel):
        if r["vote"] not in ("B", "C"):
            continue
        action = "in" if r["question"] == "I" else "out"
        key = r["node"], blocks[r["unit"]], action
        if key not in selected:
            continue
        applies = [
            p for p in sorted(selected[key]) if p == "all" or r["half0"] == r["vote"] == r["half1"]
        ]
        if applies:
            proof.append(dict(r, block=key[1], action=action, policies=applies))
            found.update((key, p) for p in applies)
    require(
        found == {(k, p) for k, subset in selected.items() for p in subset},
        "missing G40 direct evidence",
    )
    return proof


def branch(ledger, node, sources, view=None):
    """Never attach the extrema from a diagnostic policy to an infeasible main policy."""
    targets = {r["layer"]: r for r in ledger.rows("g40.results.targets") if r["node"] == node}
    if not targets:
        return {}
    keys = ("layer", "policy")
    bounds = {
        (r["layer"], r["policy"]): r
        for r in ledger.rows("g40.results.members")
        if r["node"] == node
    }
    margins = {
        (r["layer"], r["policy"]): r
        for r in ledger.rows("g40.results.marginals")
        if r["node"] == node
    }
    deferred = Counter((r["layer"], r["policy"]) for r in ledger.rows("g40.results.deferred"))
    conditions = []
    for r in ledger.rows("g40.results.summary"):
        k = tuple(r[c] for c in keys)
        layer, policy = k
        if layer not in targets or (view and classification(*k) != view):
            continue
        target = targets[layer]
        item = dict(
            layer=layer,
            policy=policy,
            feasible=r["feasible"] == "1",
            conflicts=int(r["conflicts"]),
            deferred=deferred[k],
        )
        if not item["feasible"]:
            item["state"] = "infeasible"
        elif target["kept"] != "1":
            item["state"] = "not_retained"
        elif target["status"] == "none":
            item["state"] = "no_baseline_extension"
        else:
            record = bounds[k]
            item["view"] = (
                "class.g37.whole." + layer if policy == "baseline" else classification(*k)
            )
            item["state"] = "unique" if record["low"] == record["high"] else "multiple"
            item["bounds"] = record
            if k in margins:
                item["marginal"] = margins[k]
        conditions.append(item)
    if not conditions:
        return {}
    result = dict(node=node, targets=list(targets.values()), conditions=conditions)
    if view is None:
        paths = [
            r for r in ledger.rows("g40.results.paths") if node in (r["node"], r["other_node"])
        ]
        if paths:
            result["paths"] = paths
            if sources:
                result["direct"] = origins(ledger, paths)
    return result


def supplement(ledger, key, result, sources):
    if "panel" in result:
        return {
            "plan.scope37audit": [
                r for r in ledger.rows("scope37.decomposition") if r["test"] == key
            ]
        }
    if "branch" in result:
        data = branch(ledger, result["branch"]["node"], sources)
    elif result.get("classification", {}).get("study") == "plan.g40" and key in ledger.decisions:
        data = branch(
            ledger, ledger.decisions[key]["node"], sources, result["classification"]["id"]
        )
    elif "group" in result:
        matched = [r for r in ledger.rows("g40.results.members") if key in (r["low"], r["high"])]
        data = {"bounds": matched} if matched else {}
    else:
        return {}
    return {"plan.g40": data} if data else {}
