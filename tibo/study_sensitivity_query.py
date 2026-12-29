"""Trace G41 conditions to base rows or explicit edits and isolate post hoc comparisons."""

from collections import Counter, defaultdict

from .boundary_results import FIELDS
from .sensitivity_read import apply_delta
from .sensitivity_results import DIFF, PANELS, STRATEGIES
from .study_constraints import classification
from .study_sensitivity import view_name


def resolve(ledger, node, name):
    """Recover a single node for every panel, keyed by the original layer and policy."""
    fields = FIELDS[name].split()
    base = [
        tuple(r[k] for k in fields)
        for r in ledger.rows("g40.results." + name)
        if r["node"] == node and r["policy"] in STRATEGIES
    ]
    edits = defaultdict(list)
    for r in ledger.rows("g41.results." + name):
        if r["node"] == node:
            edits[r["panel"]].append((r["operation"], tuple(r[k] for k in fields)))
    by_scope = {}
    for p in PANELS:
        table = apply_delta(base, edits[p], DIFF[name])
        for (layer, rule, _), row in table.items():
            by_scope[p, layer, rule] = dict(zip(fields, row, strict=True))
    return by_scope


def branch(ledger, node, view=None):
    targets = {r["layer"]: r for r in ledger.rows("g40.results.targets") if r["node"] == node}
    if not targets:
        return {}
    bounds = resolve(ledger, node, "members")
    margins = resolve(ledger, node, "marginals")
    keys = ("panel", "layer", "policy")
    deferred = Counter(tuple(r[k] for k in keys) for r in ledger.rows("g41.results.deferred"))
    conditions = []
    for r in ledger.rows("g41.results.summary"):
        scope = tuple(r[k] for k in keys)
        panel, layer, policy = scope
        name = classification(layer, policy) if panel == "g40" else view_name(*scope)
        if layer not in targets or (view and name != view):
            continue
        target = targets[layer]
        item = dict(
            panel=panel,
            layer=layer,
            policy=policy,
            feasible=r["feasible"] == "1",
            conflicts=int(r["conflicts"]),
            deferred=deferred[scope],
        )
        if not item["feasible"]:
            item["state"] = "infeasible"
        elif target["kept"] != "1":
            item["state"] = "not_retained"
        elif target["status"] == "none":
            item["state"] = "no_baseline_extension"
        else:
            row = bounds[scope]
            item.update(
                view=name, state="unique" if row["low"] == row["high"] else "multiple", bounds=row
            )
            if scope in margins:
                item["marginal"] = margins[scope]
        conditions.append(item)
    if not conditions:
        return {}
    result = dict(node=node, conditions=conditions)
    if view is None:
        paths = [
            r for r in ledger.rows("g41.results.paths") if node in (r["node"], r["other_node"])
        ]
        if paths:
            result["paths"] = paths
    return result


def supplement(ledger, key, result):
    extra = {}
    if "branch" in result:
        node = result["branch"]["node"]
        data = branch(ledger, node)
        if data:
            extra["plan.g41"] = data
        history = [r for r in ledger.rows("g41.history") if r["node"] == node]
        bounds = [r for r in ledger.rows("g41.bounds") if r["node"] == node]
        residual = [r for r in ledger.rows("g41.residual") if r["node"] == node]
    elif result.get("classification", {}).get("study") == "plan.g41" and key in ledger.decisions:
        data = branch(ledger, ledger.decisions[key]["node"], result["classification"]["id"])
        return {"plan.g41": data} if data else {}
    elif "group" in result:
        activation = [r for r in ledger.rows("g41.views") if r["id"] == key]
        if activation:
            extra["plan.g41"] = dict(activation=activation)
        history = [r for r in ledger.rows("g41.history") if r["id"] == key]
        bounds = [r for r in ledger.rows("g41.bounds") if key in (r["low"], r["high"])]
        residual = [
            r
            for r in ledger.rows("g41.residual")
            if key in (r["subset_low"], r["subset_high"], r["joint_low"], r["joint_high"])
        ]
    else:
        return {}
    if history:
        extra["plan.g41history"] = history
    if bounds or residual:
        extra["plan.g41joint"] = dict(bounds=bounds, residual=residual)
    return extra
