"""Read the fixed-362 placement models. Keep joint differences apart from single treatments."""

from .boundary_input import FOCUS
from .character import RATES, ROOTS
from .placement_input import STRATEGY
from .placement_results import TREATMENTS
from .sensitivity_results import PANELS
from .validate import require


def query(ledger, panel, layer, treatment, root, cost, sources):
    require("plan.g42" in ledger.index, "this release does not contain G42")
    require(
        layer in STRATEGY and treatment in TREATMENTS and root in ROOTS and cost in RATES,
        "unknown G42 layer, treatment, root, or cost",
    )
    policy = STRATEGY[layer]
    scope = (layer, policy)
    params = (treatment, root, cost)
    result = dict(
        layer=layer,
        policy=policy,
        full_split_feasible=policy == "split",
        treatment=treatment,
        root=root,
        cost=cost,
        units=362,
        records=576,
        trait_rescored=False,
    )

    def row(name, keys):
        return ledger.row("g42." + name, keys)["row"]

    def cells(key, **kwargs):
        criteria = dict(
            layer=layer, policy=policy, treatment=treatment, root=root, cost=cost, **kwargs
        )
        return [r for r in ledger.rows("g42." + key) if all(r[k] == v for k, v in criteria.items())]

    if panel in PANELS:
        key = (panel, *scope)
        plan = "plan.g42"
        result.update(
            study=plan,
            panel=panel,
            case=row("positions.cases", key),
            coverage=row("results.coverage", (*key, treatment)),
            controls=row("results.controls", (*key, *params)),
            limits=row("results.limits", (*key, *params)),
            spectrum=cells("results.spectrum", panel=panel),
        )
    else:
        require(
            panel == "common" or panel.startswith("region-"), "use a G42 panel, common, or region-N"
        )
        level = "0" if panel == "common" else panel.removeprefix("region-")
        plan = "plan.g42joint"
        result.update(
            study=plan,
            region=row("regions", (*scope, level)),
            joint=row("joint", scope),
            limits=row("comparison", (*scope, level, *params)),
            spectrum=cells("distribution", level=level),
        )
    require(
        len(result["spectrum"]) == int(result["limits"]["classes"]), "missing placement classes"
    )
    if sources:
        result["sources"] = ledger.citation_chain(ledger.index[plan])
    return result


def supplement(ledger, key, result):
    extra = {}
    if result.get("branch", {}).get("node") == FOCUS:
        extra["plan.g42"] = {"positions": list(ledger.rows("g42.positions.cases"))}
        extra["plan.g42joint"] = {
            "joint": list(ledger.rows("g42.joint")),
            "structural_extension": list(ledger.rows("g42.extension")),
        }
    elif "group" in result or "registration" in result:
        unit = result.get("registration", {}).get("scoped", {}).get("unit")
        matched = [
            r
            for r in ledger.rows("g42.extension")
            if key in (r["low"], r["high"]) or unit == r["unit"]
        ]
        if matched:
            extra["plan.g42joint"] = {"structural_extension": matched}
    return extra
