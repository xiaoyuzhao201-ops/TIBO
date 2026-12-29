"""G43–G45 lookups through a checked TEL release, without opening local trait tables."""

from .branch_masks import Cube, at
from .character import RATES, ROOTS
from .placement_input import STRATEGY
from .placement_results import TREATMENTS
from .sensitivity_results import PANELS
from .validate import require


def attach(ledger, name, data, sources):
    data["study"] = name
    if sources:
        data["sources"] = ledger.citation_chain(ledger.index[name])
    return data


def supplement(ledger, key, result):
    node = result.get("branch", {}).get("node")
    unit = result.get("registration", {}).get("scoped", {}).get("unit")
    group = result.get("group")
    if not any((node, unit, group)):
        return {}
    out = {}
    units = [r for r in ledger.rows("g43.results.units") if r["node"] == node or r["unit"] == unit]
    if units:
        affected = {(r["node"], r["block"]) for r in units}
        out["plan.g43"] = dict(
            units=units,
            blocks=[
                r for r in ledger.rows("g43.results.blocks") if (r["node"], r["block"]) in affected
            ],
            selected_working_conflicts=True,
        )
    direct = [
        r for r in ledger.rows("g44.results.sources") if r["node"] == node or r["unit"] == unit
    ]
    affected = {r["block"] for r in direct}
    pairs = [
        r
        for r in ledger.rows("g44.results.edges")
        if node in (r["node"], r["other_node"])
        or affected.intersection((r["block"], r["other_block"]))
    ]
    if direct or pairs:
        out["plan.g44"] = dict(sources=direct, conflicts=pairs)
    tips = [r for r in ledger.rows("g45.support.profiles") if r["unit"] == unit]
    links = {(r["node"], r["block"]) for r in tips}
    branches = [
        r for r in ledger.rows("g45.results.branches") if r["node"] == node or r["group"] == group
    ]
    proofs = [
        r
        for r in ledger.rows("g45.support.proofs")
        if node in (r["node"], r["source_node"])
        or (r["source_node"], r["source_block"]) in links
        or any(b["node"] == r["node"] for b in branches)
    ]
    if branches or tips or proofs:
        out["plan.g45"] = dict(branches=branches, profiles=tips, proofs=proofs)
    return out


def choice(ledger, panel, layer, plan, sources=False):
    require(
        "plan.g44" in ledger.index and panel in PANELS and layer in STRATEGY,
        "unknown G44 treatment",
    )
    require(type(plan) is int and plan >= 0, "supply a nonnegative G44 plan number")
    item = ledger.row("g44.results.plans", (panel, layer, str(plan)))["row"]
    summary = ledger.row("g44.results.split", (panel, layer, item["dropped"]))["row"]
    counts = ledger.row("g44.results.cases", (panel, layer, "split"))["row"]
    domain = ledger.row("g44.results.local", (panel, layer, "split", "maximal", item["domain"]))[
        "row"
    ]
    positions = [
        r
        for r in ledger.rows("g44.results.locations")
        if (r["panel"], r["layer"], r["scope"], r["domain"])
        == (panel, layer, "split", item["domain"])
    ]
    require(len(positions) == 48, "missing local position data")
    dropped = set(filter(None, item["dropped"].split(",")))
    edges = []
    for r in ledger.rows("g44.results.edges"):
        if (r["panel"], r["layer"], r["scope"]) != (panel, layer, "split"):
            continue
        a, b = ("/".join(r[p + k] for k in ("node", "block", "action")) for p in ("", "other_"))
        require(a in dropped or b in dropped, "retained conflict in G44 plan")
        edges.append(dict(r, first_dropped=a in dropped, second_dropped=b in dropped))
    data = dict(
        panel=panel,
        layer=layer,
        scope="split",
        plan=plan,
        original_feasible=not edges,
        maximum=summary["maximum"] == "1",
        summary=summary,
        original=counts,
        conflicts=edges,
        domain=item["domain"],
        fixed_units=362,
        placements=domain["positions"],
        shared_domain_plans=domain["plans"],
        changed=[r for r in positions if r["locations"] != r["deferred_locations"]],
    )
    return attach(ledger, "plan.g44", data, sources)


def subset(ledger, layer, treatment, mask, root="0", cost="1:1", sources=False):
    require(
        "plan.g45" in ledger.index
        and layer in STRATEGY
        and treatment in TREATMENTS
        and root in ROOTS
        and cost in RATES,
        "unknown G45 model",
    )
    labels = [r for r in ledger.rows("g45.results.branches") if r["layer"] == layer]
    cube = Cube(len(labels))
    require(type(mask) is int and 0 <= mask < cube.size, "G45 contraction mask out of range")
    params = (layer, treatment, root, cost)

    def rows(key):
        return (
            r
            for r in ledger.rows("g45.results." + key)
            if tuple(r[k] for k in ("layer", "treatment", "root", "cost")) == params
        )

    groups = {
        (
            int(r["score"]),
            tuple(tuple(map(int, x.split(","))) for x in r["optima"].split("|")),
        ): int(r["masks"], 16)
        for r in rows("classes")
    }
    cube.validate(groups)
    score, vectors = at(groups, mask)
    certs = list(rows("certificates"))
    require(len(certs) == 6, "missing G45 certificates")
    selected = [r for r in labels if mask & (1 << int(r["bit"]))]
    proof = [
        r
        for r in ledger.rows("g45.support.proofs")
        if r["layer"] == layer and mask & (1 << int(r["bit"]))
    ]
    matches = [
        r["panel"]
        for r in ledger.rows("g45.results.panels")
        if r["layer"] == layer and int(r["mask"]) == mask
    ]
    data = dict(
        layer=layer,
        policy=STRATEGY[layer],
        fixed_units=362,
        treatment=treatment,
        root=root,
        cost=cost,
        mask=mask,
        full=cube.last,
        selected=selected,
        matching_panels=matches,
        score=score,
        optima=vectors,
        certificates_against_full=certs,
        trait_rescored=False,
        branch_proofs=proof,
    )
    return attach(ledger, "plan.g45", data, sources)
