"""Build G52 labeled-case tables and distinguish exact-root from projected overlap."""

from collections import defaultdict

from .placement_input import STRATEGY
from .root_domains_compare import (
    amount,
    differences,
    frequencies,
    projected_classes,
)
from .root_domains_space import Conditional
from .sensitivity_results import PANELS
from .systematics import ensure


def joined(values):
    return ",".join(sorted(values))


def record_root(g, extra, identifier, tag):
    units = sorted({u for b in extra for u in g.d.blocks[b]})
    more = {m for u in units for m in g.d.records[u]}
    return dict(
        tag,
        id=identifier,
        extra_blocks=joined(extra),
        extra_units=joined(units),
        extra_records=joined(more),
        units=362 + len(units),
        records=576 + len(more),
    )


def roots(g, active, conditions, fixed, out):
    layer = g.frame.layer
    policy = STRATEGY[layer]
    tag = dict(layer=layer, policy=policy)
    all_cases = {}
    inventory = {}
    allowed = defaultdict(list)
    for p in PANELS:
        select = dict(tag, panel=p)
        model = Conditional(g, active[p])
        previous = fixed[p, layer, policy]
        cases = {}
        for placement in model.enumerate():
            key = g.identity(placement.extra)
            ensure(key not in cases, "repeated root membership")
            cases[key] = placement
            values = record_root(g, placement.extra, key, tag)
            ensure(
                inventory.setdefault(key, values) == values,
                "different physical records under the same group",
            )
            allowed[key].append(p)
            exterior = joined("/".join(g.frame.key[i]) for i in placement.outside)
            out["cases"].append(
                dict(
                    select,
                    id=key,
                    placements=placement.total,
                    external_added=len(placement.outside),
                    outside_in=exterior,
                )
            )
            for b, owners in sorted(placement.locations.items()):
                out["owners"].append(
                    dict(
                        select,
                        id=key,
                        block=b,
                        units=joined(g.d.blocks[b]),
                        core=int(b in g.core),
                        n=len(owners),
                        owners=joined(owners),
                    )
                )
            view = placement.projected
            lost, shared, new = differences(previous, view)
            extensions = placement.extensions
            n = amount(view)
            ensure(placement.total == n * extensions, "projection multiplicity")
            out["projections"].append(
                dict(
                    select,
                    id=key,
                    placements=placement.total,
                    projected=n,
                    extensions=extensions,
                    original=amount(previous),
                    lost=lost,
                    shared=shared,
                    added=new,
                    changed=joined(b for b, v in previous.items() if view[b] != v),
                )
            )
        initial = conditions[p]
        ensure(
            cases[initial["low"]].locations == previous and initial["high"] in cases,
            "did not retain G42 projection or G41 upper endpoint",
        )
        all_cases[p] = cases
        total = sum(t.total for t in cases.values())
        out["conditions"].append(dict(initial, roots=len(cases), layouts=total))
    counts, lookup = projected_classes(all_cases)
    summary, distribution = frequencies(counts, lookup, PANELS)
    for (panel, roots, copies), number in sorted(summary.items()):
        out["fibers"].append(
            dict(
                tag,
                panel=panel,
                roots=roots,
                extensions=copies,
                projected=number,
                placements=copies * number,
            )
        )
    for panels, number in sorted(distribution.items()):
        out["support"].append(dict(tag, panels=",".join(panels), projected=number))
    for p, cases in all_cases.items():
        ensure(
            sum(m * n for (q, k, m), n in summary.items() if p == q)
            == sum(c.total for c in cases.values()),
            "full layout totals differ after regrouping by projection",
        )
    for key, info in sorted(inventory.items()):
        out["roots"].append(dict(info, panels=",".join(allowed[key]), count=len(allowed[key])))
    return all_cases, distribution
