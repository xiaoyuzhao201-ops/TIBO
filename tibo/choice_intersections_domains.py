"""G56. Keep focal position counts separate from counts of full-graph agreements."""

from collections import Counter, defaultdict
from fractions import Fraction

from .early_decisions import source
from .root_domains_compare import amount, overlap, support
from .root_domains_input import CATALOG
from .root_domains_space import Conditional
from .sensitivity_results import PANELS
from .systematics import ensure, rows


def prior_spaces(geom, plans):
    model = Conditional(geom, plans.base)
    domains = {geom.identity(x.extra): x.locations for x in model.enumerate()}
    prior = {
        r["id"]: int(r["placements"])
        for r in rows(source(CATALOG, "intersection.tsv.gz"))
        if r["layer"] == plans.frame.layer and r["panels"] == ",".join(PANELS)
    }
    ensure({k: amount(d) for k, d in domains.items()} == prior, "G52 common roots")
    return domains


def exact_domains(geom, plans, state, chosen, original):
    model = Conditional(geom, state)
    base = geom.identity(())
    allowed = overlap([plans.locations[x.domain] for x in chosen])
    all_roots = {geom.identity(x.extra): x.locations for x in model.enumerate()}
    ensure(len(all_roots) == model.ways and all_roots[base] == allowed, "local/full intersection")
    for key, locs in all_roots.items():
        prior = original[key]
        ensure(
            prior.keys() == locs.keys() and all(locs[b] <= prior[b] for b in locs),
            "unexpected position outside the prior space",
        )
    return all_roots


def summarize(geom, original, domains, out):
    """Group exactly equal products and count their union with overlap retained."""
    layer = geom.frame.layer
    for key, prior in sorted(original.items()):
        tag = dict(layer=layer, id=key, core=int(key == geom.identity(())))
        group = defaultdict(list)
        maximum = Counter()
        for item, result in domains:
            if key in result:
                member = tuple(sorted(result[key].items()))
                group[member].append(item["plans"])
                maximum[member] += item["maximum"]
        products = [dict(v) for v in group]
        hits = support(products) if products else {}
        all_positions = sum(hits.values())
        ensure(all_positions <= amount(prior), "joint positions larger than prior")
        out["roots"].append(
            dict(
                tag,
                tuples=sum(map(len, group.values())),
                domains=len(group),
                prior=amount(prior),
                placements=all_positions,
                lost=amount(prior) - all_positions,
                fraction=str(Fraction(all_positions, amount(prior))),
                overlap=sum(n for mask, n in hits.items() if mask.bit_count() > 1),
            )
        )
        for j, (member, plans) in enumerate(group.items()):
            d = dict(member)
            label = dict(tag, domain=j)
            out["domains"].append(
                dict(
                    label,
                    tuples=len(plans),
                    maximum=maximum[member],
                    placements=amount(d),
                    choices="|".join(plans),
                )
            )
            for b, owners in member:
                out["positions"].append(
                    dict(
                        label,
                        block=b,
                        units=",".join(sorted(geom.d.blocks[b])),
                        n=len(owners),
                        owners=",".join(sorted(owners)),
                        prior=len(prior[b]),
                        lost=",".join(sorted(prior[b] - owners)),
                    )
                )
