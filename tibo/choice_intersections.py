"""G56. Can all six panels keep a maximal set of their own split demands together?"""

import argparse
from collections import Counter, defaultdict
from pathlib import Path

from .benchmark import deliver
from .boundary_input import LAYERS, Design
from .choice_intersections_count import combinations_table
from .choice_intersections_domains import exact_domains, prior_spaces, summarize
from .choice_intersections_input import RESULTS, VERSION, Plans, describe
from .choice_intersections_members import before, evaluate
from .choice_intersections_patterns import analyze, delta_profiles
from .choice_intersections_seven import seven
from .choice_intersections_sources import trace
from .choice_intersections_whole import extra
from .root_domains_compare import amount
from .root_domains_input import check_backbone
from .root_domains_space import Frame
from .sensitivity_results import PANELS
from .systematics import dump, ensure, tsv

PLAIN = {
    "subsets",
    "joint",
    "prior",
    "roots",
    "domains",
    "edges",
    "vertices",
    "whole",
    "whole_hist",
    "whole_coverage",
    "seven",
    "seven_roots",
    "seven_domains",
    "seven_overlap",
    "seven_additional",
    "additional_blocks",
    "additional_subsets",
}


def graph(plans, out):
    frame = plans.frame
    for (a, b), (kind, x, y) in sorted(plans.graph.items()):
        first = plans.origins(a)
        second = plans.origins(b)

        def chain(start, end):
            return ",".join("/".join(frame.key[j]) for j in frame.closure.path(start[0], end))

        out["edges"].append(
            dict(
                layer=frame.layer,
                first=describe(frame, a),
                second=describe(frame, b),
                panels_a=first,
                panels_b=second,
                nested=int(
                    set(first.split(",")) <= set(second.split(","))
                    or set(second.split(",")) <= set(first.split(","))
                ),
                kind=kind,
                path_a=chain(a, x),
                path_b=chain(b, y),
            )
        )


def options(plans, out):
    layer = plans.frame.layer
    joint = combinations_table(plans, out)
    graph(plans, out)
    analyze(plans, out)
    prior = before(plans, out)
    geom = Frame(plans.frame)
    check_backbone(geom)
    original = prior_spaces(geom, plans)
    root = geom.identity(())
    domains = []
    pooled = []
    state = joint.state(PANELS)
    for selected in joint.tuples(state):
        tag = dict(layer=layer, plans=",".join(str(r.plan) for r in selected))
        answer, item = evaluate(plans, selected, prior, tag, out)
        spaces = exact_domains(geom, plans, answer, selected, original)
        item.update(roots=len(spaces), placements=amount(spaces[root]))
        domains.append((item, spaces))
        pooled.append((item, selected))
        out["joint"].append(item)
    ensure(len(domains) == joint.count(state), "lost joint plan")
    summarize(geom, original, domains, out)
    delta_profiles(layer, out)
    data = extra(plans, pooled, out)
    seven(plans, geom, original, pooled, data, out)


def compute():
    design = Design()
    out = defaultdict(list)
    for layer in LAYERS:
        options(Plans(design, layer), out)
    trace(design, out)
    info = dict(
        version=VERSION,
        panels=PANELS,
        rows={k: len(v) for k, v in out.items()},
        six=[r for r in out["subsets"] if r["mask"] == (1 << len(PANELS)) - 1],
        joint=dict(Counter(r["layer"] for r in out["joint"])),
        roots=out["roots"],
    )
    tables = {
        name + ".tsv" if name in PLAIN else name: tsv(data) if name in PLAIN else data
        for name, data in out.items()
        if data
    }
    return tables | {"summary.json": dump(info)}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--out", type=Path, help="create a new directory, otherwise verify the stored tables"
    )
    args = p.parse_args()
    print(deliver(args.out or RESULTS, compute(), verify=args.out is None))


if __name__ == "__main__":
    main()
