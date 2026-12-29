"""Read one G52 membership and optionally reconstruct a labeled layout and exterior witness."""

import argparse
import json
from hashlib import sha256

from .boundary_input import FOCUS, Design
from .boundary_logic import Framework, requirements
from .early_decisions import source
from .placement_input import STRATEGY, Space
from .root_domains import witness
from .root_domains_input import CATALOG, VERSION, check_backbone
from .root_domains_space import Frame
from .sensitivity_results import PANELS, block_source
from .systematics import ensure, rows


def fetch(table, where, catalog):
    return (
        r
        for r in rows(source(catalog, table + ".tsv.gz"))
        if all(r[k] == x for k, x in where.items())
    )


def one(table, where, catalog):
    matches = list(fetch(table, where, catalog))
    ensure(len(matches) == 1, "no unique G52 row in " + table)
    return matches[0]


def mapping(row):
    if not row["outside_in"]:
        return ()
    return tuple(tuple(k.split("/")) for k in row["outside_in"].split(","))


def layout(scope, owner_rows, proof, place):
    """Realize one placement and check its full implication graph, not only its focal subtree."""
    d = Design()
    frame = Framework(d, scope["layer"])
    g = Frame(frame)
    check_backbone(g)
    blocks = {}
    options = {}
    for row in owner_rows:
        b = row["block"]
        blocks[b] = tuple(row["units"].split(","))
        ensure(set(blocks[b]) == d.blocks[b], "incomplete G28 block")
        options[b] = tuple(sorted(row["owners"].split(","), key=lambda k: (len(g.path[k]), k)))
    geometry = Space(FOCUS, g.parent, g.anchors_at, blocks, options)
    members = geometry.check()
    ensure(d.group(members) == scope["id"], "incorrect realized membership")
    assigned = {b: values[0] for b, values in options.items()}
    if place:
        block, node = place
        ensure(block in options and node in options[block], "unavailable block position")
        assigned[block] = node
    tree = geometry.realize(assigned)
    matrix = requirements(block_source(scope["panel"]))[scope["layer"]]
    state = dict(frame.analyses(matrix, (scope["policy"],)))[scope["policy"]]
    ensure(state.feasible, "infeasible panel")
    truth = set(state.yes - g.interior)
    truth.update(frame.id[k] for k in mapping(proof))
    ensure(
        len(truth) == int(proof["external_in"]) and truth.isdisjoint(g.interior), "wrong exterior"
    )
    for k in g.parent:
        current = set(tree.descendants(k))
        claim = frame.nodes[k]
        core = d.core(k)
        ensure(core | claim.low <= current <= core | claim.high, "outside a recorded target range")
        for i in frame.indices[k]:
            _, b = frame.key[i]
            if not current.isdisjoint(d.blocks[b]):
                ensure(d.blocks[b] <= current, "partly assigned block")
                truth.add(i)
    witness(frame, state, truth)
    raw = tree.newick()
    return dict(
        positions=assigned,
        tree=raw,
        sha256=sha256(raw.encode()).hexdigest(),
        full_assignment=True,
        in_blocks=len(truth),
        units=len(members),
        records=sum(len(d.records[u]) for u in members),
        scope="focal_layout",
    )


def query(layer="strict", panel="g40", root="low", *, example=False, at=None, catalog=CATALOG):
    ensure(layer in STRATEGY and panel in PANELS, "unknown layer or panel")
    tag = dict(layer=layer, policy=STRATEGY[layer])
    condition = one("conditions", dict(tag, panel=panel), catalog)
    key = condition[root] if root in ("low", "high") else root
    group = one("roots", dict(tag, id=key), catalog)
    result = dict(
        version=VERSION,
        condition=condition,
        root=group,
        applicable=panel in group["panels"].split(","),
    )
    if not result["applicable"]:
        ensure(not (example or at), "no layout for a root excluded by this panel")
        return result
    scope = dict(tag, panel=panel, id=key)
    result["case"] = one("cases", scope, catalog)
    result["projection"] = one("projections", scope, catalog)
    proof = one("exterior", dict(tag, panels=panel), catalog)
    result["common_exterior"] = proof
    owners = list(fetch("owners", scope, catalog))
    result["blocks"] = owners
    if example or at:
        result["example"] = layout(scope, owners, proof, at)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--panel", choices=PANELS, default="g40")
    parser.add_argument("--layer", choices=tuple(STRATEGY), default="strict")
    parser.add_argument(
        "--root", default="low", help="low, high or a complete tbg member identifier"
    )
    parser.add_argument(
        "--example", action="store_true", help="construct and verify one whole-layer witness"
    )
    parser.add_argument(
        "--at", nargs=2, metavar=("BLOCK", "NODE"), help="request this position in the witness"
    )
    args = parser.parse_args()
    try:
        answer = query(args.layer, args.panel, args.root, example=args.example, at=args.at)
    except (ValueError, OSError, KeyError) as error:
        parser.error(str(error))
    print(json.dumps(answer, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
