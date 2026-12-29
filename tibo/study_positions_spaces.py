"""Compute the projection of common assignments, independently of trait readouts."""

from collections import defaultdict
from fractions import Fraction
from itertools import combinations
from math import prod

from .boundary_input import FOCUS, Design
from .boundary_logic import Framework
from .boundary_results import FIELDS
from .habitat_trees import induce
from .histories import Slice
from .placement_input import STRATEGY, VERSION, conditioned
from .sensitivity_results import PANELS
from .study_followup_decisions import agrees, index
from .study_positions_extension import grafts
from .study_sensitivity_grades import requirements
from .study_sensitivity_joint import satisfy
from .study_sensitivity_replay import restored
from .systematics.tree import Index
from .validate import loads, require


def slices(files):
    """Only specimen identifiers are used in this structural replay."""
    branches = defaultdict(list)
    for r in files.read("g29.trees.nodes"):
        if r["view"] in ("g28_working", "g28_strict"):
            branches[r["view"]].append(r)
    old = {}
    for r in files.read("g29.trees.views"):
        key = r["view"]
        if key in branches:
            old[key.removeprefix("g28_")] = Slice(branches[key], r)
    a, b = old["working"], old["strict"]
    require(
        a.records == b.records
        and a.coding == b.coding
        and len(a.units) == 576
        and len(a.records) == 362,
        "G29 comparison requires the same 362 units",
    )
    return old


def controls(files, old):
    """Regenerate the induced control trees from G40 and the G41 differences."""
    fields = FIELDS["trees"].split()
    branches = index(files, "g42.positions.unique", "view", "id")
    views = index(files, "g42.positions.views", "view")
    for p, (layer, rule), table in restored(files, "trees"):
        if rule != STRATEGY[layer]:
            continue
        view = p + "." + layer + ".unique"
        original = old[layer]
        tree = Index(dict(zip(fields, row, strict=True)) for row in table.values())
        rows, facts = induce(view, tree, original.records, original.coding, rule, False, "unique")
        agrees(views.pop(view), **facts)
        check = Slice(rows, facts)
        require(
            check.records == original.records and check.coding == original.coding,
            "G42 control term mismatch",
        )
        for r in rows:
            agrees(branches.pop((view, r["id"])), **r)
    require(not branches and not views, "unmatched G42 unique-only control")


def inventories(files):
    """Reconcile two independently stored encodings of the same projected domain."""
    keys = ("panel", "layer", "policy")
    names = {
        "cases": ("summary", ""),
        "backbone": ("targets", "node"),
        "anchors": ("anchors", "unit"),
        "domains": ("blocks", "block"),
    }
    pairs = {}
    for old, (alt, suffix) in names.items():
        fields = (*keys, suffix) if suffix else keys
        pairs[old] = (
            index(files, "g42.positions." + old, *fields),
            index(files, "g42.structure." + alt, *fields),
        )
    return pairs


def check_case(frame, case, space, tag, tables, clashes, deferred):
    info, second = tables["cases"]
    agrees(
        info.pop(tag),
        conflicts=clashes,
        deferred=deferred,
        groups=len(space.parent),
        anchors=len(space.anchors),
        blocks=len(space.blocks),
        moving=sum(len(v) > 1 for v in space.options.values()),
        placements=space.count,
    )
    agrees(
        second.pop(tag),
        full_conflicts=clashes,
        suspended=deferred,
        targets=len(space.parent),
        anchors=len(space.anchors),
        blocks=len(space.blocks),
        placements=space.count,
    )
    for node, parent in space.parent.items():
        primary, other = tables["backbone"]
        agrees(primary.pop((*tag, node)), parent=parent)
        agrees(other.pop((*tag, node)), parent=parent, target=frame.nodes[node].target)
    for key, parent in space.anchors.items():
        for archive in tables["anchors"]:
            agrees(archive.pop((*tag, key)), parent=parent)
    for b, domain in space.options.items():
        a, bis = tables["domains"]
        data = dict(units=",".join(space.blocks[b]), n=len(domain))
        agrees(a.pop((*tag, b)), top=domain[0], owners=",".join(domain), **data)
        alternate = bis.pop((*tag, b))
        agrees(alternate, **data)
        require(
            sorted(alternate["locations"].split(",")) == sorted(domain), "independent G42 positions"
        )
    require(case.feasible, "G42 selected an infeasible policy")


def pools(files, frame, old, tables):
    layer = frame.layer
    rule = STRATEGY[layer]
    summary = index(files, "g41.results.summary", "panel", "layer", "policy")
    spaces = {}
    selected = {}
    for panel in PANELS:
        matrix = requirements(files, panel)[layer]
        ans = dict(frame.analyses(matrix, ("split", "split_deferred")))
        for policy, state in ans.items():
            agrees(
                summary[panel, layer, policy],
                feasible=int(state.feasible),
                requests=len(state.requirements),
                conflicts=len(state.conflicts),
            )
        require(
            ans["split"].feasible == (rule == "split"),
            "predeclared treatment cannot be inferred from feasibility",
        )
        base = ans[rule]
        space = conditioned(frame, base, old)
        check_case(
            frame,
            base,
            space,
            (panel, layer, rule),
            tables,
            len(ans["split"].conflicts),
            len(base.deferred),
        )
        if spaces:
            first = spaces["g40"]
            require(
                (first.parent, first.anchors, first.blocks)
                == (space.parent, space.anchors, space.blocks),
                "different backbones, fixed anchors or block units",
            )
        selected[panel] = base.requirements
        spaces[panel] = space
    return spaces, selected


def options(space):
    return {b: set(values) for b, values in space.options.items()}


def intersect(selected, domains):
    return {k: set.intersection(*(domains[p][k] for p in selected)) for k in domains["g40"]}


def ordered(spaces, domains):
    """Only strictly nested boxes permit direct subtraction of aggregate spectra."""
    chain = []
    for p in sorted(spaces, key=lambda k: spaces[k].count):
        if chain and domains[chain[-1][0]] == domains[p]:
            chain[-1].append(p)
            continue
        if chain:
            earlier = chain[-1][0]
            require(
                all(domains[earlier][b] <= v for b, v in domains[p].items())
                and spaces[earlier].count < spaces[p].count,
                "non-nested domains cannot be differenced by their aggregate counts",
            )
        chain.append([p])
    return chain


def project(files, frame, old, spaces, selected, out):
    """Re-solve each subset from active requirements before fixing the G29 projection."""
    layer = frame.layer
    rule = STRATEGY[layer]
    tag = dict(layer=layer, policy=rule)
    domains = {p: options(s) for p, s in spaces.items()}
    chain = ordered(spaces, domains)
    target = intersect(PANELS, domains)
    agreement = prod(map(len, target.values()))
    previous = index(files, "g41.subsets", "layer", "policy", "mask")
    recorded = index(files, "g41.joint", "layer", "policy")[layer, rule]
    positive = {
        frame.id[r["node"], r["block"]]
        for r in files.read("g41.positive")
        if (r["layer"], r["policy"]) == (layer, rule)
    }
    for mask in range(1, 1 << len(PANELS)):
        panels = [p for bit, p in enumerate(PANELS) if mask & (1 << bit)]
        active = frozenset.union(*(selected[p] for p in panels))
        common = frame.closure.solve(active)
        ref = previous[layer, rule, str(mask)]
        require(common.feasible, "common profile infeasible before fixing sample")
        agrees(
            ref,
            panels=",".join(panels),
            requests=len(active),
            forced=len(common.yes) + len(common.no),
        )
        actual = conditioned(frame, common, old)
        require(
            options(actual) == intersect(panels, domains),
            "local intersection does not lift to the whole tree",
        )
        (members,) = [same for same in chain if domains[same[0]] == options(actual)]
        out["subsets"].append(
            dict(
                tag,
                mask=mask,
                panels=ref["panels"],
                requests=ref["requests"],
                forced=ref["forced"],
                all_requests=ref["all_requests"],
                all_variables=ref["all_variables"],
                all_unique=ref["all_unique"],
                matches=",".join(members),
                placements=actual.count,
                all_positions=int(options(actual) == target),
            )
        )
        if len(panels) == len(PANELS):
            agrees(
                recorded, requests=len(active), in_blocks=len(common.yes), out_blocks=len(common.no)
            )
            require(
                common.yes == positive and actual.count == agreement, "wrong p4 common assignment"
            )
            off = {(i, "out") for i in frame.indices[FOCUS]}
            fixed = frame.closure.solve(active | off)
            require(fixed.feasible, "no solution at the G29 root")
            for p in PANELS:
                satisfy(frame, fixed.yes, selected[p] | off)
            grafts(files, frame, tag, actual, common, fixed, out)
            out["joint"].append(
                dict(
                    tag,
                    panels=len(panels),
                    active=len(active),
                    off=len(off),
                    fixed_in=len(fixed.yes),
                    fixed_out=len(fixed.no),
                    blocks=len(target),
                    moving=sum(len(v) > 1 for v in target.values()),
                    distinct=len(chain),
                    placements=agreement,
                    base=spaces["g40"].count,
                    base_fraction=str(Fraction(agreement, spaces["g40"].count)),
                    matches=",".join(members),
                )
            )
            for b, seq in sorted(actual.options.items()):
                out["owners"].append(
                    dict(
                        tag,
                        block=b,
                        units=",".join(actual.blocks[b]),
                        joint=",".join(seq),
                        **{p: ",".join(spaces[p].options[b]) for p in PANELS},
                    )
                )
    for x, y in combinations(PANELS, 2):
        n = prod(map(len, intersect((x, y), domains).values()))
        a, b = spaces[x].count - n, spaces[y].count - n
        relation = "same" if not a and not b else "first_narrower" if not a else "second_narrower"
        out["pairs"].append(
            dict(
                tag,
                first=x,
                second=y,
                intersection=n,
                first_only=a,
                second_only=b,
                relation=relation,
            )
        )
    regions(spaces, domains, chain, tag, out)


def regions(spaces, domains, chain, tag, out):
    """Cut a nested chain into disjoint layers and split by blocks newly available."""
    prev = None
    for level, same in enumerate(chain):
        p = same[0]
        larger = domains[p]
        smaller = domains[prev] if prev else {}
        changes = {k: sorted(v - smaller[k]) for k, v in larger.items() if prev and v - smaller[k]}
        changes = dict(sorted(changes.items()))
        count = spaces[p].count - (spaces[prev].count if prev else 0)
        out["regions"].append(
            dict(
                tag,
                level=level,
                outer=p,
                inner=prev or "",
                same=",".join(same),
                possible_in=",".join(k for k in PANELS if any(k in x for x in chain[level:])),
                placements=count,
                outer_total=spaces[p].count,
                new_positions=",".join(
                    b + "/" + n for b, values in changes.items() for n in values
                ),
            )
        )
        total = 0
        for mask in range(int(bool(prev)), 1 << len(changes)):
            chosen = {b for j, b in enumerate(changes) if mask & (1 << j)}
            n = prod(
                len(changes[b]) if b in chosen else len(smaller[b] if prev else larger[b])
                for b in larger
            )
            total += n
            out["patterns"].append(
                dict(tag, level=level, mask=mask, new_blocks=",".join(sorted(chosen)), placements=n)
            )
        require(total == count, "incomplete disjoint position decomposition")
        prev = p


def calculate(files, out):
    old = slices(files)
    controls(files, old)
    archives = inventories(files)
    summary = loads(files.load("g42.positions.summary").decode())
    sizes = {k: len(t[0]) for k, t in archives.items()}
    for k in ("unique", "views"):
        sizes[k] = sum(1 for _ in files.read("g42.positions." + k))
    require(summary == dict(version=VERSION, root=FOCUS, counts=sizes), "G42 position dimensions")
    design = Design(read=files.read)
    result = {}
    for layer, rule in STRATEGY.items():
        frame = Framework(design, layer)
        spaces, selected = pools(files, frame, old[layer], archives)
        project(files, frame, old[layer], spaces, selected, out)
        result.update({(p, layer, rule): space for p, space in spaces.items()})
        del frame, selected
    require(not any(t for v in archives.values() for t in v), "unmatched G42 archived positions")
    return result
