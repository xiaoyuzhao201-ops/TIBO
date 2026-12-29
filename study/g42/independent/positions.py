"""G42. Enumerate allowed attachment points in the complete G40/G41 constraint families."""

from collections import Counter, defaultdict
from dataclasses import dataclass
from math import prod
from pathlib import Path

from study.g40.constraints.audit import baseline, requests
from study.g40.constraints.history import LAYERS, Universe, check
from study.g40.constraints.solver import admissible
from study.g41.constraints.audit import FOCUS, PANELS

HERE = Path(__file__).resolve().parent
ROOT_ID = "tbg9001cf3c9c7a34b7321b"


@dataclass(slots=True)
class Shape:
    panel: str
    layer: str
    policy: str
    conflicts: int
    suspended: int
    nodes: tuple
    parent: dict
    anchors: dict
    blocks: dict
    choices: dict
    low: dict
    high: dict
    bands: dict

    @property
    def key(self):
        return self.panel, self.layer, self.policy

    @property
    def total(self):
        return prod(map(len, self.choices.values()))

    def check_assignment(self, points):
        check(points.keys() == self.choices.keys(), "not all blocks assigned")
        chosen = {k: set() for k in self.nodes}
        for block, node in points.items():
            check(node in self.choices[block], ("unavailable position", block, node))
            while node:
                chosen[node].add(block)
                node = self.parent[node]
        for k in self.nodes:
            check(
                self.low[k] <= chosen[k] <= self.high[k]
                and admissible(self.bands[k], chosen[k]),
                ("invalid placement", k),
            )


def project(whole, panel, layer, source):
    frame = whole.frame
    hard = requests(source, layer, frame, {})["split"]
    full = frame.solve(hard)
    suspended = set().union(*full.conflicts)
    policy = "split_deferred" if layer == "working" else "split"
    check(
        bool(full.conflicts) == (policy == "split_deferred"),
        ("unexpected coverage for full policy", panel, layer),
    )
    active = hard - suspended
    off = {(FOCUS, b, "out") for b in frame.choices[FOCUS]}
    result = frame.solve(active | off)
    check(not result.conflicts, ("fixed root impossible", panel, layer))
    root = frame.targets[FOCUS]
    check(
        root.low == result.lower[FOCUS] == result.upper[FOCUS]
        and root.lo_id == ROOT_ID,
        "root scope",
    )
    nodes = []
    parent = {}
    for k in frame.order:
        p = frame.parent[k]
        if k == FOCUS or p in parent:
            parent[k] = p if k != FOCUS else None
            nodes.append(k)
    anchors = {}
    u = whole.u
    for leaf, raw in whole.tree.term.items():
        q = whole.tree.parent[leaf]
        while q is not None and q not in frame.targets:
            q = whole.tree.parent[q]
        if q in parent:
            anchors[u.unit[raw]] = q
    blocks = {b: tuple(sorted(u.blocks[b])) for b in sorted(root.low)}
    units = set(anchors).union(*blocks.values())
    check(
        len(anchors) == 301
        and len(units) == 362
        and u.identity(units) == (ROOT_ID, 576),
        "complete unit set",
    )
    # Any path to the root stops changing variables there. Its membership in
    # every higher target is already fixed by the lower solution. Incomparable
    # roots cannot use any unit from the root minimum. These assertions let
    # every local assignment extend by all original outside minima.
    for k in frame.order:
        if k not in parent:
            continue
        free = result.upper[k] - result.lower[k]
        check(
            sum(not free.isdisjoint(band) for _, band in frame.targets[k].bands) <= 1,
            ("dependent blocks", panel, layer, k),
        )
        check(result.upper[k] <= root.low, "extraneous units")
    chain = {None: frozenset()}
    for k in nodes:
        chain[k] = chain[parent[k]] | {k}
    choices = {}
    for b in blocks:
        mandatory = frozenset(k for k in nodes if b in result.lower[k])
        possible = frozenset(k for k in nodes if b in result.upper[k])
        choices[b] = tuple(k for k in nodes if mandatory <= chain[k] <= possible)
        check(
            choices[b] and mandatory == chain[choices[b][0]],
            ("missing mandatory path", b),
        )
        check(
            possible == frozenset.union(*(chain[k] for k in choices[b])),
            ("unattainable upper", b),
        )
    shape = Shape(
        panel,
        layer,
        policy,
        len(full.conflicts),
        len(suspended),
        tuple(nodes),
        parent,
        anchors,
        blocks,
        choices,
        {k: result.lower[k] for k in nodes},
        {k: result.upper[k] for k in nodes},
        {k: frame.targets[k] for k in nodes},
    )
    shape.check_assignment({b: v[0] for b, v in choices.items()})
    return shape


def shapes(study):
    u = Universe(study)
    models = {layer: baseline(u, layer)[0] for layer in LAYERS}
    for panel in PANELS:
        path = (
            study / "g40/scores/blocks.tsv.gz"
            if panel == "g40"
            else study / f"g41/scores/{panel}.blocks.tsv.gz"
        )
        for layer in LAYERS:
            yield project(models[layer], panel, layer, path)


def placement_rows(shape):
    for b, choices in shape.choices.items():
        yield (
            *shape.key,
            b,
            ",".join(shape.blocks[b]),
            len(choices),
            ",".join(choices),
        )


def labels(study, chen):
    """Read the original G29 frozen label extraction. Regroup records by unit."""
    from study.marine_inputs.inputs import load

    rows = load(study.parent, chen)
    check(len(rows) == 576 and len({r["g27"] for r in rows}) == 362, "G29 register")
    ruppia = {r["g27"] for r in rows if r["source"] == "RM"}
    check(len(ruppia) == 1, "Ruppia label")
    out = {}
    for treatment in TREATMENTS:
        field = treatment if treatment in ("marine_broad", "submerged") else "marine"
        obs = {}
        for r in rows:
            if ("direct" in treatment and r["material_direct"] != "1") or (
                "screened" in treatment and r["issue"]
            ):
                continue
            x = r["g27"]
            if r[field]:
                v = int(r[field])
                check(v in (0, 1) and obs.setdefault(x, v) == v, ("trait conflict", x))
        if treatment in ("masked", "one"):
            x = next(iter(ruppia))
            check(obs.pop(x) == 0, "Ruppia native code")
            if treatment == "one":
                obs[x] = 1
        out[treatment] = obs
    check(Counter(out["native"].values()) == {0: 109, 1: 28}, "G29 observations")
    return out


TREATMENTS = (
    "native",
    "masked",
    "one",
    "direct",
    "screened",
    "direct_screened",
    "marine_broad",
    "submerged",
)


def reduction(shape, obs):
    """Collapse choices only when every admissible placement gives the same message."""
    seen = defaultdict(set)
    unavoidable = defaultdict(set)
    for unit, k in shape.anchors.items():
        if unit in obs:
            seen[k].add(obs[unit])
            unavoidable[k].add(obs[unit])
    states = {}
    for b, options in shape.choices.items():
        states[b] = tuple(obs[x] for x in shape.blocks[b] if x in obs)
        for k in options:
            seen[k].update(states[b])
        # Every choice is at or below its deepest mandatory ancestor.
        unavoidable[options[0]].update(states[b])
    for k in reversed(shape.nodes):
        p = shape.parent[k]
        seen[p].update(seen[k])
        unavoidable[p].update(unavoidable[k])
    check(all(seen[k] >= unavoidable[k] for k in shape.nodes), "state coverage")
    # A homogeneous subtree's parent-facing result is fixed if one observation
    # is guaranteed there. If not, only its nonempty/empty status can matter.
    # Keep the actual terminals in the representatives. Never collapse the root.
    equivalent = {}
    for k in shape.nodes[1:]:
        p = shape.parent[k]
        if p in equivalent:
            equivalent[k] = equivalent[p]
        elif len(seen[k]) == 1:
            equivalent[k] = "invariant" if unavoidable[k] else k
    groups = {}
    for b, options in shape.choices.items():
        by = defaultdict(list)
        for k in options:
            code = equivalent.get(k, k) if states[b] else "unknown"
            by[code].append(k)
        groups[b] = tuple((group[0], len(group)) for group in by.values())
    return groups, states
