"""G52. Read the frozen G40/G41 requirements and compare fixed-sample boundaries."""

from collections import Counter, defaultdict
from hashlib import sha256

from .boundary_input import FOCUS, STUDY
from .boundary_logic import Framework, requirements
from .early_decisions import source
from .placement_input import INPUT as G42
from .placement_input import STRATEGY
from .sensitivity_results import PANELS, RESULTS, block_source
from .systematics import ensure, rows

VERSION = "g20261227.52"
HOME = STUDY / "g52"
CATALOG = HOME / "results"
REFERENCE = STUDY / "g41/constraints/results"


def check_backbone(geometry):
    """Compare every target and fixed owner, and rule out unary nodes on deleting any extras."""
    layer = geometry.frame.layer
    for table, field, expected in (
        ("backbone", "node", geometry.parent),
        ("anchors", "unit", geometry.anchors_at),
    ):
        actual = defaultdict(dict)
        for r in rows(source(G42, table + ".tsv.gz")):
            if r["layer"] == layer:
                group = actual[r["panel"]]
                ensure(
                    r[field] not in group and r["policy"] == STRATEGY[layer],
                    "unexpected G42 backbone key",
                )
                group[r[field]] = r["parent"]
        ensure(
            set(actual) == set(PANELS) and all(v == expected for v in actual.values()),
            "G42 anchor geometry",
        )
    degree = Counter(geometry.parent.values()) + Counter(geometry.anchors_at.values())
    ensure(
        all(degree[k] >= 2 for k in geometry.parent),
        "removing optional leaves may suppress a target",
    )
    records = {r for u in geometry.units(()) for r in geometry.d.records[u]}
    ensure(
        len(records) == 576 and geometry.d.group(geometry.units(())) == "tbg9001cf3c9c7a34b7321b",
        "changed G29 core records",
    )


def expected():
    table = {
        tuple(r[k] for k in ("panel", "layer", "policy")): r
        for r in rows(source(RESULTS, "summary.tsv"))
    }
    focus = REFERENCE / "focus.tsv"
    (proof,) = (r for r in rows(REFERENCE / "manifest.tsv") if r["file"] == focus.name)
    ensure(sha256(focus.read_bytes()).hexdigest() == proof["sha256"], "G41 focus ledger changed")
    limits = {tuple(r[k] for k in ("panel", "layer", "policy")): r for r in rows(focus)}
    fixed = defaultdict(dict)
    for r in rows(source(G42, "domains.tsv.gz")):
        fixed[r["panel"], r["layer"], r["policy"]][r["block"]] = frozenset(r["owners"].split(","))
    return table, limits, fixed


def selected(design, layer, old, limits):
    frame = Framework(design, layer)
    policy = STRATEGY[layer]
    active = {}
    conditions = {}
    for panel in PANELS:
        key = panel, layer, policy
        matrix = requirements(block_source(panel))[layer]
        answers = dict(frame.analyses(matrix, ("split", "split_deferred")))
        primary = answers["split"]
        ensure(primary.feasible == (policy == "split"), "unexpected primary feasibility")
        for name, item in answers.items():
            r = old[panel, layer, name]
            ensure(
                (int(r["feasible"]), int(r["requests"]), int(r["conflicts"]))
                == (item.feasible, len(item.requirements), len(item.conflicts)),
                "G41 layer mismatch",
            )
        base = answers[policy]
        active[panel] = base
        lo, hi, n = frame.bounds(FOCUS, base)
        ref = limits[key]
        core = design.core(FOCUS)
        ensure(
            ref["original_362"] == "1"
            and ref["low"] == design.group(core | lo)
            and ref["high"] == design.group(core | hi)
            and int(ref["ways"]) == n,
            "G41 root mismatch",
        )
        conditions[panel] = dict(
            layer=layer,
            policy=policy,
            panel=panel,
            full_feasible=int(primary.feasible),
            conflicts=len(primary.conflicts),
            deferred=len(base.deferred),
            requests=len(base.requirements),
            low=ref["low"],
            high=ref["high"],
            ways=n,
        )
    return frame, active, conditions
