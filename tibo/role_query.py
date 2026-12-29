"""Look up a G69 joint reference-role intervention without loading historical trees."""

import argparse
import json
from collections import defaultdict

from .boundary_input import LAYERS
from .joint_withdrawal import SOURCES, inputs
from .systematics import ensure


def label(lost, changed, index):
    bit = 1 << index
    ensure(not lost & changed, "ambiguous membership state")
    return "lost" if lost & bit else "changed" if changed & bit else "same"


class Query:
    def __init__(self):
        self.axes = defaultdict(dict)
        for r in inputs(69, "roles.tsv.gz"):
            key = (r["layer"], r["panel"])
            for col in ("anchor", "kew", "record"):
                ensure(self.axes[key].setdefault(r[col], r) == r, "ambiguous material")
        self.groups = {(r["layer"], r["node"]): r for r in inputs(69, "groups.tsv")}
        self.hard = {
            (r["layer"], int(r["onekp"]), int(r["chen"])): int(r["hard_mask"], 16)
            for r in inputs(69, "compatibility.tsv.gz")
        }
        self.entries = {
            (r["layer"], r["node"], int(r["onekp"]), int(r["chen"])): (
                int(r["loss_mask"], 16),
                int(r["change_mask"], 16),
            )
            for r in inputs(69, "exceptions.tsv.gz")
        }

    def get(self, layer, node, z24="", onekp="", chen=""):
        ensure(
            (layer, node) in self.groups,
            "use an exact G40 newly unique node for this layer",
        )
        items = []
        for panel, key in zip(SOURCES, (z24, onekp, chen), strict=True):
            values = self.axes[layer, panel]
            ensure(
                key in values,
                f"no registered {panel} reference with that exact identifier",
            )
            items.append(values[key])
        z, o, c = (int(r["index"]) for r in items)
        feasible = bool(self.hard[layer, o, c] & (1 << z))
        lost, changed = self.entries.get(
            (layer, node, o, c), self.entries[layer, node, 0, 0]
        )
        status = label(lost, changed, z)
        return {
            "layer": layer,
            "node": node,
            "original": self.groups[layer, node]["original"],
            "withdrawals": [
                {k: v[k] for k in ("panel", "kew", "anchor", "record")}
                for v in items
                if v["kew"]
            ],
            "hard_feasible": feasible,
            "hard_membership": status if feasible else None,
            "deferred_membership": status if not feasible else None,
        }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("layer", choices=LAYERS)
    parser.add_argument("node")
    for name in ("z24", "onekp", "chen"):
        parser.add_argument(
            "--" + name,
            default="",
            help="Exact Kew, unit or study identifier. Omit to keep all references.",
        )
    args = parser.parse_args()
    try:
        print(json.dumps(Query().get(**vars(args)), indent=2))
    except ValueError as exc:
        parser.error(str(exc))
