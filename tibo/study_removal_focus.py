"""G46. Induce a 362-unit tree on unique groups and look up its G45 branch subset."""

import json
from collections import defaultdict
from hashlib import sha256

from study.g40.constraints.history import check, read, sign
from study.g40.constraints.storage import digest
from study.g41.constraints.audit import FOCUS
from study.g42.independent.compare import fixed
from study.g42.independent.positions import ROOT_ID, labels

PRIMARY = ("native", "0", "1:1")


def induced(units, clades):
    """Smallest strict superset determines each edge after suppressing unary ancestors."""
    root = sign("a29-", units)
    check(clades[root] == units, "missing complete root")
    parent = {root: ""}
    used = set()
    order = sorted(clades, key=lambda k: len(clades[k]))
    for k in order:
        leaves = clades[k]
        if k != root:
            parent[k] = next(p for p in order if leaves < clades[p])
        for x in leaves - used:
            parent[x] = k
        used.update(leaves)
    check(used == units and len(parent) == len(clades) + len(units), "induced coverage")
    return parent


class Control:
    def __init__(self, study, chen):
        d = study / "g45/results"
        meta = json.loads((d / "manifest.json").read_text())
        for file in ("classes.tsv.gz", "branches.tsv", "panels.tsv"):
            check(digest(d / file) == meta[file]["sha256"], ("G45 digest", file))
        self.ref = defaultdict(set)
        self.units = set()
        for r in read(study / "g29/trees/nodes.tsv.gz"):
            if r["view"] in ("g28_working", "g28_strict"):
                if r["unit"]:
                    self.units.add(r["unit"])
                else:
                    self.ref[r["view"][4:]].add(r["id"])
        self.optional = defaultdict(dict)
        for r in read(d / "branches.tsv"):
            self.optional[r["layer"]][r["id"]] = r
        self.panels = {
            (r["panel"], r["layer"]): (int(r["mask"]), r["topology"])
            for r in read(d / "panels.tsv")
        }
        self.results = defaultdict(dict)
        for r in read(d / "classes.tsv.gz"):
            if (r["treatment"], r["root"], r["cost"]) == PRIMARY:
                self.results[r["layer"]][r["score"], r["optima"]] = int(r["masks"], 16)
        self.observed = labels(study, chen)["native"] if chen else None
        self.confirmed = {}
        self.sets = {}

    def audit(self, whole, layer, panel, mask, outcome, unique):
        t = whole.frame.targets[FOCUS]
        ident, units, n = whole.members(FOCUS, t.low)
        check(
            (ident, len(units), n) == (ROOT_ID, 362, 576) and units == self.units,
            "G29 members changed",
        )
        low, x, _ = whole.members(FOCUS, outcome.lower[FOCUS])
        high, y, _ = whole.members(FOCUS, outcome.upper[FOCUS])
        can = outcome.lower[FOCUS] == t.low
        check(can, "fixed root infeasible")
        # The global lower assignment is already an explicit witness with
        # exactly these 362 units. Every unique group must be compatible.
        root = sign("a29-", units)
        clades = {root: units}
        enclosing = [(len(whole.u.all), whole.root)]
        origins = {}
        for k, (group, subset) in unique.items():
            if units.isdisjoint(subset):
                continue
            if subset >= units:
                enclosing.append((len(subset), group))
                continue
            check(subset < units, ("unique group crosses fixed root", k))
            id_ = sign("a29-", subset)
            check(id_ not in clades, "duplicate internal clade")
            clades[id_] = subset
            origins[id_] = (group, k)
        common = min(enclosing)
        new = clades.keys() - self.ref[layer]
        unknown = new - self.optional[layer].keys()
        check(self.ref[layer] <= clades.keys(), "lost an old G29 branch")
        topology = sha256(
            "\n".join(sorted(units | clades.keys())).encode("ascii")
        ).hexdigest()
        known = new & self.optional[layer].keys()
        for item in known:
            ref = self.optional[layer][item]
            check(origins[item] == (ref["group"], ref["node"]), "G45 branch relabeled")
        branch_mask = sum(1 << int(self.optional[layer][i]["bit"]) for i in known)
        if mask == 0:
            check(not new, "unexpected zero-mask branch")
        if mask == 7:
            check(
                not unknown and self.panels[panel, layer] == (branch_mask, topology),
                "G45 full mask",
            )
        if not unknown:
            ((score, optima),) = (
                key
                for key, bits in self.results[layer].items()
                if bits >> branch_mask & 1
            )
        else:
            check(self.observed is not None, ("new tree needs Chen control", new))
        if self.observed is not None:
            if topology not in self.confirmed:
                tree = induced(units, clades)
                self.confirmed[topology] = fixed(tree, self.observed, "1:1")["0"]
            replay = self.confirmed[topology]
            if unknown:
                score, optima = replay
            check(replay == (score, optima), ("control mismatch", topology))
        self.sets[topology] = (layer, branch_mask, tuple(sorted(new)))
        return (
            int(can),
            low,
            high,
            len(x),
            len(y),
            common[1],
            common[0] - len(units),
            len(clades) - 1,
            len(new),
            branch_mask,
            ",".join(sorted(unknown)),
            int(any(k == "i10-n00124" for _, k in origins.values())),
            int(any(k == "i10-n00092" for _, k in origins.values())),
            score,
            optima,
            topology,
        )
