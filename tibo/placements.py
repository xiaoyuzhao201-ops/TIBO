"""Read the G28 primary catalog and test conditional membership, one clade at a time."""

from collections import defaultdict

from .common import ARCHIVE, VERSION, anchors
from .systematics import ensure, rows
from .systematics.compare import signature
from .systematics.tree import Index

RESULTS = ARCHIVE / "results"


def split(value):
    return frozenset(value.split(",")) if value else frozenset()


def filter_intervals(bands, required, excluded):
    """Intersect a chain of Boolean intervals with whole-block requirements."""
    ways = 0
    kept = []
    if required & excluded:
        return [], 0
    for low, high in bands:
        lo = low | required
        hi = high - excluded
        if not lo <= hi:
            continue
        count = 1 << len(hi - lo)
        if kept:
            ensure(kept[-1][1] <= lo, "overlapping intervals")
            count -= int(kept[-1][1] == lo)
        if count:
            kept.append((lo, hi))
        ways += count
    return kept, ways


class Positions:
    """Block IDs refer exclusively to non-anchor units, including forced extras."""

    def __init__(self, layer, root=RESULTS):
        self.layer = layer
        self.h = anchors(layer)
        self.root = root
        self.reg = {}
        self.units = {}
        self.feature = {}
        self.anchor = {}
        self.lookup = {}
        self.blocks = defaultdict(set)
        for r in rows(root / "units.tsv.gz"):
            u = r["unit"]
            anchors_r = r["anchor"]
            raw = split(r["records"])
            ensure(u == "tbu" + signature(raw) and u not in self.reg, "unit mismatch")
            self.reg[u] = raw
            for t in raw:
                ensure(t not in self.units, "duplicate record")
                self.units[t] = u
            if anchors_r:
                ensure(anchors_r in raw and not r["block"], "unexpected flexible anchor")
                self.anchor[u] = anchors_r
            else:
                b = r["block"]
                ensure(b, "missing indivisible block")
                self.feature[u] = b
                self.blocks[b].add(u)
        for name, values in self.blocks.items():
            ensure(name == "b" + signature(values), "incorrect block label")
        ensure(
            len(self.units) == 30770
            and len(self.reg) == 22005
            and set(self.anchor.values()) == self.h.tree.leaf.keys(),
            "registration universe",
        )
        self.samples = {
            r["sample"]: r["record"] for r in rows(ARCHIVE.parent / "registry/inputs/records.tsv.gz")
        }
        ensure(
            len(self.samples) == len(self.units) and set(self.samples.values()) == self.units.keys(),
            "sample coverage",
        )
        self.sets = {}
        for r in rows(root / "sets.tsv.gz"):
            members = split(r["units"])
            ensure(
                r["key"] == "e" + signature(members)
                and len(members) == int(r["n"])
                and r["key"] not in self.sets,
                "incorrect membership set",
            )
            values = frozenset(self.feature[u] for u in members)
            ensure(members == self.expand(values), "partial block")
            self.sets[r["key"]] = values
        self.data = {}
        for r in rows(root / "claims.tsv.gz"):
            if r["layer"] != layer:
                continue
            k = r["target"]
            ensure(k not in self.data and self.h.source[k] == r["node"], "anchor group differs")
            self.data[k] = r
            for token in (k, r["node"], r["low"], r["high"], *split(r["historical"])):
                if token:
                    ensure(self.lookup.setdefault(token, k) == k, "ambiguous group")
        ensure(self.data.keys() == self.h.groups.keys(), "lost groups")
        self.proofs = defaultdict(list)
        for row in rows(ARCHIVE / "independent/certificates.tsv"):
            if row["level"] == layer and row["condition"] == "2":
                self.proofs[row["target"]].append(row)
        ensure(
            self.proofs.keys() == {k for k, v in self.data.items() if v["status"] == "none"},
            "certificate list",
        )

    def unit(self, code):
        item = self.samples.get(code, code)
        value = self.units.get(item, item)
        ensure(value in self.reg, "expected a G27 tbu, tbm or publication sample: " + code)
        return value

    def expand(self, blocks):
        return frozenset(item for k in blocks for item in self.blocks[k])

    def identify(self, units, details):
        raw = frozenset(t for u in units for t in self.reg[u])
        result = {"id": "tbg" + signature(raw), "units": len(units), "records": len(raw)}
        if details:
            result.update(unit_ids=sorted(units), record_ids=sorted(raw))
        return result

    def lineage(self, query, details=False):
        u = self.unit(query)
        tree = Index(rows(self.root / (self.layer + ".tsv.gz")))
        path = tree.path(tree.leaf[u])
        owners = []
        mandatory = []
        for k, r in self.data.items():
            if r["status"] == "none":
                continue
            if u in self.feature:
                bands = self.bands(r)
                low, high = bands[0][0], bands[-1][1]
                required = self.feature[u] in low
                possible = self.feature[u] in high
            else:
                required = possible = self.anchor[u] in self.h.groups[k]
            if possible:
                owners.append(k)
            if required:
                mandatory.append(k)
        # Every locally possible upper choice extends jointly by enlarging
        # ancestors, keeping other clades at their compatible minima.
        forbidden = set()
        for k in mandatory:
            forbidden.update(self.h.tree.path(k)[:-1])
        feasible = sorted(set(owners) - forbidden, key=self.h.source.get)
        values = {
            "required_in": len(mandatory),
            "possible_in": len(owners),
            "outside_all": not mandatory,
            "smallest_containers": len(feasible),
        }
        if details:
            values.update(
                smallest=[self.h.source[k] for k in feasible],
                required=[self.h.source[k] for k in mandatory],
            )
        return {
            "version": VERSION,
            "layer": self.layer,
            "unit": u,
            "records": sorted(self.reg[u]),
            "anchor": self.anchor.get(u),
            "all_feasible_targets": values,
            "ancestry": [
                {
                    "id": k,
                    "node": tree.records[k]["source"],
                    "target": tree.records[k]["target"],
                    "units": tree.n(k),
                }
                for k in path[1:-1]
            ],
            "block": sorted(self.blocks[self.feature[u]]) if u in self.feature else None,
        }

    def bands(self, r):
        def interval(chunk):
            a, b = chunk.split("/")
            low, high = self.sets[a], self.sets[b]
            ensure(low <= high, "bad membership interval")
            return low, high

        return [interval(s) for s in r["bands"].split(",")] if r["bands"] else []

    def inspect(self, query, include=(), exclude=(), members=False):
        key = self.lookup.get(query)
        if not key:
            if query in self.reg or query in self.units or query in self.samples:
                ensure(
                    not include and not exclude, "choose a target group before constraining membership"
                )
                return self.lineage(query, members)
            raise ValueError("no target for that key in the selected G27 anchor layer")
        r = self.data[key]
        focal = self.h.groups[key]
        anchored = frozenset(self.units[x] for x in focal)
        ensure(len(anchored) == int(r["anchors"]), "wrong anchor set")
        answer = {
            "version": VERSION,
            "scope": "all18",
            "condition": "projected",
            "layer": self.layer,
            "node": r["node"],
            "target": key,
            "anchors": len(anchored),
            "status": r["status"],
            "ways": r["ways"],
            "historical_solutions": sorted(split(r["historical"])),
        }
        needs = set(map(self.unit, include))
        rejects = set(map(self.unit, exclude))
        if members:
            answer["anchor_records"] = sorted(focal)
        if r["status"] == "none":
            answer.update(proof=self.proofs[key], filtered_ways="0")
            return answer
        if r["conflict"]:
            answer["competing_maximum"] = {"node": r["conflict"], "shared_unit": r["shared_unit"]}
        bands = self.bands(r)
        all_bands, total = filter_intervals(bands, set(), set())
        ensure(str(total) == r["ways"] and bands == all_bands, "incorrect count or duplicate interval")
        need = {self.feature[u] for u in needs if u in self.feature}
        reject = {self.feature[u] for u in rejects if u in self.feature}
        if ((needs & self.anchor.keys()) - anchored) or (rejects & anchored):
            chosen, count = [], 0
        else:
            chosen, count = filter_intervals(bands, need, reject)
        answer["filtered_ways"] = str(count)
        if needs or rejects:
            answer["filters"] = {"include": sorted(needs), "exclude": sorted(rejects)}
        if not count:
            return answer
        least = chosen[0][0]
        most = chosen[-1][1]
        lower = anchored | self.expand(least)
        upper = anchored | self.expand(most)
        answer["minimum"] = self.identify(lower, members)
        answer["maximum"] = self.identify(upper, members)
        if not needs and not rejects:
            ensure(
                answer["minimum"]["id"] == r["low"] and answer["maximum"]["id"] == r["high"],
                "wrong bounds",
            )
        answer["optional_units"] = len(upper - lower)
        spans = []
        for low, high in chosen:
            data = {
                "mandatory_extras": len(self.expand(low)),
                "possible_extras": len(self.expand(high)),
                "choice_blocks": len(high - low),
            }
            if members:
                data.update(
                    required=sorted(self.expand(low)),
                    options=[sorted(self.blocks[k]) for k in sorted(high - low)],
                )
            spans.append(data)
        answer["intervals"] = spans
        return answer

    def joint(self, restrictions, details=False):
        """Least joint witness for all *feasible* targets under presence/absence requests.

        A common lower bound forced from below is unavoidable. Every nonempty
        filtered interval chain has a least element. Reject a target if its
        requirements cannot be met or disjoint subtrees need the same block.
        Ignored targets with no expression still transmit descendant choices.
        """
        requirements = defaultdict(set)
        exclusions = defaultdict(set)
        requested = set()
        report = {
            "version": VERSION,
            "layer": self.layer,
            "scope": "all18",
            "condition": "projected",
            "feasible_targets": sum(r["status"] != "none" for r in self.data.values()),
        }
        for query, op, code in restrictions:
            k = self.lookup.get(query)
            ensure(k, "unrecognized target " + query)
            ensure(op in ("include", "exclude"), "use include or exclude")
            u = self.unit(code)
            requested.add(k)
            if self.data[k]["status"] == "none":
                return report | {
                    "compatible": False,
                    "reason": "no_common_expression",
                    "node": self.h.source[k],
                    "proof": self.proofs[k],
                }
            if u in self.anchor:
                if (self.anchor[u] in self.h.groups[k]) != (op == "include"):
                    return report | {
                        "compatible": False,
                        "reason": "anchor",
                        "node": self.h.source[k],
                        "unit": u,
                    }
            else:
                which = requirements if op == "include" else exclusions
                which[k].add(self.feature[u])
        pending = defaultdict(dict)
        tree = self.h.tree
        witness = []
        changes = 0
        for k in reversed(tree.pre[1:]):
            if k not in self.data:
                continue
            r = self.data[k]
            needs = pending.pop(k, {})
            if r["status"] != "none":
                bands = self.bands(r)
                selected, _ = filter_intervals(bands, needs.keys() | requirements[k], exclusions[k])
                if not selected:
                    return report | {
                        "compatible": False,
                        "reason": "no_allowed_interval",
                        "node": r["node"],
                        "required_blocks": sorted(needs.keys() | requirements[k]),
                        "excluded_blocks": sorted(exclusions[k]),
                        "descendant_sources": {b: self.h.source[v] for b, v in sorted(needs.items())},
                    }
                least = selected[0][0]
                changed = least != bands[0][0]
                if changed:
                    changes += 1
                if changed or k in requested:
                    units = {self.units[t] for t in self.h.groups[k]} | self.expand(least)
                    witness.append(
                        {
                            "target": k,
                            "node": r["node"],
                            "requested": k in requested,
                            "changed": changed,
                            "minimum": self.identify(units, details),
                        }
                    )
                needs = dict.fromkeys(least, k)
            sibling = pending[tree.parent[k]]
            shared = needs.keys() & sibling.keys()
            if shared:
                b = min(shared)
                return report | {
                    "compatible": False,
                    "reason": "incompatible_siblings",
                    "nodes": sorted((self.h.source[needs[b]], self.h.source[sibling[b]])),
                    "block": b,
                    "units": sorted(self.blocks[b]),
                }
            sibling.update(needs)
        ensure(pending.keys() <= {tree.root}, "incomplete hierarchy")
        return report | {
            "compatible": True,
            "changed_minima": changes,
            "requested": len(requested),
            "selections": sorted(witness, key=lambda r: r["node"]),
        }
