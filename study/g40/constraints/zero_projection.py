"""Post hoc deletion controls g40-zero-projection-r1. See PROTOCOL.md."""

import argparse
from collections import Counter, defaultdict
from pathlib import Path

from .history import (
    HERE,
    LAYERS,
    AnchorTree,
    Union,
    Universe,
    check,
    exact,
    items,
    read,
    reconstruct,
    valid,
)
from .storage import Tables, destination


class Omit:
    """Work in the coordinates of all registration units, without merging any edges."""

    def __init__(self, u):
        self.u = u
        self.keys = sorted(u.all)
        self.id = {k: i for i, k in enumerate(self.keys)}
        self.record = {r: self.id[k] for r, k in u.unit.items()}
        self.all = (1 << len(self.keys)) - 1
        self.extra = self.all ^ sum(1 << self.record[r] for r in u.focal)
        base = u.study / "registry/inputs"
        self.reg = {r["record"]: r for r in read(base / "records.tsv.gz")}
        self.branches = {}
        self.pure = {}
        for row in read(base / "clades.tsv.gz"):
            label = row["id"]
            members = frozenset(f"tbm{int(i):06d}" for i in items(row["records"]))
            counts = Counter(self.record[r] for r in members)
            hit = sum(1 << i for i in counts)
            cap = sum(
                1 << i for i, n in counts.items() if n == len(u.records[self.keys[i]])
            )
            anchors = members & u.focal
            self.branches[label] = (
                members,
                set(items(row["views"])),
                anchors,
                hit,
                cap,
            )
            if not anchors:
                self.pure[label] = sorted(counts)
        check(len(self.pure) == 295, "empty projections")
        self.proofs = defaultdict(list)
        for row in read(u.study / "g28/independent/certificates.tsv"):
            if row["condition"] == "2":
                self.proofs[row["level"], row["node"]].append(row)
        self.partitions = {}

    def prepare(self, layer, failures):
        t = self.tree = AnchorTree(
            self.u, self.u.study / f"g27/g25/results/{layer}.tsv.gz"
        )
        intervals = set(t.span.values())
        rank = {r: i for i, r in enumerate(t.leaves)}
        self.edges = {}
        for label, (_, _, anchors, hit, cap) in self.branches.items():
            if not anchors:
                continue
            lo = min(rank[r] for r in anchors)
            hi = max(rank[r] for r in anchors) + 1
            if hi - lo == len(anchors) and (lo, hi) in intervals:
                self.edges[label] = (lo, hi, hit, cap)
        check(
            {k for lev, k in self.proofs if lev == layer} == {f[1] for f in failures},
            ("proof coverage", layer),
        )

    def proof(self, layer, k):
        """Check each original implication on unmerged records before omitting edges."""
        path = self.proofs[layer, k]
        inside = set(self.tree.anchors(k))
        target = self.tree.keys[k]
        labels = []
        for j, r in enumerate(path):
            x, y = r["from"], r["to"]
            rule, origin, ref = r["rule"], r["origin"], r["reference"]
            check(
                r["target"] == target
                and int(r["step"]) == j
                and int(r["hops"]) + 2 == len(path)
                and x in self.reg
                and y in self.reg
                and (not j or x == path[j - 1]["to"]),
                ("path", k, j),
            )
            check(
                (j == 0) == (rule in ("anchor_in", "smaller"))
                and (j == len(path) - 1)
                == (rule in ("anchor_out", "larger", "disjoint")),
                ("end rule", k, j),
            )
            if not j or j == len(path) - 1:
                check(x == y, ("endpoint", k))
            if rule.startswith("anchor_"):
                ok = (
                    ref == target
                    and origin == "target"
                    and x in self.u.focal
                    and ((x in inside) == (j == 0))
                )
            elif rule == "unit":
                ok = (
                    origin in ("previous", "expanded")
                    and self.reg[x][origin] == ref == self.reg[y][origin]
                )
            else:
                members, views, anchors, *_ = self.branches[ref]
                check(
                    origin in views and (ref in self.edges or ref in self.pure),
                    ("projection", k, ref),
                )
                ok = {
                    "smaller": bool(anchors) and anchors < inside and x in members,
                    "disjoint": bool(anchors)
                    and anchors.isdisjoint(inside)
                    and x in members,
                    "larger": inside < anchors and x not in members,
                    "pure": not anchors and x in members and y in members,
                    "equal": anchors == inside and x not in members and y in members,
                }[rule]
            check(ok, ("implication", k, j))
            labels.append(rule)
        return ",".join(labels), ",".join(r["reference"] for r in path)

    def limits(self, node):
        a, b = self.tree.span[node]
        anchors = sum(1 << self.record[r] for r in self.tree.anchors(node))
        lo, hi, eq = anchors, anchors | self.extra, []
        for name, (start, r, hit, cap) in self.edges.items():
            if a == start and b == r:
                eq.append((name, hit, cap))
            elif b <= start or r <= a:
                hi &= ~hit
            elif a <= start and r <= b:
                lo |= hit
            else:
                check(start <= a and b <= r, ("interleaving", node, name))
                hi &= cap
        return lo, hi, eq, anchors

    def groups(self, omitted):
        if omitted not in self.partitions:
            part = Union(set().union(*self.pure.values()))
            for label, ids in self.pure.items():
                if label != omitted:
                    part.join(ids)
            self.partitions[omitted] = [
                sum(1 << i for i in ids) for ids in part.parts() if len(ids) > 1
            ]
        return self.partitions[omitted]

    def force(self, lo, hi, eq, omit=None):
        """Direct least-closure test, reusing no G28 or G40 bands."""
        parts = () if omit is None else self.groups(omit)
        while not lo & ~hi:
            old = lo
            for g in parts:
                if g & lo:
                    lo |= g
            for _, hit, cap in eq:
                if lo & ~cap:
                    lo |= hit
            if lo == old:
                return lo
        return None

    def witness(self, node, mask, anchors, omit=None):
        check(mask & ~self.extra == anchors, ("anchor set", node))
        # Compatibility evaluated on original branches. Being contained in
        # one projection is tested by cap, containing it is tested by hit.
        for _, _, hit, cap in self.edges.values():
            check(
                not mask & hit or not mask & ~cap or not hit & ~mask,
                ("intersection", node),
            )
        if omit:
            for label, ids in self.pure.items():
                if label != omit:
                    check(
                        len({bool(mask & (1 << i)) for i in ids}) == 1,
                        ("split", node, label),
                    )
        units = []
        while mask:
            bit = mask & -mask
            units.append(self.keys[bit.bit_length() - 1])
            mask -= bit
        extras = sorted(set(units) - {self.u.unit[r] for r in self.tree.anchors(node)})
        name, n = self.u.identity(units)
        return name, len(units), n, ",".join(extras)


def run(study, output):
    destination(output)
    tables = Tables(HERE / "zero", output)
    u = Universe(study)
    tables.table(
        "components.tsv",
        "component n_anchors anchors extra_units units records empty_edges",
        sorted(u.components),
    )
    candidates = {row[0]: items(row[-1]) for row in u.components}
    scan = Omit(u)
    rows = []
    individual = []
    summary = []
    for layer in LAYERS:
        _, _, census, failures = reconstruct(u, layer)
        scan.prepare(layer, failures)
        tested = rescued = split = 0
        by_node = defaultdict(list)
        for _, k, atom, x, y in failures:
            by_node[k]
            if atom:
                by_node[k].append((atom, x, y))
        for node, broken in sorted(by_node.items()):
            rules, refs = scan.proof(layer, node)
            split += bool(broken)
            lo, hi, eq, anchors = scan.limits(node)
            ways, small, big = exact(lo, hi, eq)
            check(
                scan.force(lo, hi, eq) == (small if ways else None), ("closure", node)
            )
            direct = lo & ~hi
            conflict = scan.keys[(direct & -direct).bit_length() - 1] if direct else ""
            if ways:
                rescued += 1
                check(valid(big, eq) and small & ~big == 0, ("extrema", node))
                before = scan.witness(node, small, anchors)
                after = scan.witness(node, big, anchors)
            else:
                # If direct bounds do not clash, a separate explanation
                # through equal-projection implications would be required.
                check(conflict, ("trace through equal projections required", node))
                before = after = ("", "", "", "")
            check(broken or not ways, ("unaccounted recovery", node))
            trials = candidates[broken[0][0]] if ways and len(broken) == 1 else []
            single = []
            for omit in trials:
                witness = scan.force(lo, hi, eq, omit)
                if witness is not None:
                    single.append(omit)
                individual.append(
                    (
                        layer,
                        node,
                        omit,
                        int(witness is not None),
                        *(
                            scan.witness(node, witness, anchors, omit)
                            if witness is not None
                            else ("", "", "", "")
                        ),
                    )
                )
            tested += len(trials)
            rows.append(
                (
                    layer,
                    node,
                    ",".join(x[0] for x in broken),
                    ",".join(x[1] for x in broken),
                    ",".join(x[2] for x in broken),
                    rules,
                    refs,
                    ways,
                    conflict,
                    *before,
                    *after,
                    len(trials),
                    ",".join(single),
                )
            )
        summary.append(
            (
                layer,
                sum(census.values()),
                len(by_node),
                split,
                rescued,
                tested,
                len(by_node) * len(scan.pure) - tested,
                sum(x[0] == layer and bool(x[-1]) for x in rows),
            )
        )
    tables.table(
        "omissions.tsv",
        "layer node split_components included_anchor excluded_anchor proof_rules proof_references ways_without_empty bound_conflict_unit "
        "low low_units low_records low_extras high high_units high_records high_extras single_trials single_rescues",
        rows,
    )
    tables.table(
        "single.tsv",
        "layer node omitted feasible low low_units low_records low_extras",
        individual,
    )
    tables.table(
        "summary.tsv",
        "layer targets old_none split recovered single_tested single_ruled_out targets_rescued_singly",
        summary,
    )
    tables.table("manifest.tsv", "file rows sha256", tables.manifest.copy())


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--study", type=Path, default=HERE.parents[1])
    p.add_argument("--out", type=Path)
    args = p.parse_args()
    run(args.study, args.out)
