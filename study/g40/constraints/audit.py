"""Compare whole-layer membership bounds and unique-member trees for G40."""

import argparse
from collections import Counter, defaultdict
from pathlib import Path

from .history import HERE, LAYERS, Universe, check, read, reconstruct
from .solver import POLICIES, Layer
from .storage import Tables, destination, digest

HEADER = ["layer", "node", "block", "split_in", "split_out", "all_in", "all_out"]
TREE = ["id", "parent", "sample", "source", "target"]


def requests(path, layer, frame, shared):
    """Require one entry for every variable, including blocks without a vote."""
    needed = set(frame.variables())
    flags = {"split": set(), "all": set()}
    for row in read(path):
        check(
            list(row) == HEADER and row["layer"] in LAYERS,
            ("invalid demand columns or layer", row),
        )
        if row["layer"] != layer:
            continue
        key = row["node"], row["block"]
        check(key in needed, ("duplicate or unexpected block", layer, key))
        needed.remove(key)
        bits = tuple(row[x] for x in HEADER[3:])
        check(
            set(bits) <= {"0", "1"} and bits[0] <= bits[2] and bits[1] <= bits[3],
            ("split vs all", row),
        )
        check(
            shared.setdefault(key, bits) == bits,
            ("different demands on shared block", key),
        )
        for name, bit in zip(HEADER[3:], bits):
            if bit == "1":
                scope, action = name.split("_")
                flags[scope].add((*key, action))
    check(not needed, ("missing block", layer, min(needed, default=None)))
    return flags


class Whole:
    """Construct whole-member rows directly from closest selected enclosing sets."""

    def __init__(self, u, tree, frame, layer):
        self.u, self.tree, self.frame = u, tree, frame
        self.root = u.identity(u.all)[0]
        self.cache = {}
        self.baseline = {}
        for row in read(u.study / f"g37/results/whole_{layer}.tsv.gz"):
            key = row["id"]
            check(key not in self.baseline, ("duplicate G37 vertex", key))
            self.baseline[key] = tuple(row[c] for c in TREE[1:])
        self.anchors = set(tree.inside[1:])

    def members(self, k, blocks):
        key = k, blocks
        if key not in self.cache:
            m = self.u.units(self.tree.anchors(k), blocks)
            label, n = self.u.identity(m)
            self.cache[key] = label, m, n
        return self.cache[key]

    def make(self, lower, upper, unique_only):
        # Each selected internal group refines exactly its nearest selected
        # parent. Owners of all of its raw units must still be that parent.
        nodes = {self.root: ("", "", "", "")}
        owners = dict.fromkeys(self.u.all, self.root)
        ancestor = {None: self.root}
        groups = {}
        for k, t in self.frame.targets.items():
            parent = ancestor[self.frame.parent[k]]
            if unique_only and lower[k] != upper[k]:
                ancestor[k] = parent
                continue
            name, units, _ = self.members(k, lower[k])
            check(
                name not in nodes and len(units) >= 2,
                ("duplicate or trivial internal vertex", k),
            )
            if t.ways == 1:
                check(name == t.lo_id == t.hi_id, ("previously unique changed", k))
            nodes[name] = (parent, "", k, t.key)
            ancestor[k] = name
            groups[k] = (name, units)
            for x in units:
                check(owners[x] == parent, ("overlap or parent mismatch", x, k))
                owners[x] = name
        for x, p in owners.items():
            nodes[x] = (p, x, "", "")
        arity = Counter(row[0] for row in nodes.values() if row[0])
        check(
            set(arity) == nodes.keys() - self.u.all and min(arity.values()) >= 2,
            "whole tree arity",
        )
        check(len(nodes) == 1 + len(groups) + 22005, "whole coverage")
        return nodes, groups

    def state(self, result):
        flag = dict.fromkeys(self.anchors, "none")
        for k in self.frame.order:
            flag[k] = "one" if result.lower[k] == result.upper[k] else "many"
        return flag


def cross(policy, left, right):
    """Report asymmetric uniqueness, same-anchor changes, and all crossings."""
    if left is None or right is None:
        return
    (a, sa), (b, sb) = left, right
    for node in sorted(a.keys() | b.keys()):
        x = a[node][0] if node in a else ""
        y = b[node][0] if node in b else ""
        if x != y:
            yield (
                policy,
                "different_members" if x and y else "one_layer",
                node,
                sa.get(node, "absent"),
                x,
                node,
                sb.get(node, "absent"),
                y,
                "",
                "",
                "",
            )
    owners = defaultdict(set)
    for k, (_, units) in b.items():
        for unit in units:
            owners[unit].add(k)
    for k, (x, units) in sorted(a.items()):
        overlap = set()
        for unit in units:
            overlap.update(owners[unit])
        for j in sorted(overlap):
            y, other = b[j]
            if not units <= other and not other <= units:
                yield (
                    policy,
                    "crossing",
                    k,
                    "one",
                    x,
                    j,
                    "one",
                    y,
                    min(units - other),
                    min(units & other),
                    min(other - units),
                )


def rowsets(frame, whole, res, layer, policy):
    prefix = (layer, policy)
    if res.conflicts:
        for (a, b), trace in sorted(res.conflicts.items()):
            yield "conflicts", (*prefix, *a, *b)
            yield "meeting", (*prefix, *a, *b, *trace)
        return
    for node, block in frame.variables():
        yield (
            "variables",
            (
                *prefix,
                node,
                block,
                int(block in res.upper[node]),
                int(block not in res.lower[node]),
            ),
        )
    for k, t in sorted(frame.targets.items()):
        small, m, raw = whole.members(k, res.lower[k])
        big, n, total = whole.members(k, res.upper[k])
        check((small == big) == (m == n) and m <= n, ("identity collision", k))
        yield (
            "members",
            (*prefix, k, small, big, len(m), len(n), raw, total, int(t.ways == 1)),
        )


def baseline(u, layer):
    tree, targets, census, failures = reconstruct(u, layer)
    frame = Layer.project(tree, targets)
    whole = Whole(u, tree, frame, layer)
    counts = [
        layer,
        *[
            census[kept, kind]
            for kept in ("kept", "removed")
            for kind in ("none", "one", "many")
        ],
        sum(map(len, frame.choices.values())),
        sum(len(u.blocks[b]) for _, b in frame.variables()),
        len({k for _, k, code, *_ in failures if code}),
    ]
    return whole, counts


def solve_layer(whole, layer, blocks, shared, tables, observe=None):
    frame = whole.frame
    targets = frame.targets
    flags = requests(blocks, layer, frame, shared) if blocks is not None else None
    states = {}
    for policy, res in frame.policies(flags, split_only=observe is not None):
        if observe is not None:
            observe(layer, policy, res, whole)
        print(
            layer,
            policy,
            "requests",
            len(res.active),
            "pairs",
            len(res.conflicts),
            flush=True,
        )
        states[policy] = None
        metrics = [""] * 8
        if not res.conflicts:
            nodes, unique = whole.make(res.lower, res.upper, True)
            if policy == "baseline":
                check(nodes == whole.baseline, ("G37 unique tree", layer))
            # A different tree contains one feasible simultaneous assignment,
            # including the non-unique targets at their collective minimum.
            witness, all_groups = whole.make(res.lower, res.upper, False)
            check(set(all_groups) == set(targets), "incomplete assignment")
            check(
                all(all_groups[k] == v for k, v in unique.items()),
                "unique tree disagrees with solution",
            )
            states[policy] = unique, whole.state(res)
            metrics = [
                len(unique),
                sum(targets[k].ways > 1 for k in unique),
                sum(len(res.lower[k] - t.low) for k, t in targets.items()),
                sum(len(t.high - res.upper[k]) for k, t in targets.items()),
                sum(len(res.upper[k] - res.lower[k]) for k in targets),
                len(nodes),
                len(witness),
                whole.root,
            ]
            for name, data in (("trees", nodes), ("witness", witness)):
                for key, row in sorted(data.items()):
                    tables[name].append((layer, policy, key, *row))
        tables["summary"].append(
            (
                layer,
                policy,
                len(res.active),
                len(res.conflicts),
                int(not res.conflicts),
                *metrics,
            )
        )
        for name, row in rowsets(frame, whole, res, layer, policy):
            tables[name].append(row)
    return states


FIELDS = {
    "inputs": "source sha256",
    "base": "layer kept_none kept_one kept_many removed_none removed_one removed_many choices optional_units split_none",
    "summary": "layer policy requests conflicts feasible unique newly_unique forced_in forced_out open tree_vertices witness_vertices root",
    "conflicts": "layer policy node block action other_node other_block other_action",
    "meeting": "layer policy node block action other_node other_block other_action cause meeting_node meeting_block",
    "variables": "layer policy node block possible_in possible_out",
    "members": "layer policy node low high min_units max_units min_records max_records locked",
    "trees": "layer policy id parent sample source target",
    "witness": "layer policy id parent sample source target",
    "cross": "policy kind working_node working_state working_id strict_node strict_state strict_id working_only both strict_only",
}


OMIT = {
    name + ".tsv.gz" for name in ("variables", "members", "trees", "witness", "cross")
}


def write_case(models, blocks, files, observe=None):
    shared = {}
    data = defaultdict(list)
    if blocks is not None:
        data["inputs"].append(("blocks.tsv.gz", digest(blocks)))
    states = []
    for layer in LAYERS:
        whole, counts = models[layer]
        data["base"].append(counts)
        states.append(solve_layer(whole, layer, blocks, shared, data, observe))
    policies = (
        POLICIES[1:4]
        if observe is not None
        else (["baseline"] if blocks is None else POLICIES)
    )
    for policy in policies:
        data["cross"].extend(cross(policy, states[0][policy], states[1][policy]))
    for name, fields in FIELDS.items():
        suffix = ".tsv" if name in ("base", "summary", "inputs") else ".tsv.gz"
        files.table(name + suffix, fields, data.pop(name, []))
    check(not data, "unexpected table")
    files.table("manifest.tsv", "file rows sha256", files.manifest.copy())


def run(study, blocks, output, compact=True):
    destination(output)
    files = Tables(
        HERE / ("baseline" if blocks is None else "results"),
        output,
        OMIT if compact else (),
    )
    u = Universe(study)
    write_case({layer: baseline(u, layer) for layer in LAYERS}, blocks, files)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--study", type=Path, default=HERE.parents[1])
    p.add_argument("--out", type=Path)
    p.add_argument("--blocks", type=Path)
    p.add_argument("--baseline", action="store_true")
    p.add_argument(
        "--compact",
        action="store_true",
        help="Keep hashes for large tables, with summaries and conflicts.",
    )
    args = p.parse_args()
    check(not (args.baseline and args.blocks), "choose one of --baseline and --blocks")
    source = (
        None
        if args.baseline
        else (args.blocks or args.study / "g40/scores/blocks.tsv.gz")
    )
    run(args.study, source, args.out, args.compact or args.out is None)
