"""Independent G28 cross-check. Only public numeric ledgers, Python standard library."""

import argparse
import csv
import gzip
import hashlib
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import chain
from pathlib import Path

csv.field_size_limit(1 << 22)
MODELS = (
    "extent",
    "strict",
    "conditional",
    "compatible",
    "bundled",
    "guarded",
    "combined",
    "joint",
)
POLS = ("previous", "expanded")
VIEWS = tuple(p + "_" + m for p in POLS for m in MODELS) + (
    "expanded_stable",
    "expanded_tested",
)
MAIN = "all18"
LEVELS = ("working", "strict")


def check(ok, reason):
    if not ok:
        raise ValueError(reason)


def rows(path):
    with gzip.open(path, "rt", encoding="ascii") as f:
        yield from csv.DictReader(f, delimiter="\t")


def records(s):
    return [int(x) for x in s.split(",")]


def name(i):
    return f"tbm{i:06d}"


def signature(prefix, raw):
    return (
        prefix
        + hashlib.sha256(
            "\0".join(name(i) for i in sorted(raw)).encode("ascii")
        ).hexdigest()[:20]
    )


def bitlist(n):
    while n:
        b = n & -n
        yield b.bit_length() - 1
        n ^= b


class Input:
    def __init__(self, path):
        reg = {p: defaultdict(list) for p in POLS}
        seen = set()
        self.focal = set()
        for row in rows(path / "records.tsv.gz"):
            i = int(row["record"][3:])
            check(row["record"] == name(i) and i not in seen, "record identifier")
            seen.add(i)
            if row["study"] == "kew4":
                self.focal.add(i)
            for p in POLS:
                reg[p][row[p]].append(i)
        check(len(seen) == 30770 and len(self.focal) == 20475, "input universe")
        self.all = sorted(seen)
        self.reg = {}
        self.which = {}
        for p in POLS:
            self.reg[p] = dict(reg[p])
            self.which[p] = {}
            for key, members in self.reg[p].items():
                check(
                    signature("tbu", members) == key
                    and len(self.focal.intersection(members)) < 2,
                    "unit",
                )
                for r in members:
                    self.which[p][r] = key
        self.edges = {}
        self.anchors = {}
        self.views = {}
        for row in rows(path / "clades.tsv.gz"):
            k = row["id"]
            members = records(row["records"])
            names = frozenset(row["views"].split(","))
            check(names and names <= set(VIEWS) and k not in self.edges, "views")
            check(
                set(members) < seen
                and signature("tbg", members) == k
                and len(set(members)) == len(members),
                "members",
            )
            for p in {v.split("_")[0] for v in names}:
                labels = {self.which[p][r] for r in members}
                check(
                    len(labels) > 1
                    and sum(len(self.reg[p][u]) for u in labels) == len(members),
                    "partial source unit",
                )
            self.edges[k] = tuple(members)
            self.anchors[k] = tuple(i for i in members if i in self.focal)
            self.views[k] = names
        # Laminarity of each source: in increasing size order current
        # components partition a cluster if every touched block is whole.
        for tree in VIEWS:
            sizes = {}
            group = {}
            for k in sorted(
                (k for k, s in self.views.items() if tree in s),
                key=lambda k: len(self.edges[k]),
            ):
                touched = Counter(group.get(r) for r in self.edges[k])
                check(
                    all(g is None or sizes[g] == n for g, n in touched.items()),
                    ("incompatible source", tree, k),
                )
                sizes[k] = len(self.edges[k])
                group.update(dict.fromkeys(self.edges[k], k))


class Targets:
    def __init__(self, inp, path):
        self.nodes = {}
        self.child = defaultdict(list)
        self.parents = {}
        self.leaves = {}
        self.targets = {}
        self.depth = {}
        for r in rows(path):
            k, p = r["id"], r["parent"]
            check(
                k not in self.nodes and (p in self.nodes if p else not self.nodes),
                "order",
            )
            self.nodes[k] = r["source"]
            self.parents[k] = p
            self.depth[k] = self.depth[p] + 1 if p else 0
            if not p:
                self.root = k
            else:
                self.child[p].append(k)
            if r["sample"]:
                check(r["sample"] == k and k.startswith("tbm"), "anchor label")
                self.leaves[k] = int(k[3:])
            elif p:
                self.targets[k] = r["source"]
        check(
            set(self.leaves.values()) == inp.focal
            and set(self.child) == set(self.targets) | {self.root},
            "anchor universe",
        )
        self.size = {}
        self.order = {}
        tip = {}

        def walk(k):
            start = len(tip)
            if k in self.leaves:
                tip[self.leaves[k]] = k
            else:
                check(len(self.child[k]) >= 2, "unary")
                for x in self.child[k]:
                    walk(x)
            self.order[k] = (start, len(tip))
            self.size[k] = len(tip) - start

        walk(self.root)
        arr = list(tip)
        for k in [*self.targets, self.root]:
            i, j = self.order[k]
            check(signature("tbc", arr[i:j]) == k, "target identity")
        rank = {r: i for i, r in enumerate(arr)}
        self.eq = defaultdict(list)
        self.bridge = defaultdict(list)
        self.base = []
        self.rejected = []
        # For a compatible but undisplayed projection its leaves must be
        # a union of entire children of their least common ancestor.
        for edge, anchors in inp.anchors.items():
            if len(anchors) < 2:
                self.base.append(edge)
                continue
            i = min(rank[x] for x in anchors)
            j = max(rank[x] for x in anchors)
            k = tip[arr[i]]
            while self.order[k][1] <= j:
                k = self.parents[k]
            if len(anchors) == self.size[k]:
                self.eq[k].append(edge)
                continue
            covered = set()
            for r in anchors:
                z = tip[r]
                while self.parents[z] != k:
                    z = self.parents[z]
                covered.add(z)
            if sum(self.size[z] for z in covered) == len(anchors):
                self.bridge[k].append((edge, covered))
            else:
                self.rejected.append(edge)


class Blocks:
    def __init__(self, inp, selected, force_both=False):
        self.active = {e for e, views in inp.views.items() if views & selected}
        regs = {s.split("_")[0] for s in selected}
        parent = {r: r for r in inp.all}

        def find(r):
            while parent[r] != r:
                parent[r] = parent[parent[r]]
                r = parent[r]
            return r

        def join(group):
            i = find(group[0])
            for r in group[1:]:
                j = find(r)
                if i != j:
                    parent[j] = i

        for p in POLS:
            if force_both or p in regs:
                for members in inp.reg[p].values():
                    join(members)
        self.units = len({find(r) for r in inp.all})
        # Pure-extra and single-anchor branches always survive. For our
        # nontrivial targets each acts as a block of equivalent records.
        for e in sorted(self.active):
            if len(inp.anchors[e]) < 2:
                join(inp.edges[e])
        groups = defaultdict(list)
        for r in inp.all:
            groups[find(r)].append(r)
        self.records = list(groups.values())
        self.idx = {r: j for j, block in enumerate(self.records) for r in block}
        self.whole = (1 << len(self.records)) - 1
        self.cuts = {}
        for key in self.active:
            if len(inp.anchors[key]) < 2:
                continue
            visits = Counter(self.idx[r] for r in inp.edges[key])
            hit = split = 0
            for j, n in visits.items():
                hit |= 1 << j
                if n != len(self.records[j]):
                    split |= 1 << j
            self.cuts[key] = (hit, hit ^ split)
        blocks = self.records

        def hashed(mask):
            return signature(
                "tbg", chain.from_iterable(blocks[j] for j in bitlist(mask))
            )

        self.hashed = lru_cache(maxsize=4096)(hashed)


def choose(free, tests):
    # Split optional equivalence blocks by their source/target signatures
    # for the equal-projection cuts. A bucket can contain many free blocks.
    if not free:
        return 1, ()
    bins = [free]
    implied = []
    for inside_hit, inside_only in tests:
        src = free & ~inside_only
        dst = free & inside_hit
        if not src or not dst:
            continue
        implied.append((src, dst))
        bins = [
            part
            for group in bins
            for part in (group & ~src, group & ~dst, group & src & dst)
            if part
        ]
    if not implied:
        w = free.bit_count()
        return 1 << w, (w,)
    reach = []
    for group in bins:
        r = 0
        for src, dst in implied:
            if group & src:
                r |= dst
        while True:
            start = r
            for src, dst in implied:
                if r & src:
                    r |= dst
            if r == start:
                break
        reach.append(r)
    widths = Counter()
    handled = 0
    for group, r in zip(bins, reach, strict=True):
        if handled & group:
            continue
        if not group & r:
            widths[r.bit_count()] += group.bit_count()
            handled |= group
        else:
            # A bucket with a cycle represents a single SCC, possibly
            # including other buckets with the same closed reach.
            scc = 0
            for h, t in zip(bins, reach, strict=True):
                if h & r and t & group:
                    scc |= h
            widths[(r & ~scc).bit_count()] += 1
            handled |= scc
    levels = tuple(widths[k] for k in sorted(widths))
    return 1 + sum((1 << w) - 1 for w in levels), levels


def solve(low, high, tests):
    while True:
        old = low, high
        for hit, inside in tests:
            if low & ~inside:
                low |= hit
            if hit & ~high:
                high &= inside
        if low & ~high:
            return 0, None, None, 0, ()
        if old == (low, high):
            break
    shown = 0
    for hit, inside in tests:
        if (
            hit == inside
            and not low & ~hit
            and not hit & ~high
            and all(not hit & ~cap or not touch & ~hit for touch, cap in tests)
        ):
            shown += 1
    count, levels = choose(high ^ low, tests)
    check(shown <= count and (low == high) == (count == 1), "count")
    return count, low, high, shown, levels


def compute(tree, b, condition, observe=None):
    aggregate = {}
    factors = {}
    local = {}
    for k in reversed(tree.nodes):
        if k in tree.leaves:
            aggregate[k] = 1 << b.idx[tree.leaves[k]]
            continue
        eq = [b.cuts[e] for e in tree.eq.get(k, ()) if e in b.active]
        more = (
            [
                (b.cuts[e], children)
                for e, children in tree.bridge.get(k, ())
                if e in b.active
            ]
            if condition == 1
            else []
        )
        current = 0
        for z in tree.child[k]:
            current |= aggregate[z]
        for (hit, _), _members in more:
            current |= hit
        local[k] = current, eq, more
        for hit, _ in eq:
            current |= hit
        aggregate[k] = current

    def visit(k, high):
        low, eq, more = local[k]
        if k != tree.root:
            count, left, right, shown, widths = solve(low, high, eq)
            if observe is not None:
                observe(k, low, high, eq, count, left, right, widths)
            status = "none" if not count else ("one" if count == 1 else "many")
            if count:
                val = b.hashed(left)
                upper = val if left == right else b.hashed(right)
            else:
                val = upper = ""
            factors[k] = (tree.targets[k], status, count, val, upper, shown)
        # For a descendant, every equal branch of k is a strict superset.
        for _, inside in eq:
            high &= inside
        before = {}
        union = 0
        for z in tree.child[k]:
            if z not in tree.leaves:
                before[z] = union
            union |= aggregate[z]
        suffix = 0
        for z in reversed(tree.child[k]):
            if z in before:
                cap = high & ~(before[z] | suffix)
                for (hit, inside), children in more:
                    if z in children:
                        cap &= inside
                    else:
                        cap &= ~hit
                visit(z, cap)
            suffix |= aggregate[z]

    visit(tree.root, b.whole)
    visit = None
    aggregate.clear()
    local.clear()
    return factors


def emit(path, result):
    data = "target\tnode\tstatus\tways\tlow\thigh\tshown\n" + "".join(
        "\t".join(map(str, (k, *result[k]))) + "\n" for k in sorted(result)
    )
    blob = data.encode("ascii")
    path.write_bytes(gzip.compress(blob, compresslevel=6, mtime=0))
    summary = Counter(v[1] for v in result.values())
    summary.update(
        {
            key + "_unshown": sum(
                1 for v in result.values() if v[1] == key and not v[5]
            )
            for key in ["one", "many"]
        }
    )
    return {"sha256": hashlib.sha256(blob).hexdigest(), **summary}


def scopes():
    groups = {
        MAIN: (set(VIEWS), False),
        "core14": ({v for v in VIEWS if v.split("_")[1] in MODELS[1:]}, False),
    }
    for model in MODELS:
        groups[model] = ({p + "_" + model for p in POLS}, False)
    for policy in POLS:
        for size in (8, 7):
            local = {policy + "_" + m for m in MODELS[-size:]}
            groups[policy + str(size)] = (local, False)
            groups[policy + str(size) + "_both"] = (local, True)
    for name in VIEWS:
        groups["omit_" + name] = (set(VIEWS) - {name}, False)
    return groups


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("results", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--registry", type=Path, default=Path("study/registry/inputs"))
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--scope", choices=scopes(), action="append")
    mode.add_argument("--all", action="store_true")
    parser.add_argument("--condition", choices=(1, 2), type=int, action="append")
    args = parser.parse_args()
    args.output.mkdir(exist_ok=True, parents=True)
    inputs = Input(args.registry)
    trees = {t: Targets(inputs, args.results / (t + ".tsv.gz")) for t in LEVELS}
    for t, tree in trees.items():
        print(
            t,
            len(tree.targets),
            len(tree.rejected),
            sum(map(len, tree.bridge.values())),
            flush=True,
        )
    options = scopes()
    selection = list(options) if args.all else args.scope or [MAIN]
    with (args.output / "canonical.tsv").open("w", encoding="ascii", newline="") as f:
        emit_row = csv.writer(f, delimiter="\t", lineterminator="\n").writerow
        fields = ["none", "one", "many", "one_unshown", "many_unshown", "sha256"]
        emit_row(
            [
                "scope",
                "condition",
                "level",
                "trees",
                "both",
                "units",
                "blocks",
                "targets",
                *fields,
            ]
        )
        for scope in selection:
            names, force_both = options[scope]
            b = Blocks(inputs, names, force_both)
            print(scope, b.units, len(b.records), flush=True)
            for condition in args.condition or [2, 1]:
                for t, tree in trees.items():
                    label = f"{scope}-{condition}-{t}"
                    result = compute(tree, b, condition)
                    stats = emit(args.output / (label + ".tsv.gz"), result)
                    emit_row(
                        [
                            scope,
                            condition,
                            t,
                            len(names),
                            int(
                                force_both or len({s.split("_")[0] for s in names}) > 1
                            ),
                            b.units,
                            len(b.records),
                            len(result),
                            *(stats.get(k, 0) for k in fields),
                        ]
                    )
                    print(label, stats, flush=True)
                    f.flush()
            b.hashed.cache_clear()
            del b


if __name__ == "__main__":
    main()
