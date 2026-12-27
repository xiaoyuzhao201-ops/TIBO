"""G26. Reconstruct conditional histories from complete record and anchor sets.

Usage from the public repository, without external libraries or data:
    python3 -m tibo.bridge i10-n12370 --layer strict
    python3 -m tibo.bridge --verify
    python3 -m tibo.bridge --build scratch-g26
"""

import argparse
import gzip
import json
from collections import Counter
from contextlib import ExitStack
from hashlib import sha256
from pathlib import Path

from .extensions import ARCHIVE, LAYERS, POLICIES, VERSION, Context, Target, decimal
from .registry import FITS, VIEWS, Registry
from .systematics import dump, ensure, tsv
from .systematics.compare import signature

# Canonical ASCII streams shared with the independent tree algorithm. Compare
# even projection witnesses, first occurrence of blocks, paths, and ordering.
COLUMNS = {
    "historical": "view layer id occurrences anchors extras kind target",
    "crossings": "view layer id target node shared old_only target_only x old_out target_out",
    "claims": "view layer condition target node anchors original blocked first last minimum maximum optional low_key high_key sizes ways",
    "extras": "key n units",
    "consensus": "view layer id parent source target occurrences units",
    "registry": "model layer from_policy id state split unit inside outside",
}
DEFAULT = "expanded_joint"
STORED = ARCHIVE / "results"


def certified_bytes(result):
    return (json.dumps(result, sort_keys=True, indent=2) + "\n").encode("ascii")


def check_bytes(actual, ref):
    ensure(ref.is_file() and ref.read_bytes() == actual, f"unexpected result: {ref}")


class Audit:
    def __init__(self, stack, build=None, compare=None):
        self.dest = build
        self.compare = compare
        self.streams = {}
        self.hashes = {}
        self.counts = Counter()
        self.blocks = {}
        self.labels = {}
        self.summaries = []
        self.witnesses = []
        self.sources = {}
        self.full = {}
        self.trees = {}
        self.codes = {}
        if build:
            build.mkdir(parents=True, exist_ok=False)
            (build / "trees").mkdir()
        for name, columns in COLUMNS.items():
            file = name + ".tsv.gz"
            if build:
                f = stack.enter_context((build / file).open("xb"))
                self.streams[name] = stack.enter_context(
                    gzip.GzipFile(filename="", mode="wb", fileobj=f, compresslevel=5, mtime=0)
                )
            elif compare:
                self.streams[name] = stack.enter_context(gzip.open(compare / file, "rb"))  # noqa: SIM115
            self.hashes[name] = sha256()
            self.write(name, *columns.split())

    def write(self, name, *args):
        text = ("\t".join(map(str, args)) + "\n").encode("ascii")
        self.hashes[name].update(text)
        self.counts[name] += 1
        if self.dest:
            self.streams[name].write(text)
        elif self.compare:
            ensure(self.streams[name].readline() == text, f"{name} differs on line {self.counts[name]}")

    def extra(self, ctx, bits):
        key = ctx.reg.name, bits
        if key not in self.blocks:
            units = tuple(ctx.extra_units(bits))
            e = "e" + signature(units)
            if e in self.labels:
                ensure(units == self.labels[e], "different sets with identical key")
            else:
                self.write("extras", e, len(units), ",".join(units))
                self.labels[e] = units
            self.blocks[key] = e
        return self.blocks[key]

    def history(self, ctx, layer):
        for old in sorted(ctx.existing):
            kind, target, n = ctx.assess[old]
            self.write(
                "historical",
                ctx.view,
                layer,
                old,
                len(ctx.db.groups[old]),
                n,
                len(ctx.existing[old]) - n,
                kind,
                target,
            )
        for old, k, *rest in sorted(ctx.cross, key=lambda x: (x[1], x[0])):
            self.write("crossings", ctx.view, layer, old, k, ctx.h.source[k], *rest)

    def claims(self, ctx, layer, number, condition):
        for k in sorted(condition.bounds):
            b = condition.bounds[k]
            displayed = sorted(ctx.display.get(k, ()))
            for old in displayed:
                m = condition.extra[old]
                ensure(not (b.low & ~m) and not (m & ~b.high), "old expression outside bounds")
            ensure(len(displayed) <= b.ways <= 1 << (b.high ^ b.low).bit_count(), "single-group bound")
            self.write(
                "claims",
                ctx.view,
                layer,
                number,
                k,
                ctx.h.source[k],
                len(ctx.h.groups[k]),
                ",".join(displayed),
                ",".join(sorted(ctx.block.get(k, ()))),
                b.first,
                b.last,
                b.low.bit_count(),
                b.high.bit_count(),
                (b.low ^ b.high).bit_count(),
                self.extra(ctx, b.low),
                self.extra(ctx, b.high),
                b.sizes,
                decimal(b.ways),
            )

    def record_tree(self, ctx, layer, consensus):
        tree, added = consensus
        name = f"{ctx.view}.{layer}.nwk"
        encoded = tree.newick().encode("ascii")
        self.trees[name] = sha256(encoded).hexdigest()
        if self.dest:
            (self.dest / "trees" / name).write_bytes(encoded)
        if self.compare:
            check_bytes(encoded, self.compare / "trees" / name)
        if ctx.view == DEFAULT:
            self.full[name] = encoded

        projection = {group: k for k, groups in ctx.display.items() for group in groups}
        projection.update(added)
        all_sets = {}
        for k in sorted(u for u in tree.pre[1:] if tree.children[u]):
            records = ctx.reg.expand(tree.descendants(k))
            if k in added:
                ensure(k == "tbg" + signature(records), "unique group identifier")
            else:
                ensure(records == ctx.db.groups[k], "historical members differ")
            ensure(self.codes.setdefault(k, records) == records, "branch ID collision")
            all_sets[k] = self.codes[k]
            self.write(
                "consensus",
                ctx.view,
                layer,
                k,
                tree.parent[k],
                "unique" if k in added else "old",
                projection.get(k, ""),
                len(records),
                tree.n(k),
            )
        return all_sets

    def across(self, model, layer, source, other, here, there):
        stats = Counter()
        first = {}
        for k in sorted(here):
            raw = here[k]
            witness = ("", "", "")
            n = 0
            if k in there:
                ensure(raw == there[k], "inconsistent full branch")
                state = "same"
            else:
                reason = other.obstruction(raw)
                if reason["status"] == "split_unit":
                    state = "split"
                    witness = reason["unit"], reason["inside"][0], reason["outside"][0]
                    n = reason["count"]
                    first.setdefault(state, [k, *witness])
                else:
                    state = reason["status"]
                    first.setdefault(state, k)
            stats[state] += 1
            self.write("registry", model, layer, source, k, state, n, *witness)
        return {"counts": dict(stats), "examples": first}

    def summarize(self, ctx, layer, policy, base, properties):
        example = properties.pop("example")
        if example:
            v, a, b, block = example
            ensure(not (ctx.h.groups[a] & ctx.h.groups[b]), "must be disjoint")
            self.witnesses.append(
                {
                    "view": ctx.view,
                    "layer": layer,
                    "policy": policy,
                    "level": v,
                    "target_a": a,
                    "node_a": ctx.h.source[a],
                    "target_b": b,
                    "node_b": ctx.h.source[b],
                    "common_block": block,
                }
            )
        row = {
            "view": ctx.view,
            "layer": layer,
            "policy": policy,
            "units": len(ctx.reg.units),
            "targets": len(ctx.h.groups),
            "crossed": base["crossed_targets"],
            "crossings": base["crossing_pairs"],
        }
        row.update(
            {k: v for k, v in properties.items() if k not in ("joint", "max_single", "joint_hash")}
        )
        row.update(
            joint_digits=len(properties["joint"]),
            free_digits=len(base["no_tree_conditions"]),
            max_single_digits=len(properties["max_single"]),
        )
        self.summaries.append(row)
        for k in ("root_fan", "largest_fan"):
            properties.pop(k, None)

    def finish(self, report):
        if self.compare:
            ensure(all(s.read(1) == b"" for s in self.streams.values()), "extra rows")
            ensure(
                {p.name for p in (self.compare / "trees").iterdir()} == set(self.trees),
                "extra or missing trees",
            )
        report["tables"] = {
            k: {"rows": self.counts[k] - 1, "sha256": h.hexdigest()} for k, h in self.hashes.items()
        }
        raw = certified_bytes(report)
        check_bytes(raw, ARCHIVE / "independent/raw.json")
        if self.dest:
            (self.dest / "raw.json").write_bytes(raw)
        if self.compare:
            check_bytes(raw, self.compare / "raw.json")
        # The smaller, human-readable tables live beside the two primary Newicks.
        fields = list(dict.fromkeys(k for r in self.summaries for k in r))
        files = self.full | {
            "summary.tsv": tsv(self.summaries, fields).encode(),
            "collisions.tsv": tsv(self.witnesses).encode(),
            "newick.json": certified_bytes(self.trees),
        }
        if self.dest:
            for k in ("summary.tsv", "collisions.tsv", "newick.json"):
                (self.dest / k).write_bytes(files[k])
        if self.compare:
            for k in ("summary.tsv", "collisions.tsv", "newick.json"):
                check_bytes(files[k], self.compare / k)
        return files


def constrained(a, b):
    """Every expression of a shared target in a is also a solution in b."""
    for k in a.keys() & b.keys():
        ensure(a[k].within(b[k]), "inconsistent condition change: " + k)


def order(n):
    return len(n), n


def resolve(db, view, targets, writer):
    info = {}
    spans = {}
    final = {}
    for layer, h in targets.items():
        ctx = Context(db, view, h)
        free = decimal((len(h.groups) + 1) ** len(ctx.leaves))
        info[layer] = base = {
            "relations": dict(Counter(v[0] for v in ctx.assess.values())),
            "crossed_targets": len(ctx.block),
            "crossing_pairs": len(ctx.cross),
            "no_tree_conditions": free,
        }
        writer.history(ctx, layer)
        for i, policy in enumerate(POLICIES, 1):
            condition = ctx.condition(policy)
            spans[layer, i] = condition.bounds
            writer.claims(ctx, layer, i, condition)
            tree = ctx.consensus(condition) if i == 2 else None
            if tree:
                final[layer] = writer.record_tree(ctx, layer, tree)
            stats = ctx.summary(policy, condition, tree)
            writer.summarize(ctx, layer, policy, base, stats)
            base[str(i)] = stats
        constrained(spans[layer, 1], spans[layer, 2])
        ensure(
            order("1") <= order(base["1"]["joint"]) <= order(base["2"]["joint"]) <= order(free),
            "bad joint count",
        )
    # Additional anchor requirements can force more historical crossings (1)
    # but also permit more exactly projected branches (2).
    constrained(spans["strict", 1], spans["working", 1])
    constrained(spans["working", 2], spans["strict", 2])
    ensure(final["strict"].items() <= final["working"].items(), "strict full sets not nested")
    return info, final


def execute(db, writer, progress=False):
    targets = {k: Target.load(k) for k in LAYERS}
    ensure(targets["strict"].groups.items() <= targets["working"].groups.items(), "anchor nesting")
    summary = {"views": {}, "between": {}}
    waiting = {}
    for view in VIEWS:
        policy, model = view.split("_", 1)
        report, trees = resolve(db, view, targets, writer)
        summary["views"][view] = report
        if progress:
            print(view, *(len(trees[k]) for k in LAYERS), flush=True)
        if policy == "previous":
            waiting[model] = trees
        elif model in FITS:
            before = waiting.pop(model)
            for layer in LAYERS:
                left, right = before[layer], trees[layer]
                summary["between"][model + "_" + layer] = {
                    "previous": writer.across(
                        model, layer, "previous", db.registrations["expanded"], left, right
                    ),
                    "expanded": writer.across(
                        model, layer, "expanded", db.registrations["previous"], right, left
                    ),
                }
    ensure(not waiting, "uncompared registrations")
    return writer.finish(summary)


def trace(query, ctx, policy, members=False):
    by_node = {v: k for k, v in ctx.h.source.items()}
    key = by_node.get(query, query)
    if key in ctx.h.groups:
        return ctx.lookup(key, policy, members)
    if key in ctx.existing:
        state, match, _ = ctx.assess[key]
        units = ctx.existing[key]
        result = {
            "version": VERSION,
            "historical_view": ctx.view,
            "condition": policy,
            "historical_id": key,
            "relation": state,
            "kept": key in ctx.kept(policy),
            "target": match,
            "node": ctx.h.source.get(match, ""),
            "units": len(units),
            "records": len(ctx.db.groups[key]),
            "conflicts": [
                {"id": k, "node": ctx.h.source[k], "shared": x, "old_only": z, "target_only": y}
                for old, k, x, z, y, *_ in ctx.cross
                if old == key
            ],
        }
        if members:
            result.update(unit_ids=sorted(units), record_ids=sorted(ctx.db.groups[key]))
        return result
    if key.startswith("tbg") and policy == "projected":
        _, added = ctx.consensus(ctx.condition(policy))
        if key in added:
            return ctx.lookup(added[key], policy, members)
    raise ValueError(f"{query} is absent from this view and target layer")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument(
        "query", nargs="?", help="G10 node, G25 clade or full record set (i10-, tbc or tbg)"
    )
    mode.add_argument(
        "--verify", action="store_true", help="recompute all tables and compare to the certificates"
    )
    mode.add_argument("--build", type=Path, metavar="NEW_DIR", help="rebuild the full release")
    mode.add_argument("--compare", type=Path, metavar="DIR", help="verify an unpacked release")
    mode.add_argument(
        "--newick", action="store_true", help="emit a conservative complete tree (projected only)"
    )
    parser.add_argument("--layer", choices=LAYERS, default="working")
    parser.add_argument("--condition", choices=POLICIES, default="projected")
    parser.add_argument("--view", choices=VIEWS, default=DEFAULT)
    parser.add_argument("--members", action="store_true")
    opts = parser.parse_args()
    if opts.newick and opts.condition != "projected":
        parser.error("only projected has a conservative tree")
    if opts.build and opts.build.exists():
        parser.error("use a new directory")
    if opts.compare and not opts.compare.is_dir():
        parser.error("supply an unpacked directory")
    db = Registry()
    if opts.query or opts.newick:
        ctx = Context(db, opts.view, Target.load(opts.layer))
        if opts.newick:
            print(ctx.consensus(ctx.condition(opts.condition))[0].newick(), end="")
        else:
            try:
                result = trace(opts.query, ctx, opts.condition, opts.members)
            except ValueError as error:
                parser.error(str(error))
            print(dump({"layer": opts.layer, **result}), end="")
        return
    with ExitStack() as stack:
        audit = Audit(stack, opts.build, opts.compare)
        outputs = execute(db, audit, True)
        if not opts.build:
            for k, v in outputs.items():
                check_bytes(v, STORED / k)
        print(
            VERSION,
            len(audit.summaries),
            "scenarios,",
            sum(audit.counts.values()) - len(COLUMNS),
            "rows compared with independent certificate.",
        )


if __name__ == "__main__":
    main()
