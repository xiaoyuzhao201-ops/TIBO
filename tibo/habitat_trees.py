"""G29. Induced rooted trees with explicit material, coding scope and suppressed path lengths."""

import argparse
import gzip
import json
from collections import defaultdict
from hashlib import sha256
from pathlib import Path

from . import ROOT
from .benchmark import deliver
from .extensions import LAYERS, Context, Target
from .placements import Positions
from .registry import VIEWS, Registry, hierarchy
from .systematics import dump, ensure, rows, tsv
from .systematics.compare import signature
from .systematics.tree import Index

HOME = ROOT / "study/g29"
TREES = HOME / "trees"
VERSION = "g20261227.29"
FOCUS = "tbg9001cf3c9c7a34b7321b"
PAIRS = ("tbm014958", "tbm009509")
EELGRASS = "tbm014968"
PRIMARY = ("g27_working", "g27_strict", "g28_working", "g28_strict")
PROVIDERS = ("kew4", "nuclear", "chen", "onekp")


def published(db, name):
    path = ROOT / f"site/data/{name}.json.gz"
    records = json.loads(gzip.decompress(path.read_bytes()))["rows"]
    emitted = []
    for i, (parent, node, sample, *_) in enumerate(records):
        ensure(-1 <= parent < i and (parent == -1) == (i == 0), "published parent not in preorder")
        emitted.append(
            {
                "id": node,
                "parent": records[parent][1] if parent >= 0 else "",
                "sample": db.samples[sample] if sample else "",
            }
        )
    original = Index(emitted)
    ensure(
        original.leaf.keys() == {k for k, v in db.records.items() if v["study"] == name},
        "published record coverage",
    )
    if name == "chen":
        # Use only the clades certified against the archived species tree.
        from study.marine_ready.verify import parse

        tips, groups = parse((ROOT / "study/marine_ready/chen91.nwk").read_bytes())
        ensure(
            tips == original.leaf.keys()
            and groups
            == {frozenset(original.descendants(k)) for k in original.pre if original.children[k]},
            "Chen archive differs",
        )
    return original


def lowest(pos):
    """Build one simultaneous lower-bound witness. It is never used as the unique-membership tree."""
    groups = {}
    for k, r in pos.data.items():
        if r["status"] == "none":
            continue
        low = pos.bands(r)[0][0]
        units = {pos.units[x] for x in pos.h.groups[k]} | pos.expand(low)
        ensure(
            pos.identify(units, False)["id"] == r["low"] and r["low"] not in groups,
            "minimum membership ID",
        )
        groups[r["low"]] = units
    return Index(hierarchy("tbg" + signature(pos.units), pos.reg, groups))


def sources(db):
    """Tree, terminal interpretation, coding treatment, human-readable source key."""
    for name in PROVIDERS:
        yield name, published(db, name), name, False, "published"
    base = Index(
        {"id": r["node"], "parent": r["parent"], "sample": r["id"] if r["sample"] else ""}
        for r in rows(ROOT / "study/g23/inputs/scaffold.tsv.gz")
    )
    yield "g10", base, "kew4", False, "locus_fit"
    for stage in ("g23", "g24", "g25", "g27"):
        for layer in LAYERS:
            level = "challenged" if stage == "g23" and layer == "strict" else layer
            sub = "g27/g25" if stage == "g27" else stage
            tree = Index(rows(ROOT / f"study/{sub}/results/{level}.tsv.gz"))
            ensure(tree.leaf.keys() == db.anchors, "anchor tree tips")
            yield f"{stage}_{level}", tree, "kew4", False, "anchor"
            if stage == "g27":
                yield f"g27_{level}_linked", tree, "kew4", True, "anchor"
    for view in VIEWS:
        yield view, db.tree(view), db.registration(view).name, False, "historical"
    for layer in LAYERS:
        ctx = Context(db, "expanded_joint", Target.load(layer))
        full, _ = ctx.consensus(ctx.condition("projected"))
        ensure(
            full.newick()
            == (ROOT / f"study/g26/results/expanded_joint.{layer}.nwk").read_text(encoding="ascii"),
            "G26 displayed groups",
        )
        yield f"g26_{layer}", full, "expanded", False, "one_history"
        pos = Positions(layer)
        unique = Index(rows(ROOT / f"study/g28/results/{layer}.tsv.gz"))
        ensure(unique.leaf.keys() == pos.reg.keys(), "unique tree tips")
        yield f"g28_{layer}", unique, "g27", False, "unique"
        yield f"g28_{layer}_min", lowest(pos), "g27", False, "minimal_witness"


def encode(partition, focus, policy, linked):
    """Material IDs are tree leaves. Only 'coding' may bring in a linked label."""
    units = defaultdict(set)
    linked_members = {}
    for k, r in focus.items():
        if policy in PROVIDERS:
            if policy != r["study"]:
                continue
            u = k
        else:
            u = r[policy]
        units[u].add(k)
    if linked:
        ensure(policy == "kew4", "link only on the Kew tree")
        for k in units:
            linked_members[k] = set(partition.units[focus[k]["g27"]])
        ensure(
            all(g <= focus.keys() and k in g for k, g in linked_members.items()), "wrong linked labels"
        )
    return units, linked_members if linked else units


def induce(name, t, units, coding, policy, linked, kind):
    tips = frozenset(units)
    ensure(len(tips) > 1 and tips <= t.leaf.keys(), "missed terminal")
    root = t.mrca(tips)
    outside = t.n(root) - len(tips)
    # Work back from actual selected tips. Keep source node IDs and every
    # path length even though the main comparison suppresses unary paths.
    leaf = {t.leaf[u]: u for u in tips}
    current = {}
    parent = {}
    clades = {}
    for k in reversed(t.pre):
        if k in leaf:
            current[k] = k
            clades[k] = frozenset([leaf[k]])
            continue
        selected = [current[c] for c in t.children[k] if c in current]
        if len(selected) == 1:
            current[k] = selected[0]
        elif len(selected) > 1:
            current[k] = k
            clades[k] = frozenset().union(*(clades[c] for c in selected))
            for c in selected:
                parent[c] = k
    ensure(clades[root] == tips and len(parent) + 1 == len(clades), "invalid induced root")
    ids = {k: leaf.get(k, "a29-" + signature(v)) for k, v in clades.items()}
    ensure(len(set(ids.values())) == len(ids), "membership ID collision")
    output = []
    for k in t.pre:
        if k not in ids:
            continue
        u = leaf.get(k, "")
        distance = 0 if k == root else t.depth[k] - t.depth[parent[k]]
        output.append(
            {
                "view": name,
                "id": ids[k],
                "parent": "" if k == root else ids[parent[k]],
                "unit": u,
                "records": ",".join(sorted(units[u])) if u else "",
                "coding": ",".join(sorted(coding[u])) if u else "",
                "origin": k,
                "steps": distance,
            }
        )
    reduced = Index(dict(r, sample=r["unit"]) for r in output)
    ensure(
        all(set(reduced.descendants(ids[k])) == v for k, v in clades.items()), "induced clade mismatch"
    )
    # Check all source splits against the induced tree, including duplicates
    # after pruning. This also detects accidental insertion of an old clade.
    direct = {frozenset(tips.intersection(t.descendants(k))) for k in current}
    ensure(direct == set(clades.values()), "lost projected group")
    mixed = [k for k in t.children[root] if k in current and t.n(k) > len(clades[current[k]])]
    witness = {}
    if mixed:
        f = mixed[0]
        below = set(t.descendants(f))
        witness = {
            "branch": f,
            "inside": min(below & tips),
            "outside": min(below - tips),
            "other": min(tips - below),
        }
    raw = set().union(*units.values())
    ensure(
        len(raw) == sum(map(len, units.values()))
        and len(set().union(*coding.values())) == sum(map(len, coding.values())),
        "repeated material",
    )
    stats = dict(
        view=name,
        kind=kind,
        policy=policy,
        linked=int(linked),
        full=len(t.leaf),
        units=len(tips),
        records=len(raw),
        coding=sum(map(len, coding.values())),
        material="tbg" + signature(raw),
        mrca=root,
        outside_count=outside,
        boundary="crossing" if mixed else "compatible" if outside else "exact",
        groups=len(parent) - len(tips),
        root_degree=len(reduced.children[reduced.root]),
        largest_degree=max(map(len, reduced.children.values())),
        suppressed=sum(int(r["steps"]) - 1 for r in output[1:]),
        topology=sha256("\n".join(sorted(ids.values())).encode()).hexdigest(),
        **{field: witness.get(field, "") for field in ("branch", "inside", "outside", "other")},
    )
    return output, stats


def prepare():
    from study.marine_inputs.inputs import registry

    focus = registry(ROOT)
    db = Registry()
    ensure(
        set(focus) == db.groups[FOCUS] and set(PAIRS + (EELGRASS,)) <= focus.keys(), "study boundary"
    )
    reg = db.registrations["expanded"]
    ensure(all(r["expanded"] == r["g27"] for r in focus.values()), "unexpected G27 change")
    out = []
    info = []
    for name, tree, policy, linked, kind in sources(db):
        units, coding = encode(reg, focus, policy, linked)
        if policy not in PROVIDERS:
            ensure(
                db.registrations["expanded" if policy == "g27" else policy].exact(focus.keys())
                == units.keys(),
                "partial unit",
            )
        record, stats = induce(name, tree, units, coding, policy, linked, kind)
        out.extend(record)
        info.append(stats)
    ensure(len(info) == len({r["view"] for r in info}) == 39, "expected tree treatments")
    meta = {
        "version": VERSION,
        "focus": FOCUS,
        "views": len(info),
        "topologies": len({r["topology"] for r in info}),
        "primary": list(PRIMARY),
        "records": len(focus),
        "nodes": len(out),
    }
    return {"nodes": out, "views.tsv": tsv(info), "summary.json": dump(meta)}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    choice = p.add_mutually_exclusive_group(required=True)
    choice.add_argument("--verify", action="store_true")
    choice.add_argument("--build", type=Path)
    a = p.parse_args()
    deliver(a.build or TREES, prepare(), a.verify)
    print(VERSION, "39 views", "verified" if a.verify else "created")


if __name__ == "__main__":
    main()
