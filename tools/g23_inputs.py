"""Extract the name-blind G23 comparison ledger from the full research corpus.

Write to a fresh directory. Both candidate and rival identifiers refer to source
trees, not to species names. No collection details or primary sequences are used.
"""
import argparse
from collections import Counter
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from tibo import ROOT
from tibo.systematics import DATA, rows, ensure, tsv, dump, check_file
from tibo.systematics.compare import Crossings, signature
from tibo.systematics.corroboration import FOLDER
from tibo.systematics.extent import _write
from tibo.systematics.inferred import numeric, criteria
from tibo.systematics.materials import STUDIES
from tibo.systematics.registrations import DIR, normalized, registered_inputs, match
from tibo.systematics.tree import Index

OLD = ROOT / "docs/research/145-disagreements.tsv"
MODES = ("same_unit", "literal_runs", "overlap")
TABLES = ("matrix", "matching", "comparisons", "candidates", "scaffold")


def controls(t, units, keys):
    literal = {r["kew4"]: r["nuclear"] for r in rows(FOLDER / "runs/pairs.tsv.gz")}
    for peer in STUDIES[1:]:
        overlap = match(keys["kew4"], keys[peer])
        strict = {r["kew4"]: r[peer] for r in units if r["kew4"] and r[peer]}
        ensure(strict.items() <= overlap.items(), "strict match beyond eligible overlap")
        yield peer, "same_unit", strict
        if peer == "nuclear":
            yield peer, "literal_runs", literal
        yield peer, "overlap", overlap


def all_matches(t, units, keys, decisions, ordinal):
    # Keep original G22 examples, even if a peer clade collapses to a chain.
    fixed = {(r["peer"], r["policy"], r["node"]): r for r in rows(OLD)
             if r["status"] == "conflict"}
    for peer, policy, pairs in controls(t, units, keys):
        rev = {v: k for k, v in pairs.items()}
        ensure(len(rev) == len(pairs) and pairs.keys() <= ordinal.keys(), "ambiguous alignment")
        other = {s: i for i, s in enumerate(t[peer].tips, 1)}
        common = dict(peer=peer, policy=policy)
        for k, v in sorted(pairs.items()):
            yield "matching", dict(**common, left=ordinal[k], right=other[v], peer_sample=v)

        groups = t[peer].projected_splits(rev)
        index = Crossings(groups)
        roster = frozenset(pairs)
        for r in decisions:
            if r["local"] != "1":
                continue
            node = r["node"]
            inside = frozenset(t["kew4"].descendants(node)) & roster
            conflicts = index.conflicts(inside) if 1 < len(inside) < len(roster) else {}
            if policy == "overlap":
                ensure(bool(conflicts) == (r["tree_" + peer] == "conflict"), "G22 crossing mismatch")
            for alt, chain in sorted(conflicts.items(), key=lambda p: p[1][0]):
                # A = X+Z; published B = X+Y. One tip per region determines
                # a quartet that separates the competing groups, if D exists.
                x, z, y = inside & alt, inside - alt, alt - inside
                d = roster - (inside | alt)
                ensure(x and z and y, "not a crossing")
                key = peer, policy, node
                old = fixed.get(key)
                selected = [("all", (), ())]
                if old and old["branch"] in chain:
                    fixed.pop(key)
                    triplet = (old["sample_x"], old["sample_z"], old["sample_y"])
                    ensure(all(s in group for s, group in zip(triplet, (x, z, y))),
                           "fixed sample is in the wrong region")
                    ensure([pairs[s] for s in triplet] == [old[b] for b in ("inside", "other", "outside")],
                           "fixed pairing changed")
                    selected.append(("three", triplet, (inside | alt) - set(triplet)))
                for kind, fix, excluded in selected:
                    ref = "g23-" + signature([peer, policy, node, chain[0], kind])
                    def listed(members):
                        return ",".join(map(str, sorted(ordinal[k] for k in members)))
                    arms = [(s,) for s in fix] if fix else (x, z, y)
                    yield "comparisons", dict(test=ref, **common, node=node, branch=chain[0],
                                              projected=",".join(chain), kind=kind, n=len(pairs),
                                              x=len(arms[0]), z=len(arms[1]), y=len(arms[2]), d=len(d),
                                              witness=old["branch"] if fix else "")
                    yield "matrix", dict(test=ref, x=listed(arms[0]), z=listed(arms[1]),
                                         y=listed(arms[2]), exclude=listed(excluded))
    ensure(not fixed, "a preselected witness was lost")


def build(out):
    out.mkdir(parents=True, exist_ok=False)
    trees, keys, _, _, _ = normalized(registered_inputs(numeric()), "expanded")
    anchors = trees["kew4"]
    order = Index(rows(DATA / "kew4/kew4.tsv.gz")).tips
    ordinal = {s: i for i, s in enumerate(order, 1)}
    ids = {r["sample"]: r["id"] for r in rows(DATA / "reference/registry4.tsv.gz")}
    ensure(ordinal.keys() == ids.keys() == anchors.leaf.keys(), "wrong Kew basis")
    units = list(rows(DIR / "expanded/extent/units.tsv.gz"))
    decisions = list(rows(FOLDER / "results/decisions.tsv.gz"))
    scores = dict(criteria(anchors))
    expected = {r["node"]: r["id"] for r in decisions}
    tables = {name: [] for name in TABLES}
    for r in decisions:
        value = scores.pop(r["node"])
        ensure(r["gate"] == value["local_gate"], "first screen changed")
        tables["candidates"].append(dict(r, **{s: value[s] for s in (
            "gcf", "pooled_q_ab", "min_without_one", "starts", "passing_starts",
            "matching_sides", "forced", "halves", "tenths")}))
    ensure(not scores, "incomplete branch ledger")
    for node in anchors.pre:
        tip = anchors.records[node]["sample"]
        label = ids[tip] if tip else "tbc" + signature(ids[s] for s in anchors.descendants(node))
        if not tip and node != anchors.root:
            ensure(label == expected[node], "G10 identity mismatch")
        tables["scaffold"].append(dict(node=node, parent=anchors.parent[node], sample=tip,
                                        left=ordinal.get(tip, ""), id=label))
    for file, row in all_matches(trees, units, keys, decisions, ordinal):
        tables[file].append(row)
    manifest = {}
    for name in TABLES:
        dest = out / (name + ".tsv.gz")
        _write(dest, tsv(tables[name]))
        manifest[dest.name] = dict(count=len(tables[name]), sha256=check_file(dest))
    (out / "manifest.json").write_text(dump(manifest), encoding="utf-8")
    print(Counter((r["peer"], r["policy"], r["kind"]) for r in tables["comparisons"]))
    print(dump(manifest))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output", type=Path)
    build(p.parse_args().output)
