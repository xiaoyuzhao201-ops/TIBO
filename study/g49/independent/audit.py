"""Rebuild G49 blocks and global intervals independently, including failing cases."""

import argparse
from collections import Counter
from pathlib import Path

from study.g40.constraints.audit import baseline
from study.g40.constraints.history import LAYERS, Universe, check, read, verified
from study.g40.constraints.storage import Tables, destination, digest
from study.g41.constraints.audit import FOCUS, PANELS
from study.g42.independent.positions import ROOT_ID
from tibo.study_removal import full_reference

from .logic import ZERO, Family
from .merge import collect, merged, order, points, verify

HERE = Path(__file__).resolve().parent
COLUMNS = (
    "treatment layer panel position locus requests conflicts deferred forced_in "
    "forced_out open newly_unique variables_sha256 new_sha256"
)


def projected(study, layer, whole):
    """Test the G39 minimum and reference identities from G43 and G45."""
    target = whole.frame.targets[FOCUS]
    name, members, n = whole.members(FOCUS, target.low)
    check(
        (name, len(members), n) == (ROOT_ID, 362, 576)
        and members
        == {
            r["unit"]
            for r in read(study / "g29/trees/nodes.tsv.gz")
            if r["view"] == "g28_" + layer and r["unit"]
        },
        "G39 root",
    )
    paired = sorted(
        {
            (r["node"], r["block"])
            for r in read(study / "g43/results/blocks.tsv")
            if r["window"] == "native" and r["conflict"] == "1"
        }
    )
    branches = {
        r["node"]: r["group"]
        for r in read(study / "g45/results/branches.tsv")
        if r["node"] in {"i10-n00124", "i10-n00092"}
    }
    check(len(paired) == 3 and len(branches) == 2, "control coverage")
    return paired, branches


def boundary(m, flips, additions, losses):
    """Fresh upward and downward passes for a nonseparable counterexample."""
    _, raw, added = m.solve(flips)
    check(added == additions, "changed cached memberships")
    solved = m.explicit(flips, raw, added)
    for k, reference in sorted(losses):
        lo, hi = solved.lower[k], solved.upper[k]
        low, a, _ = m.whole.members(k, lo)
        high, b, _ = m.whole.members(k, hi)
        check(a < b and len(hi - lo) == 1 and high == reference, "unexpected loss")
        yield k, reference, low, high, len(a), len(b), next(iter(hi - lo))


def compare(study, tables, conflicts, losses):
    result = study / "g49/results"
    verified(result, "solutions.tsv.gz", "conflicts.tsv.gz", "interaction.tsv.gz")
    check(
        tables.manifest[0][2] == digest(result / "solutions.tsv.gz"), "main solutions"
    )
    expected = {}
    for r in read(result / "conflicts.tsv.gz"):
        key = tuple(r.values())[:8]
        mask = int(r["mask"], 16)
        check(key not in expected and mask.bit_count() == int(r["cases"]), "pair mask")
        expected[key] = mask
    check(expected == conflicts, "main conflicts")
    original = Counter(
        (
            r["treatment"],
            r["layer"],
            r["panel"],
            r["position"],
            r["locus"],
            r["hard_feasible"],
            r["node"],
            r["original"],
            r["low"],
            r["high"],
        )
        for r in read(result / "interaction.tsv.gz")
    )
    check(original == Counter(tuple(map(str, v[:10])) for v in losses), "main losses")


def evaluate(study, tables, u, labels):
    units = {x: b for b, others in u.blocks.items() for x in others}
    models = {layer: baseline(u, layer)[0] for layer in LAYERS}
    controls = {layer: projected(study, layer, m) for layer, m in models.items()}
    parts = collect(study, units, labels)
    cases = points(labels)
    changes, output, summary, failures, losses = [], [], [], [], []
    conflicts = Counter()
    reference = {
        (r["layer"], r["panel"], int(r["position"]), r["locus"]): tuple(r.values())[4:]
        for r in read(study / "g47/independent/solutions.tsv.gz")
    }
    old = full_reference(study)
    no_deletion = {
        (p, l): old[p, l, "split" if l == "strict" else "split_deferred"]
        for p in PANELS
        for l in LAYERS
    }
    six = {
        l: set.intersection(*(set(no_deletion[p, l].items()) for p in PANELS))
        for l in LAYERS
    }
    single = {l: set(no_deletion["g40", l].items()) for l in LAYERS}
    stable = {l: six[l].copy() for l in LAYERS}
    for p in PANELS:
        original, edits, rows = merged(study, p, parts, labels)
        changes.extend(rows)
        for layer, whole in models.items():
            paired, branches = controls[layer]
            m = Family(whole, original[layer], edits[layer])
            stats = Counter()
            for index, point in enumerate(cases):
                row, added, legacy = m.report(edits[layer], point, replay=point == ZERO)
                if point == ZERO:
                    check(added == no_deletion[p, layer], "G41 baseline")
                if p == "g40":
                    expected = reference.pop((layer, *point))
                    check(
                        tuple(map(str, (*row[:-2], legacy, row[-1]))) == expected,
                        ("G47 control", layer, point),
                    )
                    single[layer].intersection_update(added.items())
                stable[layer].intersection_update(added.items())
                prefix = p, layer, *point
                output.append((*prefix, *row))
                flips = frozenset(edits[layer].get(point, ()))
                _, edges, blocked = m.active(flips)
                check((len(edges), len(blocked)) == row[1:3], "conflict counts")
                stats["feasible"] += int(not edges)
                for a, b in sorted(edges):
                    conflicts[p, layer, *a, *b] |= 1 << index
                    if layer == "strict":
                        failures.append((*prefix, *a, *b, *m.edges[a, b]))
                for k, b in paired:
                    active = all(
                        ((k, b, act) in m.raw) ^ ((k, b, act) in flips)
                        for act in ("in", "out")
                    )
                    if active:
                        check(((k, b, "in"), (k, b, "out")) in edges, "missing G43")
                        stats[k] += 1
                for k, id_ in branches.items():
                    stats[k] += int(added.get(k) == id_)
                lost = (single[layer] & six[layer]) - added.items()
                if lost or (layer == "strict" and edges):
                    stats["replays"] += 1
                    for event in boundary(m, flips, added, lost):
                        losses.append((*prefix, int(not edges), *event))
            summary.append(
                (
                    p,
                    layer,
                    len(cases),
                    stats["feasible"],
                    len(m.memo),
                    stats["replays"],
                    *(stats[k] for k, b in paired),
                    *(stats[k] for k in ("i10-n00124", "i10-n00092")),
                )
            )
            print("global checks", summary[-1], flush=True)
            whole.cache.clear()
    check(not reference, "unused G47 conditions")
    verify(changes, study)
    tables.table("solutions.tsv.gz", COLUMNS, output)
    tables.table(
        "controls.tsv",
        "treatment layer cases hard_feasible distinct_requests replayed "
        "both00496 both08258 both08415 exact00124 exact00092",
        summary,
    )
    tables.table(
        "strict_conflicts.tsv.gz",
        "treatment layer panel position locus node block action other_node other_block "
        "other_action cause meeting meeting_block",
        failures,
    )
    tables.table(
        "losses.tsv.gz",
        "treatment layer panel position locus hard_feasible node previous low high "
        "min_units max_units open_block",
        losses,
    )
    tables.table(
        "intersections.tsv",
        "layer six single both joint",
        [
            (l, len(six[l]), len(single[l]), len(single[l] & six[l]), len(stable[l]))
            for l in LAYERS
        ],
    )
    compare(study, tables, conflicts, losses)
    return failures, losses


def run(study, out, cells, alternates):
    from .thresholds import inspect

    destination(out)
    files = Tables(HERE, out)
    u = Universe(study)
    labels = order(study)
    failures, losses = evaluate(study, files, u, labels)
    inspect(study, files, labels, failures, losses, cells, alternates)
    files.table("logic_manifest.tsv", "file rows sha256", files.manifest.copy())


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--study", type=Path, default=HERE.parents[1])
    cli.add_argument("--out", type=Path)
    cli.add_argument("--cells", type=Path)
    cli.add_argument("--alternates", type=Path)
    args = cli.parse_args()
    run(args.study, args.out, args.cells, args.alternates)
