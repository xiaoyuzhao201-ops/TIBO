"""Independent G41 block constraints and panel comparisons, reusing the G40 solver."""

import argparse
from collections import Counter
from pathlib import Path

from study.g40.constraints.audit import OMIT, baseline, write_case
from study.g40.constraints.history import LAYERS, Universe, check
from study.g40.constraints.solver import POLICIES
from study.g40.constraints.storage import Tables, destination

HERE = Path(__file__).resolve().parent
PANELS = (
    "g40",
    "z24-retained",
    "z24-contracted",
    "z24-raw",
    "onekp-uncontracted",
    "chen-contracted",
)
SCOPES = POLICIES[1:4]
FOCUS = "i10-n00065"


def focus(whole, res):
    """An arbitrary legal choice between the two extrema extends to this tree.

    Take the upper bounds on its proper ancestors, the lower bounds elsewhere.
    The solver has checked both extrema and the sibling disjointness invariant.
    """
    if res.conflicts:
        return ("",) * 9
    t = whole.frame.targets[FOCUS]
    lo, hi = res.lower[FOCUS], res.upper[FOCUS]
    small, m, _ = whole.members(FOCUS, lo)
    large, n, _ = whole.members(FOCUS, hi)
    initial, base, _ = whole.members(FOCUS, t.low)
    check(
        len(base) == 362 and initial == "tbg9001cf3c9c7a34b7321b" and base <= m,
        "G29 scope changed",
    )
    free = hi - lo
    ways = 1 + sum((1 << len(free.intersection(row))) - 1 for _, row in t.bands)
    check((ways == 1) == (m == n), "focus count")
    return (
        int(m == base),
        ways,
        len(m),
        len(n),
        small,
        large,
        ",".join(sorted(free)),
        ",".join(sorted(m - base)),
        ",".join(sorted(n - m)),
    )


def changes(weaker, stronger):
    """Every previously accepted, now suspended demand has a newly conflicting partner."""
    start = weaker["split_deferred"]
    end = stronger["split_deferred"]
    if not weaker["split"] < stronger["split"]:
        return
    for old in sorted(start - end):
        partners = set()
        for pair in stronger["pairs"]:
            if old in pair:
                partners.update(set(pair) - {old})
        check(
            partners and partners <= stronger["split"] - weaker["split"],
            ("no new explanation", old),
        )
        for new in sorted(partners):
            pair = tuple(sorted((old, new)))
            yield (*old, *new, *stronger["pairs"][pair])


def run(study, output, compact):
    destination(output)
    files = Tables(HERE / "results", output)
    u = Universe(study)
    models = {layer: baseline(u, layer) for layer in LAYERS}
    seen = {}
    target_rows = []
    altered = []
    causes = []
    transitions = []
    transition_counts = []
    for panel in PANELS:
        path = (
            study / "g40/scores/blocks.tsv.gz"
            if panel == "g40"
            else study / f"g41/scores/{panel}.blocks.tsv.gz"
        )
        folder = output / panel if output else None
        destination(folder)
        local = Tables(HERE / "results" / panel, folder, OMIT if compact else ())
        active = {layer: {} for layer in LAYERS}

        def observe(layer, policy, res, whole, panel=panel, active=active):
            target_rows.append(
                (panel, layer, policy, int(not res.conflicts), *focus(whole, res))
            )
            active[layer][policy] = res.active
            if policy == "split":
                active[layer]["pairs"] = res.conflicts
            # Store only the actual unique IDs for unlocked targets. Missing
            # on a feasible tree means still variable. Infeasibility is None.
            now = (
                None
                if res.conflicts
                else {
                    k: whole.members(k, res.lower[k])[0]
                    for k, t in whole.frame.targets.items()
                    if t.ways > 1 and res.lower[k] == res.upper[k]
                }
            )
            seen[panel, layer, policy] = now
            if panel == "g40":
                return
            ref = seen["g40", layer, policy]
            if ref is None or now is None:
                transition_counts.append(
                    (
                        panel,
                        layer,
                        policy,
                        int(ref is not None),
                        int(now is not None),
                        "",
                        "",
                        "",
                        "",
                    )
                )
                return
            tally = Counter()
            for node in sorted(ref.keys() | now.keys()):
                x, y = ref.get(node, ""), now.get(node, "")
                kind = (
                    "same"
                    if x == y
                    else "different"
                    if x and y
                    else "lost_unique"
                    if x
                    else "new_unique"
                )
                tally[kind] += 1
                if kind != "same":
                    transitions.append((panel, layer, policy, node, kind, x, y))
            transition_counts.append(
                (
                    panel,
                    layer,
                    policy,
                    1,
                    1,
                    *[
                        tally[k]
                        for k in ("same", "different", "lost_unique", "new_unique")
                    ],
                )
            )

        write_case(models, path, local, observe)
        if panel == "g40":
            base = active
            continue
        for layer in LAYERS:
            before, after = base[layer], active[layer]
            for policy in SCOPES:
                a, b = before[policy], after[policy]
                for literal in sorted(a ^ b):
                    altered.append(
                        (
                            panel,
                            layer,
                            policy,
                            *literal,
                            int(literal in a),
                            int(literal in b),
                        )
                    )
            for weak, strong, x, y in [
                ("g40", panel, before, after),
                (panel, "g40", after, before),
            ]:
                for row in changes(x, y):
                    causes.append((layer, weak, strong, *row))

    retained = []
    summary = []
    for layer in LAYERS:
        for policy in SCOPES:
            all_six = [seen[k, layer, policy] for k in PANELS]
            count = sum(v is not None for v in all_six)
            locked = sum(t.ways == 1 for t in models[layer][0].frame.targets.values())
            if count != len(PANELS):
                summary.append((layer, policy, count, locked, "", "", "", ""))
                continue
            common = set.intersection(*(set(x.items()) for x in all_six))
            everywhere = set.intersection(*(set(x) for x in all_six))
            any_node = set.union(*(set(x) for x in all_six))
            summary.append(
                (
                    layer,
                    policy,
                    count,
                    locked,
                    len(all_six[0]),
                    len(any_node),
                    len(everywhere),
                    len(common),
                )
            )
            retained.extend((layer, policy, *pair) for pair in sorted(common))

    files.table(
        "focus.tsv",
        "panel layer policy feasible original_362 ways min_units max_units low high variable_blocks forced_extras optional_extras",
        target_rows,
    )
    files.table(
        "transition_summary.tsv",
        "panel layer policy base_feasible feasible same different lost_unique new_unique",
        transition_counts,
    )
    files.table(
        "transitions.tsv.gz",
        "panel layer policy node transition base_id id",
        transitions,
    )
    files.table(
        "demands.tsv.gz",
        "panel layer policy node block action base_active active",
        altered,
    )
    files.table(
        "deferrals.tsv",
        "layer weaker stronger node block action new_node new_block new_action cause meeting_node meeting_block",
        causes,
    )
    files.table(
        "summary.tsv",
        "layer policy feasible_panels locked base_new any_new always_unique always_identical",
        summary,
    )
    files.table("stable.tsv.gz", "layer policy node id", retained)
    files.table("manifest.tsv", "file rows sha256", files.manifest.copy())


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--study", type=Path, default=HERE.parents[1])
    p.add_argument("--out", type=Path)
    p.add_argument("--compact", action="store_true")
    args = p.parse_args()
    run(args.study, args.out, args.compact or args.out is None)
