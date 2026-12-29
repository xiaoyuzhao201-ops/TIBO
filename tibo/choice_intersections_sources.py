"""G56. Link seven-treatment conflict vertices to source votes, including non-local conflicts."""

from collections import defaultdict

from .boundary_input import STUDY
from .choice_intersections_input import archived
from .conflict_choices_sources import panels, triggers
from .early_decisions import source
from .sensitivity_results import PANELS
from .systematics import ensure, rows


def additional(design, out):
    """Explain the post hoc single intersection-only group without pooling vote totals."""
    extra = {(r["layer"], r["node"], r["id"]) for r in out["seven_additional"]}
    ensure(len(extra) == 1, "additional-group analysis is specific to this data")
    ((layer, node, group),) = extra
    claim = design.claims[layer][node]
    bands = [b for b in claim.bands if b]
    ensure(
        len(bands) == 1 and design.group(design.core(node) | claim.low) == group,
        "additional group has more than one optional stage or a different minimum",
    )
    blocks = bands[0]
    raw = {}
    for r in archived("groups.tsv.gz"):
        if r["layer"] != layer or r["node"] != node:
            continue
        key = r["panel"] if r["scope"] == "split" else "g40-all"
        choices = dict(zip(r["blocks"].split(","), r["requests"], strict=True))
        ensure(
            key not in raw
            and r["affected"] == "0"
            and set(choices) == blocks
            and set(choices.values()) <= {"O", "-"}
            and r["requests"].replace("-", "?") == r["deferred"],
            "an indirect or choice-dependent exclusion needs explicit review",
        )
        raw[key] = {b for b, a in choices.items() if a == "O"}
    labels = (*PANELS, "g40-all")
    ensure(
        set(raw) == set(labels) and set.union(*raw.values()) == blocks, "missing direct exclusions"
    )
    base = dict(layer=layer, node=node, id=group)
    for b in sorted(blocks):
        out["additional_blocks"].append(
            dict(
                base,
                block=b,
                units=",".join(sorted(design.blocks[b])),
                panels=",".join(k for k in labels if b in raw[k]),
            )
        )
    for mask in range(1, 1 << len(labels)):
        chosen = [k for j, k in enumerate(labels) if mask & (1 << j)]
        free = blocks - set.union(*(raw[p] for p in chosen))
        high = design.core(node) | claim.low | frozenset(u for b in free for u in design.blocks[b])
        out["additional_subsets"].append(
            dict(
                base,
                mask=mask,
                panels=",".join(chosen),
                free=len(free),
                ways=1 << len(free),
                high=design.group(high),
                free_blocks=",".join(sorted(free)),
            )
        )
    return {
        (
            layer,
            "all" if k == "g40-all" else "split",
            "g40" if k == "g40-all" else k,
            node,
            b,
            "out",
        ): b in raw[k]
        for b in blocks
        for k in labels
    }


def trace(design, out):
    expected = additional(design, out)
    targets = set(expected)
    for edge in out["whole_edges"]:
        for letter, side in (("a", "first"), ("b", "second")):
            n, b, act = edge[side].split("/")
            for p in filter(None, edge["sources_" + letter].split(",")):
                ensure(p in PANELS, "unknown split treatment")
                targets.add((edge["layer"], "split", p, n, b, act))
            if edge[side + "_whole"]:
                targets.add((edge["layer"], "all", "g40", n, b, act))
    wanted = {
        (n, u, "I" if act == "in" else "O")
        for _, _, _, n, b, act in targets
        for u in design.blocks[b]
    }
    votes = defaultdict(dict)
    for study in ("g40", "g41"):
        for r in rows(source(STUDY / study / "scores", "profiles.tsv.gz")):
            key = r["node"], r["unit"], r["question"]
            if key not in wanted:
                continue
            ensure(
                r["panel"] not in votes[key] and design.unit[r["record"]] == key[1],
                "ambiguous vote reference",
            )
            votes[key][r["panel"]] = r
    for layer, scope, p, n, b, act in sorted(targets):
        q = "I" if act == "in" else "O"
        made = False
        for u in sorted(design.blocks[b]):
            options = votes[n, u, q]
            for provider in panels(p):
                if provider not in options:
                    continue
                r = options[provider]
                good = triggers(r, scope)
                made |= good
                out["sources"].append(
                    dict(
                        layer=layer,
                        scope=scope,
                        panel=p,
                        node=n,
                        block=b,
                        action=act,
                        question=q,
                        unit=u,
                        provider=provider,
                        direct=int(good),
                        **{
                            k: r[k]
                            for k in ("record", "tip", "n", "vote", "n0", "half0", "n1", "half1")
                        },
                    )
                )
        ensure(
            made == expected.get((layer, scope, p, n, b, act), True),
            "source vote does not reproduce the target request",
        )
