"""Connect every conflicting requirement to all units of the original G28 block."""

from collections import defaultdict

from study.g40.constraints.history import check, read

ORIGINAL = ("z24-loci", "onekp-loci", "chen-loci")


def panels(panel):
    if panel == "g40":
        return ORIGINAL
    updated = tuple(
        panel if p.split("-")[0] == panel.split("-")[0] else p for p in ORIGINAL
    )
    check(panel in updated, ("unknown alternate", panel))
    return updated


def triggers(row, scope):
    v = row["vote"]
    return v in ("B", "C") and (scope == "all" or v == row["half0"] == row["half1"])


def sources(u, graph):
    wanted = set()
    for case, r in graph:
        for x in u.blocks[r[1]]:
            wanted.add((r[0], x, "I" if r[2] == "in" else "O"))
    found = defaultdict(dict)
    for folder in ("g40", "g41"):
        for row in read(u.study / f"{folder}/scores/profiles.tsv.gz"):
            k = row["node"], row["unit"], row["question"]
            if k not in wanted:
                continue
            p = row["panel"]
            check(
                p not in found[k] and u.unit[row["record"]] == k[1],
                "duplicate or mislabeled source",
            )
            found[k][p] = row
    for case, r in sorted(graph):
        panel, _layer, scope = case
        k, b, a = r
        question = "I" if a == "in" else "O"
        direct = 0
        for unit in sorted(u.blocks[b]):
            options = found[k, unit, question]
            relevant = [options[p] for p in panels(panel) if p in options]
            any_direct = any(triggers(row, scope) for row in relevant)
            direct += int(any_direct)
            prefix = (*case, *r, question, unit, int(any_direct))
            if not relevant:
                yield (*prefix, "no_study_material", *[""] * 9)
            for row in relevant:
                yield (
                    *prefix,
                    "direct" if triggers(row, scope) else "not_triggered",
                    *(
                        row[f]
                        for f in (
                            "panel",
                            "record",
                            "tip",
                            "n",
                            "vote",
                            "n0",
                            "half0",
                            "n1",
                            "half1",
                        )
                    ),
                )
        check(direct > 0, ("untraceable requirement", case, r))
