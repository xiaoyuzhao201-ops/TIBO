"""G55. Recover paired raw integers and exact worst-marker scores for every adverse case."""

import argparse
import io
from collections import defaultdict
from pathlib import Path

from study.g50.independent.count import CELL, QUESTIONS, STUDY, panels, require, rows
from study.g50.independent.grade import read_cells
from tibo.benchmark import deliver
from tibo.optional_scores import HALVES, classify
from tibo.systematics import rows as table

from .count import HERE
from .grade import decision

CASES = HERE / "cases"
MARKERS = [
    "case",
    "position",
    "locus",
    "e",
    "l",
    "r",
    "c",
    "d",
    "oA",
    "oB",
    "oC",
    "oU",
    "iA",
    "iB",
    "iC",
    "iU",
]


def issues():
    selected = defaultdict(lambda: defaultdict(dict))
    for r in rows(HERE / "adverse.tsv.gz"):
        key = r["node"], r["panel"]
        mode = r["view"], r["mode"]
        entries = selected[key][r["unit"]]
        require(mode not in entries, "duplicate adverse entry")
        entries[mode] = r
    require(len(selected) == 243 and sum(map(len, selected.values())) == 663, "adverse set")
    return selected


def read_group(tape, p, expected, index, node, width):
    values = []
    for q in QUESTIONS:
        entry = index[node, q]
        tape.seek(int(entry["offset"]))
        data, n = read_cells(tape, iter([entry]), expected, node, p, q, width)
        values.append(data)
    return n, values


def detail(case, j, n, data, width, markers, stream):
    entries = [[], [], [], []]
    require(n == len(markers), "marker number")
    for i, gene in enumerate(markers):
        offset = (i * width + j) * CELL.size
        o, irow = (CELL.unpack_from(v, offset) for v in data)
        e, a, c, d = o[:4]
        l, r, p, s = irow[:4]
        require(
            (e, a, c) == (p, l + r, s)
            and e <= 1
            and sum(o[4:]) == e * a * c * d
            and sum(irow[4:]) == e * l * r * c,
            "marker dimensions",
        )
        fields = case, i, gene, e, l, r, c, d, *o[4:], *irow[4:]
        stream.write("\t".join(map(str, fields)) + "\n")
        for q, raw in enumerate((o, irow)):
            if sum(raw[4:]):
                vote = (i, gene, raw[4:])
                entries[q].append(vote)
                if sum((irow, o)[q][4:]):
                    entries[2 + q].append(vote)
    return entries


def rebuild(cells):
    wanted = issues()
    expected = {(r["node"], r["panel"], r["question"]): r for r in rows(HERE / "ledger.tsv.gz")}
    layers = {
        k: {r["source"] for r in rows(STUDY / f"g37/results/{k}.tsv.gz") if not r["sample"]}
        for k in ("working", "strict")
    }
    loci = defaultdict(list)
    for r in rows(STUDY / "g40/counts/markers.tsv.gz"):
        part = loci[r["panel"]]
        require(len(part) == int(r["position"]), "marker order")
        part.append(r["locus"])
    buf = io.StringIO()
    buf.write("\t".join(MARKERS) + "\n")
    cases = []
    scores = []
    for p, _, groups, tips, _ in panels(complement=True):
        index = {(r["node"], r["question"]): r for r in table(cells / (p + ".tsv"))}
        with (cells / (p + ".bin.gz")).open("rb") as tape:
            for node, (_, _, _, units) in groups.items():
                focus = wanted.pop((node, p), None)
                if not focus:
                    continue
                count, raw = read_group(tape, p, expected, index, node, len(units))
                for u, conditions in sorted(focus.items()):
                    key = len(cases) + 1
                    first = next(iter(conditions.values()))
                    arm = first["arm"]
                    require(tips[u] == int(first["tip"]), "unexpected adverse leaf")
                    cases.append(
                        {
                            "case": key,
                            "node": node,
                            "panel": p,
                            "unit": u,
                            "tip": tips[u],
                            "arm": arm,
                            **{k: int(node in ids) for k, ids in layers.items()},
                        }
                    )
                    entries = detail(key, units.index(u), count, raw, len(units), loci[p], buf)
                    for a, view in enumerate(("own", "paired")):
                        ratings = []
                        for j, q in enumerate(QUESTIONS):
                            _, parts = classify(entries[2 * a + j])
                            ratings.append(tuple(v for r in parts for v in (r["n"], r["vote"])))
                            for subset, r in zip(HALVES, parts, strict=True):
                                scores.append(
                                    {
                                        "case": key,
                                        "view": view,
                                        "question": q,
                                        "subset": subset,
                                        **r,
                                    }
                                )
                        for mode in ("full", "split"):
                            verdict = decision(arm, *ratings, mode == "split")
                            row = conditions.get((view, mode))
                            if row is None:
                                require(
                                    verdict[0] in ("idle", "aligned"), "missed adverse condition"
                                )
                            else:
                                require(
                                    verdict == (row["status"], row["o"], row["i"])
                                    and [r[0] for r in ratings]
                                    == [int(row["n_o"]), int(row["n_i"])],
                                    "wrong adverse result",
                                )
    require(not wanted and len(cases) == 663 and len(scores) == 7956, "lost case")
    return {"markers.tsv.gz": buf.getvalue(), "cases": cases, "scores": scores}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cells", type=Path, required=True)
    p.add_argument("--out", type=Path)
    a = p.parse_args()
    print(deliver(a.out or CASES, rebuild(a.cells), a.out is None))
