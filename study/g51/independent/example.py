"""Read a G51 witness by original record or run and print its complete Newick."""

import argparse
import json
import sys
from collections import defaultdict
from functools import cache
from pathlib import Path
from types import SimpleNamespace

from study.g40.constraints.history import check, read
from study.g40.constraints.storage import digest
from study.g42.independent.compare import fixed, parse
from study.g42.independent.positions import labels

from .audit import HERE, registration
from .branch import inserted
from .replay import (
    BLOCK,
    LABELS,
    RECORD,
    TREATMENTS,
    UNIT,
    decode,
    describe,
    graph,
    newick,
)


@cache
def get_front(a, b):
    return tuple(
        tuple(tuple(map(int, p.split(","))) for p in v.split("|")) for v in (a, b)
    )


def value(front, root, gain, loss):
    check(root in ("0", "1", "free") and gain > 0 and loss > 0, "invalid costs")
    by = defaultdict(list)
    for i in (0, 1):
        if root != "free" and i != int(root):
            continue
        for g, l in front[i]:
            by[g * gain + l * loss].append(f"{i},{g},{l}")
    least = min(by)
    return str(least), "|".join(by[least])


def check_archive(directory):
    for r in read(directory / "manifest.tsv"):
        check(digest(directory / r["file"]) == r["sha256"], ("digest", r["file"]))


def skeleton(study, panel, layer):
    folder = study / "g42/independent/structure"

    def rows(name):
        return [
            r
            for r in read(folder / (name + ".tsv.gz"))
            if (r["panel"], r["layer"]) == (panel, layer)
        ]

    parent = {r["node"]: r["parent"] or None for r in rows("targets")}
    anchors = {r["unit"]: r["parent"] for r in rows("anchors")}
    blocks = rows("blocks")
    check(len(anchors) == 301 and len(blocks) == 48, "incomplete G42 structure")
    return SimpleNamespace(
        nodes=tuple(parent),
        parent=parent,
        anchors=anchors,
        blocks={r["block"]: tuple(r["units"].split(",")) for r in blocks},
        choices={r["block"]: tuple(r["locations"].split(",")) for r in blocks},
    )


def assign(shape, meta, path, basis, owner):
    choices = shape.choices
    points = decode(choices, basis["layout"], owner)
    active = meta["active"].split(",")
    for b, rank in zip(active, bytes.fromhex(path["layout"]), strict=True):
        check(rank < len(choices[b]), "invalid path layout")
        points[b] = choices[b][rank]
    return points


def find(directory, key, shape, owner, mask, index, path_index):
    def select(name):
        return [
            r
            for r in read(directory / (name + ".tsv.gz"))
            if (r["panel"], r["layer"], r["treatment"]) == key
            and int(r["mask"]) == mask
        ]

    (meta,) = select("subsets")
    check(tuple(meta["owners"].split(",")) == shape.choices[BLOCK], "different owners")
    bases = select("basis")
    paths = select("paths")
    check(
        0 <= index < len(bases) and 0 <= path_index < len(paths), "index outside mask"
    )
    path, basis = paths[path_index], bases[index]
    pos = assign(shape, meta, path, basis, owner)
    K = int(path["losses"].split(",")[shape.choices[BLOCK].index(owner)])
    before = get_front(basis["front0"], basis["front1"])
    return pos, K, before


def verify_record(study, code):
    registration(study)
    info = json.loads((study / "g51/records/sample.json").read_text(encoding="utf8"))
    table = info["table"]
    check(
        table["U"] == info["ena"]["run_accession"] and table["A"] == "s06714",
        "run changed",
    )
    check(code in (RECORD, UNIT, table["A"], table["U"]), "unknown G51 identifier")
    return table["A"], table["U"]


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("record", help="tbm002004, s06714 or ERR7618832")
    p.add_argument("--panel", default="g40")
    p.add_argument("--layer", choices=("working", "strict"), default="working")
    p.add_argument("--treatment", choices=TREATMENTS, default="native")
    p.add_argument("--owner")
    p.add_argument("--label", choices=tuple(LABELS))
    p.add_argument("--mask", type=int, default=0)
    p.add_argument("--basis", type=int, default=0)
    p.add_argument("--path", type=int, default=0)
    p.add_argument("--cost", default="1:1", help="positive integer gain:loss")
    p.add_argument("--chen", type=Path)
    a = p.parse_args()
    study = HERE.parents[1]
    sample, run = verify_record(study, a.record)
    check_archive(HERE)
    check_archive(study / "g42/independent/structure")
    key = a.panel, a.layer, a.treatment
    shape = skeleton(study, *key[:2])
    owner = a.owner or shape.choices[BLOCK][0]
    points, k, before = find(HERE, key, shape, owner, a.mask, a.basis, a.path)
    tree = graph(shape, points)
    text = newick(tree)
    check(
        parse(text) == tree
        and tree[UNIT] == owner
        and len(tree) == 362 + len(shape.nodes),
        "topology",
    )
    obs = labels(study, a.chen)[a.treatment] if a.chen else None
    gain, loss = map(int, a.cost.split(":"))
    print(RECORD, sample, run, UNIT, *key, owner, "K", k, file=sys.stderr)
    for name, state in LABELS.items():
        if a.label and name != a.label:
            continue
        front = inserted(before, k) if state == 1 else before
        print(name, *describe(front), file=sys.stderr)
        results = {r: value(front, r, gain, loss) for r in ("0", "1", "free")}
        if obs is not None:
            check(UNIT not in obs, "focal value changed")
            altered = obs if state is None else {**obs, UNIT: state}
            check(fixed(tree, altered, a.cost) == results, "fixed tree discrepancy")
        for root, (score, ways) in results.items():
            print(
                name,
                "root",
                root,
                "cost",
                a.cost,
                "score",
                score,
                "optima",
                ways,
                file=sys.stderr,
            )
    print(text)


if __name__ == "__main__":
    main()
