"""Re-score named witnesses, reconstruct every stored K and explain the nine-point domain."""

import argparse
from collections import defaultdict
from pathlib import Path

from study.g40.constraints.history import check, read
from study.g40.constraints.storage import Tables, destination
from study.g42.independent.compare import fixed, parse
from study.g42.independent.positions import labels, shapes

from .audit import HERE
from .branch import BRANCH, Region, inserted
from .effects import onset
from .example import assign, check_archive, get_front, value
from .replay import BLOCK, LABELS, TREATMENTS, UNIT, decode, describe, graph, newick


class Distances:
    """Propagate off-path counts down, replacing one lateral subtree at each step."""

    def __init__(self, region):
        self.region = region
        s = region.shape
        self.nodes = tuple(k for k in s.nodes if k in region.desc)
        self.parent = s.parent
        self.anchor = {k: region.fixed[k][0] for k in self.nodes}
        self.ends = {b: len(region.states[b]) for b in region.inside}

    def evaluate(self, points):
        direct = self.anchor.copy()
        for b, p in points.items():
            if b in self.ends and p in direct:
                direct[p] += self.ends[b]
        for k in reversed(self.nodes):
            if k != BRANCH:
                direct[self.parent[k]] += int(direct[k] > 0)
        through = {BRANCH: direct[BRANCH]}
        for k in self.nodes[1:]:
            through[k] = through[self.parent[k]] - int(direct[k] > 0) + direct[k]
        return tuple(through[o] for o in self.region.owners)


def nine(region, distances):
    """Within this domain, any variable contribution from above the LCA is common."""
    scope = {"i10-n00496"}
    for k, p in region.shape.parent.items():
        if p in scope:
            scope.add(k)
    (movable,) = [b for b, v in region.inside.items() if scope.intersection(v)]
    owners = [i for i, k in enumerate(region.owners) if k in scope]
    allowed = region.shape.choices[movable]
    check(len(owners) == 9 and len(allowed) == 11, "unexpected local alternatives")
    rows = []
    for p in allowed:
        vector = distances.evaluate({movable: p})
        here = [vector[i] for i in owners]
        rows.append(
            (
                movable,
                p,
                ",".join(region.owners[i] for i in owners),
                ",".join(str(k - min(here)) for k in here),
                int(len(set(here)) > 1),
            )
        )
    check(sum(r[-1] for r in rows) == 8, "local split")
    return rows


def materialize(shape, observations, assignment, k, prior):
    """Rebuild the entire fixed labeled tree. Do not use partial tree messages."""
    shape.check_assignment(assignment)
    parent = graph(shape, assignment)
    full = newick(parent)
    check(parse(full) == parent and len(parent) == len(shape.nodes) + 362, "Newick")
    rows = []
    for label, state in LABELS.items():
        front = inserted(prior, k) if state == 1 else prior
        live = observations if state is None else {**observations, UNIT: state}
        costs = {1, onset(prior, k, "1"), onset(prior, k, "free")}
        for r in sorted(costs):
            price = r.numerator, r.denominator
            ratio = f"{price[0]}:{price[1]}"
            result = fixed(parent, live, ratio)
            for root, answer in result.items():
                check(answer == value(front, root, *price), "direct cost mismatch")
                rows.append((label, *describe(front), root, ratio, *answer))
    return full, rows


def audit_mask(r, distances, meta, inside, outside):
    shape = r.shape
    mask = int(meta["mask"])
    names = meta["active"].split(",")
    check(
        r.active(mask) == names and tuple(meta["owners"].split(",")) == r.owners, "mask"
    )
    examined = set()
    start = outside[0]
    old = get_front(start["front0"], start["front1"])
    for path in inside:
        vec = tuple(map(int, path["losses"].split(",")))
        own = {
            b: shape.choices[b][i]
            for b, i in zip(names, bytes.fromhex(path["layout"]), strict=True)
        }
        check(distances.evaluate(own) == vec, "off-path reconstruction")
        seen = {(owner, k) for owner, k in zip(r.owners, vec, strict=True)}
        missing = seen - examined
        if not missing:
            continue
        pos = assign(shape, meta, path, start, r.owners[0])
        shape.check_assignment(pos)
        del pos[BLOCK]
        gate = r.place(pos)
        for owner, k in missing:
            check(gate.at(owner, None) == gate.at(owner, 0) == old, "missing vs zero")
            check(gate.at(owner, 1) == inserted(old, k), "terminal insertion")
        examined.update(missing)
    for row in outside:
        pts = decode(shape.choices, row["layout"], r.owners[0])
        shape.check_assignment(pts)
        del pts[BLOCK]
        check(
            r.place(pts).at(r.owners[0], None)
            == get_front(row["front0"], row["front1"]),
            "reference history",
        )
    return len(examined)


def grouped(name):
    tab = defaultdict(list)
    for row in read(HERE / (name + ".tsv.gz")):
        k = row["panel"], row["layer"], row["treatment"], int(row["mask"])
        tab[k].append(row)
    return tab


def run(study, out, chen):
    destination(out)
    check_archive(HERE)
    files = Tables(HERE, out)
    observations = labels(study, chen)
    inside, outside, meta = (grouped(name) for name in ("paths", "basis", "subsets"))
    trees, replays, checks, locals_ = [], [], [], []
    for shape in shapes(study):
        for t in TREATMENTS:
            key = shape.panel, shape.layer, t
            obs = observations[t]
            r = Region(shape, obs)
            distances = Distances(r)
            if shape.layer == "working":
                locals_.extend((*key, *row) for row in nine(r, distances))
            for mask in range(8):
                slot = *key, mask
                (m,) = meta.pop(slot)
                p, b = inside.pop(slot), outside.pop(slot)
                pairs = audit_mask(r, distances, m, p, b)
                checks.append((*slot, len(p), len(b), pairs))
                if mask == 0:
                    owner = "i10-n00474" if shape.layer == "working" else r.owners[0]
                    pos = assign(shape, m, p[0], b[0], owner)
                    k = distances.evaluate(pos)[r.owners.index(owner)]
                    prior = get_front(b[0]["front0"], b[0]["front1"])
                    tree, rows = materialize(shape, obs, pos, k, prior)
                    trees.append((*key, mask, 0, 0, owner, k, tree))
                    replays.extend((*key, *row) for row in rows)
            print(key, "all masks", flush=True)
    check(not inside and not outside and not meta, "unused masks")
    cols = "panel layer treatment "
    files.table("trees.tsv.gz", cols + "mask basis path owner K newick", trees)
    files.table(
        "witnesses.tsv.gz", cols + "label front0 front1 root cost score optima", replays
    )
    files.table("replay.tsv", cols + "mask paths basis owner_K_pairs", checks)
    files.table(
        "nine.tsv.gz", cols + "block assigned owners relative_losses different", locals_
    )
    files.table("replay_manifest.tsv", "file rows sha256", files.manifest.copy())


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--study", type=Path, default=HERE.parents[1])
    cli.add_argument("--out", type=Path)
    cli.add_argument("--chen", type=Path, required=True)
    a = cli.parse_args()
    run(a.study, a.out, a.chen)
