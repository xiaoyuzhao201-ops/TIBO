"""G45. Independent fixed-tree optima and checks of all subset certificates and effects."""

import argparse
import sys
from collections import Counter, defaultdict
from hashlib import sha256
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT))

from study.g45.independent.gray import (
    COSTS,
    ROOTS,
    TREATMENTS,
    certificates,
    compact,
    enumerate_profiles,
    optima,
    order,
    require,
)
from tibo.early_decisions import source
from tibo.histories import load, slices
from tibo.placement_input import products
from tibo.placement_results import observations
from tibo.systematics import rows, tsv

MAIN = HERE.parent / "results"
CONTROL = HERE.parents[1] / "g42/results"
LAYERS = ("working", "strict")
IDENTITY = ("layer", "treatment", "root", "cost")
PUBLIC = HERE / "digests.tsv"


def projection(children, root, retained):
    """Identity of each retained child's first retained ancestor."""
    parent, _ = order(children, root)
    require(root in retained and retained <= children.keys(), "invalid retained branches")
    result = {}
    for v in retained:
        if v == root:
            continue
        p = parent[v]
        while p not in retained:
            p = parent[p]
        result[v] = p
    return result


def views(old):
    panels = defaultdict(dict)
    for (panel, layer, _), _, _, view in products():
        earlier = old["g28_" + layer]
        require(
            earlier.records == view.records
            and earlier.coding == view.coding
            and view.tree.root == earlier.tree.root
            and len(view.units) == 576
            and len(view.records) == 362,
            "different comparison material",
        )
        require(panel not in panels[layer], "duplicate comparison")
        panels[layer][panel] = view.tree
    keys = {}
    for r in rows(source(MAIN, "branches.tsv")):
        key = r["layer"], int(r["bit"])
        require(key not in keys, "duplicate branch key")
        keys[key] = r["id"]
    registered = {(r["layer"], r["panel"]): r for r in rows(source(MAIN, "panels.tsv"))}
    for layer, width in zip(LAYERS, (6, 17), strict=True):
        base = old["g28_" + layer]
        full = panels[layer]["g40"]
        optional = sorted(set(full.pre) - set(base.tree.pre))
        require(
            len(optional) == width
            and all(keys.pop((layer, j)) == v for j, v in enumerate(optional)),
            "different branch order",
        )
        before = set(base.tree.pre)
        masks = {}
        for name, t in [("old", base.tree), *panels[layer].items()]:
            selected = set(t.pre)
            require(
                before <= selected
                and projection(full.children, full.root, selected)
                == projection(t.children, t.root, selected),
                "panel outside subset lattice",
            )
            m = sum(1 << j for j, k in enumerate(optional) if k in selected)
            if name != "old":
                row = registered.pop((layer, name))
                digest = sha256("\n".join(sorted(selected)).encode()).hexdigest()
                require(
                    (str(m), str(m.bit_count()), digest)
                    == (row["mask"], row["kept"], row["topology"]),
                    "different treatment projection",
                )
                masks[name] = m
        require(len(masks) == 6 and masks["g40"] == (1 << width) - 1, "comparison width")
        yield layer, base, full, optional, masks
    require(not registered and not keys, "unused comparisons")


def model(frontiers, root, cost):
    """Assign small local integers to the distinct complete optima."""
    indexed = {}
    entries = []
    ids = []
    memo = {}
    for profile in frontiers:
        q = memo.get(profile)
        if q is None:
            s, v = optima(profile, root, cost)
            desc = (s, compact(v))
            q = indexed.setdefault(desc, len(entries))
            if q == len(entries):
                entries.append(desc)
            memo[profile] = q
        ids.append(q)
    lines = [f"\t{s}\t{v}\n".encode("ascii") for s, v in entries]
    digest = sha256()
    for j, q in enumerate(ids):
        digest.update(str(j).encode("ascii") + lines[q])
    return ids, entries, digest.hexdigest()


def key(r):
    return tuple(r[k] for k in IDENTITY)


def grouped(path):
    groups = defaultdict(list)
    for row in rows(path):
        groups[key(row)].append(row)
    return groups


def check_classes(ids, entries, main):
    """Compare every set bit of the public class partition with a concrete tree."""
    encoded = {}
    for r in main:
        k = int(r["score"]), r["optima"]
        mask = int(r["masks"], 16)
        require(
            k not in encoded
            and mask
            and mask.bit_length() <= len(ids)
            and mask.bit_count() == int(r["trees"])
            and (mask & -mask).bit_length() - 1 == int(r["first"]),
            "invalid subset class",
        )
        encoded[k] = mask.to_bytes((len(ids) + 7) // 8, "little")
    require(
        set(entries) == encoded.keys() and sum(int(r["trees"]) for r in main) == len(ids),
        "missing or extra optima",
    )
    data = [encoded[k] for k in entries]
    require(
        all(data[k][i // 8] & (1 << (i % 8)) for i, k in enumerate(ids)),
        "subset assigned wrong optimum",
    )


def check_certificates(ids, entries, main):
    targets = {
        "exact": [k == ids[-1] for k in ids],
        "score": [entries[k][0] == entries[ids[-1]][0] for k in ids],
    }
    wanted = {
        (goal, test): values
        for goal, flags in targets.items()
        for test, values in certificates(flags).items()
    }
    for r in main:
        values = wanted.pop((r["goal"], r["test"]))
        masks = sorted(int(m) for m in r["masks"].split(",") if m)
        size = str(min(m.bit_count() for m in values)) if values else ""
        require(
            masks == values and int(r["count"]) == len(values) and r["min_size"] == size,
            "certificate differs",
        )
    require(not wanted, "missing minimality check")


def check_effects(ids, entries, main):
    """Visit each adjacent pair once. Any valid maximizing or tie witness is accepted."""
    require(
        sorted(int(r["bit"]) for r in main) == list(range(len(ids).bit_length() - 1)),
        "missing effect",
    )
    scores = [s for s, _ in entries]
    outcome = [f"{s}/{v}" for s, v in entries]
    for r in main:
        bit = 1 << int(r["bit"])
        lower = ties = unchanged = 0
        drops = Counter()
        for base in range(0, len(ids), bit * 2):
            for i in range(base, base + bit):
                a, b = ids[i], ids[i + bit]
                d = scores[a] - scores[b]
                drops[d] += 1
                if a == b:
                    unchanged += 1
                elif d:
                    lower += 1
                else:
                    ties += 1
        require(
            min(drops) >= 0
            and outcome[ids[bit]] == r["added"]
            and outcome[ids[~bit]] == r["removed"],
            "non-monotone score or wrong single-branch result",
        )
        require(
            (min(drops), max(drops), lower, ties, unchanged)
            == tuple(
                int(r[k]) for k in ("min_drop", "max_drop", "lower", "tie_changes", "unchanged")
            )
            and r["drop_counts"] == ",".join(f"{d}:{drops[d]}" for d in sorted(drops)),
            "different branch effect",
        )
        for field, tie in (("max_example", False), ("tie_example", True)):
            if tie and not ties:
                require(not r[field], "absent tie has example")
                continue
            i = int(r[field])
            require(0 <= i < len(ids) and not i & bit, "invalid example tree")
            a, b = ids[i], ids[i + bit]
            require(
                (a != b and scores[a] == scores[b]) if tie else scores[a] - scores[b] == max(drops),
                "wrong effect witness",
            )


def recount(chen):
    source_data = load(chen)
    controls = grouped(source(CONTROL, "controls.tsv.gz"))
    classes = grouped(source(MAIN, "classes.tsv.gz"))
    proof = grouped(source(MAIN, "certificates.tsv.gz"))
    effects = grouped(source(MAIN, "effects.tsv.gz"))
    totals = Counter()
    for layer, old, tree, optional, masks in views(source_data):
        for t in TREATMENTS:
            labels = observations(old, t)
            frontier = enumerate_profiles(tree.children, tree.root, optional, labels)
            for cost in COSTS:
                for root in ROOTS:
                    k = layer, t, root, cost
                    ids, entries, digest = model(frontier, root, cost)
                    before = controls.pop(k)
                    require(
                        len(before) == len(masks) and {c["panel"] for c in before} == masks.keys(),
                        "missing G42 controls",
                    )
                    for c in before:
                        require(
                            entries[ids[0]] == (int(c["g29_score"]), c["g29_optima"])
                            and entries[ids[masks[c["panel"]]]]
                            == (int(c["unique_score"]), c["unique_optima"]),
                            "G42 endpoint differs",
                        )
                    check_classes(ids, entries, classes.pop(k))
                    check_certificates(ids, entries, proof.pop(k))
                    check_effects(ids, entries, effects.pop(k))
                    totals.update(
                        trees=len(ids),
                        adjacent=len(ids) // 2 * len(optional),
                        proofs=6,
                        classes=len(entries),
                        controls=len(before),
                    )
                    yield dict(zip(IDENTITY, k, strict=True)) | {
                        "trees": len(ids),
                        "sha256": digest,
                    }
            print(layer, t, dict(totals), flush=True)
    require(not (classes or proof or effects or controls), "unmatched evidence")


def run(chen=None, out=None):
    if chen is None:
        require(out is None, "Chen input needed for a fresh digest")
        list(views(slices()))
        body = PUBLIC.read_bytes()
        print("Topology and stored digest comparison only. No character data read.")
    else:
        body = tsv(recount(chen)).encode("ascii")
        if out is not None:
            with out.open("xb") as f:
                f.write(body)
        else:
            require(PUBLIC.read_bytes() == body, "independent digest changed")
    require(source(MAIN, "digests.tsv").read_bytes() == body, "different complete optima")
    print(sha256(body).hexdigest())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--chen", type=Path)
    parser.add_argument("--out", type=Path)
    run(**vars(parser.parse_args()))
