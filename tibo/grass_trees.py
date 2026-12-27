"""G35 material coordinates and original study trees. Only published numerical topologies."""

from collections import defaultdict
from hashlib import sha256

from . import ROOT
from .benchmark import deliver
from .grass_source import HOME, INPUTS, PANELS, SCOPE, SPLIT
from .kew3 import catalog, kew4, release_rows
from .kew_prior import expand
from .quartet_rows import encode, integers, leaves
from .registry import verify_files
from .systematics import dump, ensure, rows

G33 = ROOT / "study/g33"
ALIGN = HOME / "matched"
COMPARISONS = ("main", "k4", "k3")
SIDES = (*PANELS, "k4", "k3")
ORDERS = {"matched": COMPARISONS, "trio": PANELS, "shared": SIDES}
COLUMNS = ("x", "z", "y", "d")
COMMON = ("4527", "5434", "5945", "5950")


def original_tables(data, out=ALIGN, verify=True):
    """Read G10-order Kew 4.0 and original-order Kew 3.0 and prune to the same registration."""
    material = {int(s["left"]): int(s["k3_row"]) for s in rows(SCOPE / "pairs.tsv")}
    coding = {
        "k4": {str(n).encode(): n for n in material},
        "k3": {str(k).encode(): i for i, k in material.items()},
    }
    audit = {r["gene"]: r for r in rows(SCOPE / "kew.tsv.gz")}
    bits = {k: 1 << i for i, k in enumerate(sorted(material))}
    tables = {
        "k4": kew4(data),
        "k3": {gene: raw for i, gene, raw in release_rows(ROOT / "study/kew3/numeric") if i > 0},
    }
    results = []
    trace = []
    for _, gene in catalog()[1:]:
        for side in ("k4", "k3"):
            raw = tables[side][gene]
            tree = integers(raw, coding[side])
            tips = leaves(tree)
            ensure(sum(bits[t] for t in tips) == int(audit[gene][side], 16), "wrong Kew numbering")
            results.append({"panel": side, "gene": gene, "tree": encode(tree)})
            trace.append(
                {"panel": side, "gene": gene, "full_tree": sha256(raw).hexdigest(), "leaves": len(tips)}
            )
    return deliver(
        out,
        {
            "reference": results,
            "ledger": trace,
            "source.json": dump(
                {
                    "k4": "Kew Tree of Life Explorer 4.0 · TIBO-numeric-trees-r1/data/loci/topologies.tsv.gz",
                    "k3": "Kew Tree of Life Explorer 3.0 · study/kew3/numeric/topologies.tsv.gz",
                    "license": "CC BY 4.0 · Board of Trustees of the Royal Botanic Gardens, Kew",
                    "numbering": "G10 left. Exclusive run-set intersection. Original forks retained.",
                }
            ),
        },
        verify,
    )


def indices(mask):
    while mask:
        value = mask & -mask
        yield value.bit_length() - 1
        mask ^= value


class Forks:
    """At the unique median of X,Z,Y, incoming D identifies a pair or an unresolved fork.

    Each direction at a fork defines one component after deleting that vertex.
    If D enters along Y's edge, the remaining X and Z form the opposite pair.
    A fourth distinct direction is unresolved. Root location is immaterial.
    """

    def __init__(self, tree):
        self.paths = {}
        self.below = []
        self.edge = []

        def visit(node, ancestors):
            if isinstance(node, int):
                ensure(node >= 0 and node not in self.paths, "duplicate or negative terminal")
                self.paths[node] = ancestors
                return 1 << node
            key = len(self.below)
            self.below.append(0)
            self.edge.append({})
            path = ancestors | (1 << key)
            sub = 0
            children = []
            for child in node:
                mask = visit(child, path)
                sub |= mask
                children.append(mask)
            ensure(len(children) >= 2, "unary internal node")
            self.below[key] = sub
            # Store child splits. The complement is the edge toward the root.
            self.edge[key] = children
            return sub

        self.pool = visit(tree, 0) if tree is not None else 0

    def directions(self, x, z, y, d):
        a, b, c = self.paths[x], self.paths[z], self.paths[y]
        fork = ((a & b) | (b & c) | (c & a)).bit_length() - 1
        target = self.below[fork]
        X, Z, Y = 1 << x, 1 << z, 1 << y
        dx = dz = dy = 0
        for side in self.edge[fork]:
            if X & side:
                dx = side
            elif Z & side:
                dz = side
            elif Y & side:
                dy = side
        up = self.pool ^ target
        yz = (dx or up) & d
        xy = (dz or up) & d
        xz = (dy or up) & d
        return xz, xy, yz, d & ~(xz | xy | yz)


class Panel:
    def __init__(self, base=INPUTS, matched=ALIGN):
        verify_files(base, ("trees.tsv.gz", "inventory.tsv.gz", "materials.tsv.gz", "source.json"))
        verify_files(matched, ("ledger.tsv.gz", "reference.tsv.gz", "source.json"))
        units = list(rows(SCOPE / "pairs.tsv"))
        self.materials = {int(r["left"]): r for r in rows(base / "materials.tsv.gz")}
        ensure(
            len(self.materials) == len(units)
            and all(
                self.materials[int(r["left"])]["run"] == r["run"]
                and all(
                    self.materials[int(r["left"])][p] == r["s" + str(i)]
                    for i, p in enumerate(PANELS, 1)
                )
                for r in units
            ),
            "unrelated material lookup",
        )
        self.labels = sorted(int(r["left"]) for r in units)
        self.numbers = {k: i for i, k in enumerate(self.labels)}
        dense = {str(k).encode(): i for k, i in self.numbers.items()}
        self.ordinals = {g: i for i, (_, g) in enumerate(catalog()[1:])}
        shadow = {
            (PANELS[int(r["dataset"]) - 1], r["tag"]): int(r["exact"], 16)
            for r in rows(SCOPE / "genes.tsv.gz")
        }
        shadow.update(
            {(s, r["gene"]): int(r[s], 16) for r in rows(SCOPE / "kew.tsv.gz") for s in ("k4", "k3")}
        )
        for i, p in enumerate(PANELS, 1):
            shadow[p, "species"] = self.mask(int(r["left"]) for r in units if int(r[f"s{i}"]))
        self.masks = shadow
        self.trees = {}
        self.order = []
        self.genes = defaultdict(set)
        for source in (base / "trees.tsv.gz", matched / "reference.tsv.gz"):
            for entry in rows(source):
                pair = entry["panel"], entry["gene"]
                raw = entry["tree"].encode("ascii")
                tree = integers(raw)
                ensure(
                    encode(tree) == entry["tree"] and leaves(tree) <= self.numbers.keys(),
                    "wrong numerical tree",
                )
                model = Forks(integers(raw, dense))
                ensure(
                    pair not in self.trees and model.pool == shadow[pair],
                    "tree coverage differs from source audit",
                )
                self.trees[pair] = model
                if pair[0] in PANELS:
                    self.order.append(pair)
                if pair[1] in self.ordinals:
                    self.genes[pair[0]].add(pair[1])
                else:
                    ensure(
                        pair[1] == "species" or pair[1].split("_")[0] in SPLIT, "unexpected GPWG gene"
                    )
        ensure(
            self.trees.keys() == shadow.keys()
            and [len(self.genes[p]) for p in PANELS] == [323, 307, 323],
            "missing or extra gene trees",
        )
        self.pool = self.masks["main", "species"]
        pairs = {int(r["left"]) for r in rows(ROOT / "study/kew3_pair/pairs.tsv.gz")}
        matrix = {r["test"]: r for r in rows(G33 / "inputs/matrix.tsv.gz")}
        self.questions = {}
        for r in rows(G33 / "inputs/tests.tsv.gz"):
            key = r["test"]
            arms = expand(matrix[key], pairs)
            test = tuple(self.mask(arms[k] & self.numbers.keys()) & self.pool for k in COLUMNS)
            if all(test):
                self.questions[key] = test
        ensure(len(self.questions) == 64, "changed GPWG question set")
        self.cases = list(rows(G33 / "inputs/cases.tsv.gz"))
        self.relevant = [r for r in self.cases if r["base"] in self.questions]
        ensure(
            len(self.relevant) == 26 and len({c["node"] for c in self.relevant}) == 11,
            "wrong number of G33 contexts",
        )

    def mask(self, values):
        return sum(1 << self.numbers[v] for v in values)

    def values(self, mask):
        return tuple(self.labels[i] for i in indices(mask))

    def shared(self, sides):
        return sorted(set.intersection(*(self.genes[p] for p in sides)), key=self.ordinals.get)
