"""Independent G32 check using three-terminal medians and off-path components."""

import argparse
import csv
import gzip
import itertools
import math
import re
from hashlib import sha256
from pathlib import Path

HOME = Path(__file__).resolve().parent
S, E = 43, -1
ORDER = ("AB", "AC", "AD", "U")
COLS = [f"{a}_{b}" for a in ORDER for b in ORDER]
E_RUN = b"ERR4180185"
S_RUN = b"SRR18139173"
LABELS = re.compile(rb"([(),;])([^(),;]*)")
TOTAL = "species"
FOUR = "54045779aedca721ac1b84bfb3ca7469fc959f74643747cb830053adf9ed277d"
THREE = "9ac4b6c7dcf7b55e998293dbe6873a5d84bb412ff13ab22d3bfa526cde72333e"


def require(flag, msg):
    if not flag:
        raise ValueError(msg)


def digest(data):
    return sha256(data).hexdigest()


def records(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8", newline="") as f:
        yield from csv.DictReader(f, delimiter="\t")


def save(name, rows, build):
    raw = "".join("\t".join(map(str, row)) + "\n" for row in rows).encode()
    file = HOME / name
    if name.endswith(".gz"):
        if build:
            with (
                file.open("wb") as fp,
                gzip.GzipFile(
                    filename="", fileobj=fp, mode="wb", mtime=0, compresslevel=9
                ) as s,
            ):
                s.write(raw)
        else:
            require(gzip.decompress(file.read_bytes()) == raw, name)
    elif build:
        file.write_bytes(raw)
    else:
        require(file.read_bytes() == raw, name)


def setup(root):
    require(
        digest(gzip.decompress((root / "study/kew3_pair/pairs.tsv.gz").read_bytes()))
        == "31a5a93c06e9c9edfdccfe78e5bbf44fb44e705a29629a12c9b2d42461603b96",
        "pairing version",
    )
    require(
        digest((root / "study/maundia/loci.tsv").read_bytes())
        == "72eb1a4d24570b66795f6e16de70a9cd304e8cbf1834f33f6a649d6bdb8341b8",
        "locus order version",
    )

    pairs = list(records(root / "study/kew3_pair/pairs.tsv.gz"))
    left = {r["runs"].encode(): int(r["left"]) for r in pairs}
    require(
        len(left) == len(pairs) == len(set(left.values())) == 7239
        and left[S_RUN] == 43
        and E_RUN not in left,
        "pairs",
    )
    require(all(re.fullmatch(rb"[DES]RR[0-9]+", k) for k in left), "not singleton")
    require([r["k3_row"] for r in pairs if r["left"] == "43"] == ["6174"], "S ordinal")
    check = {
        int(r["row"]): r
        for r in records(root / "study/kew3_pair/audit.tsv.gz")
        if r["release"] == "3"
    }
    for r in pairs:
        t = check[int(r["k3_row"])]
        require(
            (t["identifier"], t["terminal"], t["left"])
            == (r["runs"], "unique", r["left"]),
            "pair identity",
        )
    require(
        check[6175]["identifier"].encode() == E_RUN
        and check[6175]["terminal"] == "unique",
        "E ordinal",
    )
    left[E_RUN] = E
    # One bit per matched reference. The two focal terminals are never references.
    bit = {i: 1 << p for p, i in enumerate(sorted(set(left.values()) - {S, E}))}
    genes = {
        r["gene"]: r
        for r in records(root / "study/maundia/loci.tsv")
        if r["ERR4180185"] == r["SRR18139173"] == "1"
    }
    require(len(genes) == 66, "gene count")
    return left, bit, genes


class Tree:
    def __init__(self, raw, ids, bit):
        # The frozen Newicks have plain tips and optional internal numeric labels.
        raw = raw.strip()
        require(
            raw[:1] == b"("
            and raw[-1:] == b";"
            and not any(s in raw for s in [b"'", b'"', b"[", b"]"]),
            "unexpected Newick",
        )
        parent = []
        children = []
        depth = []
        bits = []
        stack = []
        tips = {}
        n = 0
        for token, content in LABELS.findall(raw):
            if token == b"(":
                u = len(parent)
                if stack:
                    children[stack[-1]].append(u)
                parent.append(stack[-1] if stack else -1)
                children.append([])
                depth.append(len(stack))
                bits.append(0)
                stack.append(u)
            if token in [b"(", b","]:
                name = content.split(b":", 1)[0].strip()
                if name:
                    n += 1
                    key = ids.get(name)
                    if key is not None:
                        require(key not in tips, "duplicate terminal")
                        u = len(parent)
                        tips[key] = u
                        parent.append(stack[-1])
                        children[stack[-1]].append(u)
                        children.append([])
                        depth.append(len(stack))
                        bits.append(bit.get(key, 0))
            elif token == b")":
                stack.pop()
            else:
                require(not stack, "unbalanced tree")
        # A second pass adds terminal masks through every internal node.
        for u in reversed(range(1, len(parent))):
            bits[parent[u]] |= bits[u]
        require(
            n == raw.count(b",") + 1
            and len(tips) - int(S in tips) - int(E in tips) == bits[0].bit_count(),
            "terminal mask",
        )
        self.parent = parent
        self.bits = bits
        self.total = bits[0]
        self.depth = depth
        self.tips = tips
        self.children = children
        self.routes = {}
        for key, u in tips.items():
            if key > 67:
                continue
            path = {}
            while parent[u] != -1:
                path[parent[u]] = u
                u = parent[u]
            self.routes[key] = path

    def lca(self, x, y):
        u = self.tips[x]
        while u not in self.routes[y]:
            u = self.parent[u]
        return u

    def component(self, m, x):
        child = self.routes[x].get(m)
        if child is None:
            return self.total ^ self.bits[m]
        return self.bits[child]

    def bins(self, a, b, c, external):
        # The median is the deepest of three pairwise lowest common ancestors.
        m = max(
            self.lca(a, b), self.lca(b, c), self.lca(c, a), key=self.depth.__getitem__
        )
        # D in the component containing C produces AB|CD, and analogously for B and A.
        x, y, z = (external & self.component(m, t) for t in (c, b, a))
        require(not (x & y or x & z or y & z), "median overlap")
        return x, y, z, external ^ (x | y | z)

    def sides(self):
        # Each visible reference is assigned to an off-path component. Keep only
        # vertices with non-empty components, ordered from S to E.
        m = self.lca(S, E)

        def toward(f):
            nodes = []
            u = self.parent[self.tips[f]]
            while u != m:
                nodes.append(u)
                u = self.parent[u]
            return nodes

        groups = []
        union = 0
        for u in toward(S) + [m] + list(reversed(toward(E))):
            excluded = {self.routes[f].get(u, self.parent[u]) for f in (S, E)}
            masks = [
                self.bits[v]
                for v in self.children[u]
                if v not in excluded and self.bits[v]
            ]
            if (
                self.parent[u] != -1
                and self.parent[u] not in excluded
                and self.bits[u] != self.total
            ):
                masks.append(self.bits[u] ^ self.total)
            for part in masks:
                require(not union & part, "component overlap")
                union |= part
            if masks:
                groups.append(masks)
        require(union == self.total, "component coverage")
        return groups


def mask(bit, values):
    return sum(bit[v] for v in values if v in bit)


def direct(gene, t, bit, out, partitions):
    groups = t.sides()
    for pos, cells in enumerate(groups, 1):
        sizes = sorted((k.bit_count() for k in cells), reverse=True)
        partitions.append(
            [gene, pos, len(cells), sum(sizes), ",".join(map(str, sizes))]
        )
    n = t.total.bit_count()
    pairs = math.comb(n, 2)
    ties = sum(math.comb(sum(c.bit_count() for c in cells), 2) for cells in groups)
    same = sum(math.comb(c.bit_count(), 2) for cells in groups for c in cells)
    out.append(
        [
            gene,
            "all",
            n,
            pairs,
            same,
            pairs - ties,
            ties - same,
            "",
            "",
            "",
            "",
            len(groups),
        ]
    )
    for nm, x, y in [
        ("i10-n00092", range(44, 68), range(37, 43)),
        ("i10-n00094", range(44, 54), range(54, 68)),
    ]:
        first = t.total & mask(bit, x)
        second = t.total & mask(bit, y)
        a = first.bit_count()
        b = second.bit_count()
        left = right = same = opposite = tied = 0
        for cells in groups:
            one = sum((c & first).bit_count() for c in cells)
            two = sum((c & second).bit_count() for c in cells)
            same += sum(
                (c & first).bit_count() * (c & second).bit_count() for c in cells
            )
            tied += one * two
            opposite += left * two
            left += one
            right += two
        require((left, right) == (a, b), "side coverage")
        out.append(
            [
                gene,
                nm,
                a + b,
                a * b,
                same,
                a * b - tied,
                tied - same,
                a,
                b,
                opposite,
                a * b - tied - opposite,
                len(groups),
            ]
        )


def transition(k, t, q, bit, wide, other=False):
    # k=92 uses F,B,C while k=94 uses A,B,F.
    first, second, dnear = (
        (range(44, 68), range(37, 43), [36])
        if k == 92
        else (range(44, 54), range(54, 68), range(37, 43))
    )
    x = [v for v in first if v in t.tips and v in q.tips]
    y = [v for v in second if v in t.tips and v in q.tips]
    live = t.total & q.total
    d = (
        live & ~mask(bit, list(first) + list(second))
        if wide
        else live & mask(bit, dnear)
    )
    second_f = S if other else E
    have = int(second_f in q.tips)
    expected = have * len(x) * len(y) * d.bit_count()
    matrix = [0] * 16
    row = [0] * 4
    col = [0] * 4
    if expected:
        for i, j in itertools.product(x, y):
            s3 = t.bins(S, i, j, d) if k == 92 else t.bins(i, j, S, d)
            alt = q.bins(second_f, i, j, d) if k == 92 else q.bins(i, j, second_f, d)
            for a in range(4):
                row[a] += s3[a].bit_count()
                col[a] += alt[a].bit_count()
                for b in range(4):
                    matrix[a * 4 + b] += (s3[a] & alt[b]).bit_count()
    require(sum(matrix) == expected, "matrix sum")
    require(
        row == [sum(matrix[j : j + 4]) for j in range(0, 16, 4)]
        and col == [sum(matrix[j::4]) for j in range(4)],
        "marginal sums",
    )
    return [len(x), len(y), have, d.bit_count(), expected, *matrix]


def raw_inputs(root, folder, topologies):
    left, bit, genes = setup(root)
    source = (folder / "tree/species/treeoflife.3.0.tree").read_bytes()
    require(digest(source) == THREE, "3.0 summary digest")
    labels = {
        k: left[k.rsplit(b"_", 1)[1]]
        for k in re.findall(rb"(?<=[(,])\s*([^,():;]+)", source)
        if k.rsplit(b"_", 1)[-1] in left
    }
    require(len(labels) == len(left) == len(set(labels.values())), "summary match")
    idx = {str(k).encode(): k for k in set(left.values()) - {E}}
    require(digest(topologies.read_bytes()) == FOUR, "G24 numeric tree digest")
    csv.field_size_limit(2**22)
    numeric = {
        r["locus"]: r["tree"].encode()
        for r in records(topologies)
        if r["locus"] in genes
    }
    require(numeric.keys() == genes.keys(), "4.0 IDs")
    yield TOTAL, Tree(source, labels, bit), None, bit
    for g, row in genes.items():
        data = (folder / f"tree/gene/{g}.tree").read_bytes()
        require(digest(data) == row["file_sha256"], g)
        yield g, Tree(data, labels, bit), Tree(numeric[g], idx, bit), bit


def original(args):
    se = [
        [
            "gene",
            "scope",
            "visible",
            "pairs",
            "together",
            "split",
            "unresolved",
            "first",
            "second",
            "s_first",
            "s_second",
            "occupied_vertices",
        ]
    ]
    partitions = [["gene", "position", "branches", "visible", "branch_sizes"]]
    swaps = [
        [
            "gene",
            "node",
            "comparison",
            "first",
            "second",
            "focus",
            "d",
            "triples",
            *COLS,
        ]
    ]
    for g, t, q, bit in raw_inputs(args.root, args.kew3, args.kew4):
        require(S in t.tips and E in t.tips, g)
        direct(g, t, bit, se, partitions)
        for k in [92, 94]:
            node = f"i10-n{k:05}"
            for wide in [False, True]:
                result = transition(k, t, t, bit, wide)
                swaps.append([g, node, "S_E_all" if wide else "S_E_near", *result])
            if q:
                swaps.append(
                    [g, node, "S3_S4_near", *transition(k, t, q, bit, False, True)]
                )
    for name, rows in [
        ("se.tsv", se),
        ("path.tsv.gz", partitions),
        ("transitions.tsv", swaps),
    ]:
        save(name, rows, args.build)
    print("Verified 3.0 summary and 66 loci, including 4.0 matched near controls")


def run():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--kew3", type=Path)
    p.add_argument("--kew4", type=Path)
    p.add_argument("--root", type=Path, default=Path("."))
    p.add_argument("--build", action="store_true")
    a = p.parse_args()
    require(bool(a.kew3) == bool(a.kew4), "specify both sources")
    require(
        a.kew3 and a.kew4,
        "supply the two input locations or use summarize.py for the public count tables",
    )
    original(a)


if __name__ == "__main__":
    run()
