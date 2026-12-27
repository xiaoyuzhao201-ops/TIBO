"""G33 independently projected scopes. The only Kew 3.0 topology read is the species tree."""

import argparse
import csv
import gzip
import hashlib
import io
import re
from collections import Counter, defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
FROZEN = {
    "g31/results/N_working.tsv.gz": "d875c9fd57f7b5a06b3c0715a479a3bf5dcbd93b065d9d41d806883dc50c0075",
    "g31/results/N_strict.tsv.gz": "a93aa0d13e193f967228db031a14777155c770ad89c5f7596b990988c0e058e6",
    "g27/g23/inputs/scaffold.tsv.gz": "9658e1a2cd5f771f873ee62fa50f817216c4c71398109352cd1854f3ab086d44",
    "kew3_pair/pairs.tsv.gz": "31a5a93c06e9c9edfdccfe78e5bbf44fb44e705a29629a12c9b2d42461603b96",
}
SPECIES = "f84fd98dffae956e9e5dae86c5bd8709800599aefcc77dc5e175523fe559858c"
REGIONS = ["A", "B", "X", "Z", "Y", "D", "DA", "DB", "C"]


def check(ok, why):
    if not ok:
        raise ValueError(why)


def sha(raw):
    return hashlib.sha256(raw).hexdigest()


def tsv(study, name):
    raw = gzip.decompress((study / name).read_bytes())
    check(sha(raw) == FROZEN[name], name)
    return list(csv.DictReader(io.StringIO(raw.decode()), delimiter="\t"))


def species(study):
    with gzip.open(study / "kew3/numeric/topologies.tsv.gz", "rt") as f:
        check(f.readline().strip() == "locus\ttree", "Kew 3.0 header")
        locus, tree = f.readline().strip().split("\t")
    check(locus == "species" and sha(tree.encode()) == SPECIES, "species digest")
    check(re.fullmatch(r"[0-9,()]+;", tree), "numeric Newick")
    # Positive integers are preorder internal ordinals. Negative indices represent leaves.
    parent = {}
    stack = []
    number = 0
    tips = set()
    for token in re.findall(r"\d+|[()]", tree):
        if token == "(":
            number += 1
            parent[number] = stack[-1] if stack else None
            stack.append(number)
        elif token == ")":
            stack.pop()
        else:
            leaf = int(token)
            check(leaf not in tips and leaf > 0, "duplicate tip")
            tips.add(leaf)
            parent[-leaf] = stack[-1]
    check(
        not stack and tips == set(range(1, 10711)) - {2640} and number == 10708,
        "species tips",
    )
    return parent


def positions(m):
    while m:
        lo = m & -m
        yield lo.bit_length() - 1
        m ^= lo


class Universe:
    def __init__(self, pairs):
        self.left = sorted(int(p["left"]) for p in pairs)
        self.bit = {k: 1 << i for i, k in enumerate(self.left)}
        check(len(self.bit) == len(self.left) == 7239, "universe")
        self.all = (1 << len(self.left)) - 1
        self.words = [str(x).encode() for x in self.left]
        self.text = b",".join(self.words)
        self.offsets = [0]
        for w in self.words:
            self.offsets.append(self.offsets[-1] + len(w) + 1)

    def minimum(self, m):
        return self.left[(m & -m).bit_length() - 1] if m else ""

    def fingerprint(self, m):
        if m.bit_count() <= len(self.left) // 2:
            return sha(b",".join(self.words[t] for t in positions(m)))
        chunks = []
        start = 0
        for gap in positions(self.all ^ m):
            if gap > start:
                chunks.append(self.text[self.offsets[start] : self.offsets[gap] - 1])
            start = gap + 1
        if start < len(self.left):
            chunks.append(self.text[self.offsets[start] :])
        return sha(b",".join(chunks))


class Tree:
    def __init__(self, parent, tip_masks):
        roots = [n for n, p in parent.items() if p is None]
        check(len(roots) == 1, "root")
        self.root = roots[0]
        self.parent = parent
        self.children = defaultdict(list)
        for n, p in parent.items():
            if p is not None:
                self.children[p].append(n)
        self.depth = {self.root: 0}
        self.nodes = [self.root]
        for n in self.nodes:
            for c in self.children[n]:
                check(c not in self.depth, "cycle")
                self.depth[c] = self.depth[n] + 1
                self.nodes.append(c)
        check(len(self.nodes) == len(parent), "disconnected")
        self.size = {}
        self.mask = {}
        for n in reversed(self.nodes):
            kids = self.children[n]
            if kids:
                check(len(kids) >= 2 and n not in tip_masks, "bad branching")
                v = 0
                for c in kids:
                    check(not (v & self.mask[c]), "overlap among descendants")
                    v |= self.mask[c]
                self.mask[n] = v
                self.size[n] = sum(self.size[c] for c in kids)
            else:
                self.mask[n] = tip_masks[n]
                self.size[n] = 1

    def outside(self, node, d):
        if not d:
            return "", 0
        p = self.parent[node]
        while p is not None:
            portion = self.mask[p] & d
            if portion:
                return p, portion
            p = self.parent[p]
        raise ValueError("missing outer ancestor")


def load(study):
    pairs = tsv(study, "kew3_pair/pairs.tsv.gz")
    u = Universe(pairs)
    slots = {int(r["k3_row"]): int(r["left"]) for r in pairs}
    check(
        len(slots) == 7239
        and not ({2640, 10710, 6175} & slots.keys())
        and slots[6174] == 43,
        "K3 indexing",
    )
    p = species(study)
    b = Tree(p, {n: u.bit.get(slots.get(-n), 0) for n in p if n < 0})
    scaffold = tsv(study, "g27/g23/inputs/scaffold.tsv.gz")
    lookup = {r["node"]: r for r in scaffold}
    check(len(lookup) == len(scaffold), "G10 duplicate")
    leaves = {int(r["left"]): r for r in scaffold if r["left"]}
    check(set(leaves) == set(range(1, 20476)), "G10 leaves")
    for r in pairs:
        x = leaves[int(r["left"])]
        check((x["id"], x["sample"]) == (r["record"], r["sample"]), "G10 index")
    a = Tree(
        {s: r["parent"] or None for s, r in lookup.items()},
        {r["node"]: u.bit.get(x, 0) for x, r in leaves.items()},
    )
    check(a.mask[a.root] == b.mask[b.root] == u.all, "root projections")

    def candidates(layer):
        rows = tsv(study, "g31/results/N_" + layer + ".tsv.gz")
        by = {r["source"]: r for r in rows}
        check(len(by) == len(rows) and a.root in by, "candidate identity")
        keep = set(by) - {a.root}
        for node, r in by.items():
            check(lookup[node]["id"] == r["id"], "G10 identity")
            if r["sample"]:
                check(r["id"] == r["sample"] and lookup[node]["left"], "G31 terminal")
                keep.remove(node)
            else:
                check(not lookup[node]["left"], "G31 internal")
            par = a.parent[node]
            while par is not None and par not in by:
                par = a.parent[par]
            check(
                r["parent"] == (by[par]["id"] if par is not None else ""),
                "not a contraction",
            )
        check(len(by) == 20476 + len(keep), "all G10 terminals")
        return keep

    work = candidates("working")
    strict = candidates("strict")
    check(strict <= work, "strict not subset")
    return u, a, b, work, strict


def grouped(tree, allowed):
    by = defaultdict(list)
    for node in sorted(allowed):
        by[tree.mask[node]].append(node)
    return by


def crosses(x, y):
    return bool(x & y and x & ~y and y & ~x)


def enumerate_issues(u, b, ag, bg):
    # Search down the published tree. Disjoint subtrees and subtrees wholly inside A cannot cross.
    hits = defaultdict(set)
    for x in ag:
        if x.bit_count() < 2 or x == u.all:
            continue
        stack = [b.root]
        while stack:
            n = stack.pop()
            y = b.mask[n]
            union = x & y
            if not union or union == y:
                continue
            if union != x:
                hits[x].add(y)
            stack.extend(b.children[n])
    # Independent reverse check. For each B consider all candidate classes
    # touching any leaf of B, less those containing every leaf of B.
    active = [x for x in ag if 1 < x.bit_count() < len(u.left)]
    ancestry = [0] * len(u.left)
    for pos, x in enumerate(active):
        bit = 1 << pos
        for i in positions(x):
            ancestry[i] |= bit
    reverse = defaultdict(set)
    for y in bg:
        if y.bit_count() < 2 or y == u.all:
            continue
        any_of = 0
        all_of = (1 << len(active)) - 1
        for i in positions(y):
            any_of |= ancestry[i]
            all_of &= ancestry[i]
        for j in positions(any_of ^ all_of):
            x = active[j]
            if x & ~y:
                check(crosses(x, y), "reverse overlap")
                reverse[x].add(y)
    check(hits == reverse, "forward and reverse crossings differ")
    return hits


def ranges(u, a, b, ag, bg, x, y):
    X = x & y
    Z = x ^ X
    Y = y ^ X
    D = u.all ^ (x | y)
    check(X and Z and Y, "empty overlap region")
    ao = {a.outside(n, D) for n in ag[x]}
    bo = {b.outside(n, D) for n in bg[y]}
    check(len(ao) == len(bo) == 1, "duplicate projection changes nearest exterior")
    pa, da = ao.pop()
    pb, db = bo.pop()
    check((not D and not da and not db) or (D and da and db), "missing D")
    blocks = [x, y, X, Z, Y, D, da, db, da & db]
    check(
        (da | db) & ~D == 0
        and (
            (da | db).bit_count() + (da & db).bit_count()
            == da.bit_count() + db.bit_count()
        ),
        "exterior partition",
    )
    code = "".join(str(blocks[5:].index(v)) for v in blocks[5:])
    return blocks, pa, pb, code


def save(file, rows, write):
    target = HERE / file
    text = "".join("\t".join(map(str, row)) + "\n" for row in rows).encode("ascii")
    if file.endswith(".gz"):
        if write:
            with (
                target.open("wb") as f,
                gzip.GzipFile(
                    filename="", mode="wb", fileobj=f, mtime=0, compresslevel=9
                ) as g,
            ):
                g.write(text)
        else:
            check(gzip.decompress(target.read_bytes()) == text, file)
    elif write:
        target.write_bytes(text)
    else:
        check(target.read_bytes() == text, file)


def state(mask, opposite, hits, allmask):
    if not mask:
        return "empty"
    if mask.bit_count() == 1:
        return "one"
    if mask == allmask:
        return "all"
    if mask in opposite:
        check(not hits.get(mask), "simultaneous equality and crossing")
        return "equal"
    if hits.get(mask):
        return "cross"
    return "compatible"


def render(u, a, b, work, strict, write):
    ag = grouped(a, work)
    bg = grouped(b, {n for n in b.nodes if n > 1})
    hits = enumerate_issues(u, b, ag, bg)
    inverse = defaultdict(set)
    for x, ys in hits.items():
        for y in ys:
            inverse[y].add(x)
    pids = {}
    nodes = [
        [
            "tree",
            "node",
            "parent",
            "depth",
            "leaves",
            "strict",
            "projection",
            "visible",
            "state",
            "copies",
            "identical_other",
            "cross_projections",
            "cross_sources",
        ]
    ]
    counts = defaultdict(Counter)
    for side, t, group, other, match in [
        ("A", a, ag, bg, hits),
        ("B", b, bg, ag, inverse),
    ]:
        for n in sorted(v for vs in group.values() for v in vs):
            m = t.mask[n]
            pids.setdefault(m, len(pids) + 1)
            why = state(m, other, match, u.all)
            neighbors = match.get(m, ())
            raw = sum(len(other[k]) for k in neighbors)
            levels = [side]
            if side == "A" and n in strict:
                levels.append("strict")
            for key in levels:
                counts[key][why] += 1
                counts[key]["branches"] += 1
                counts[key]["crosses"] += len(neighbors)
                counts[key]["crosses_raw"] += raw
            nodes.append(
                [
                    side,
                    n,
                    t.parent[n],
                    t.depth[n],
                    t.size[n],
                    int(n in strict) if side == "A" else "",
                    pids[m],
                    m.bit_count(),
                    why,
                    len(group[m]),
                    len(other.get(m, ())),
                    len(neighbors),
                    raw,
                ]
            )
    projections = [["projection", "members"]]
    for m, i in pids.items():
        text = ",".join(str(u.left[k]) for k in positions(m))
        check(sha(text.encode()) == u.fingerprint(m), "projection digest")
        projections.append([i, text])
    columns = (
        [
            "node",
            "strict",
            "B_first",
            "A_top",
            "B_top",
            "A_projection",
            "B_projection",
            "pattern",
        ]
        + REGIONS
        + ["n" + k for k in REGIONS]
        + ["min" + k for k in REGIONS[2:]]
    )
    issues = [columns]
    witness = set()
    labels = {}
    for x, ys in hits.items():
        for y in ys:
            sets, pa, pb, code = ranges(u, a, b, ag, bg, x, y)
            hashes = [u.fingerprint(s) for s in sets]
            for m, h in zip(sets, hashes, strict=True):
                check(labels.setdefault(h, m) == m, "set digest conflict")
            extras = [m.bit_count() for m in sets] + [u.minimum(m) for m in sets[2:]]
            first = min(bg[y], key=b.depth.__getitem__)
            for n in ag[x]:
                check((n, hashes[1]) not in witness, "duplicate comparison")
                witness.add((n, hashes[1]))
                issues.append(
                    [
                        n,
                        int(n in strict),
                        first,
                        pa,
                        pb,
                        pids[x],
                        pids[y],
                        code,
                        *hashes,
                        *extras,
                    ]
                )
            increment = {
                "distinct": 1,
                "working": len(ag[x]),
                "strict": sum(n in strict for n in ag[x]),
                "raw": len(ag[x]) * len(bg[y]),
            }
            for key, num in increment.items():
                a_count = counts["window_" + key]
                a_count["rows"] += num
                a_count["empty_D"] += num * int(not sets[5])
                a_count["empty_C"] += num * int(not sets[-1])
                a_count["DA_eq_DB"] += num * int(sets[6] == sets[7])
                a_count["pattern_" + code] += num
                a_count["distinct_windows"] += num * len(set(sets[5:]))
    issues[1:] = sorted(issues[1:], key=lambda r: (r[0], r[columns.index("B")]))
    check(
        len(witness) == counts["A"]["crosses"] == counts["window_working"]["rows"],
        "candidate issue count",
    )
    check(
        counts["A"]["crosses_raw"]
        == counts["B"]["crosses_raw"]
        == counts["window_raw"]["rows"],
        "expanded issue count",
    )
    check(
        counts["strict"]["crosses"] == counts["window_strict"]["rows"],
        "strict issue count",
    )
    countrows = [
        ["scope", "key", "value"],
        ["U", "size", len(u.left)],
        ["U", "sha256", u.fingerprint(u.all)],
    ]
    for part, table in sorted(counts.items()):
        if part in ("A", "B", "strict"):
            for name in ("empty", "one", "all", "equal", "cross", "compatible"):
                table.setdefault(name, 0)
        for k, n in sorted(table.items()):
            countrows.append([part, k, n])
    for name, table in [
        ("nodes.tsv.gz", nodes),
        ("projections.tsv.gz", projections),
        ("issues.tsv.gz", issues),
        ("counts.tsv", countrows),
    ]:
        save(name, table, write)
    print(
        "N working / strict, candidate-projection tests, unique projected tests",
        len(work),
        len(strict),
        len(witness),
        counts["window_distinct"]["rows"],
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path("."))
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    render(*load(args.root / "study"), args.write)


if __name__ == "__main__":
    main()
