"""Direct G63 audit. Distances on the two entire published trees, without projection."""

import argparse
import csv
import gzip
import json
import re
from collections import Counter
from hashlib import sha256
from itertools import product
from pathlib import Path

HERE = Path(__file__).resolve().parent
STUDY = HERE.parents[1]
COUNT = HERE.parent / "counts"
RESULT = HERE.parent / "results"
TARGET = 22006
PROXY = 253
INNER = {255, 260, 261, 262}
SISTER = {231, 232}
OLD = re.compile(rb"""[()]|(?<=[(,])[^\s:,();\[\]'"]+""")
CURRENT = re.compile(rb"[()]|[0-9]+")
RUN = re.compile(rb"[DES]RR[0-9]+")
V = "ABCU"


def check(ok, reason):
    if not ok:
        raise ValueError(reason)


def rows(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def table(folder, name):
    ledger = json.loads((folder / "manifest.json").read_text())
    (f,) = (key for key in (name + ".tsv", name + ".tsv.gz") if key in ledger)
    p = folder / f
    data = gzip.decompress(p.read_bytes()) if p.suffix == ".gz" else p.read_bytes()
    check(
        sha256(data).hexdigest() == ledger[f]["sha256"] and len(data) == ledger[f]["bytes"],
        "modified result",
    )
    return rows(p)


def index(folder, name, columns):
    data = table(folder, name)
    result = {tuple(r[k] for k in columns.split()): r for r in data}
    check(len(data) == len(result), "duplicate " + name)
    return result


def align(counts):
    m = rows(STUDY / "older_kew/identity/accepted.tsv.gz")
    left = {int(r["left"]): r["runs"].encode() for r in m if r["version"] == "2.1"}
    corr = {int(r["left"]) for r in m if r["version"] == "2.1" and r["correction_list"] == "1"}
    right = {
        int(r["left"]): r["right"].encode()
        for r in rows(STUDY / "g27/g23/inputs/matching.tsv.gz")
        if (r["peer"], r["policy"]) == ("nuclear", "literal_runs")
    }
    base = left.keys() & right.keys()
    check(
        len(base) == 5819
        and len(corr) == 37
        and corr <= base
        and set(range(231, 264)) & base == INNER | SISTER,
        "wrong historical selection",
    )
    l = {left[i]: i for i in base}
    r = {right[i]: i for i in base}
    fixed = {u["record"]: u for u in rows(STUDY / "voucher2/incidence.tsv.gz")}
    tab = {
        r["identifier"]: r
        for r in rows(STUDY / "older_kew/identity/audit.tsv.gz")
        if r["version"] == "2.1"
    }
    check(
        tab["ERR7618832"]["row"] == "3250"
        and tab["YMES"]["row"] == "9399"
        and "ERR2040757" not in tab,
        "unexpected old run",
    )
    check(
        fixed["tbm014877"]["sample"] == "1kp-YMES"
        and fixed["tbm005792"]["expanded"] == fixed["tbm014877"]["expanded"]
        and fixed["tbm005792"]["literal"] != fixed["tbm014877"]["literal"],
        "YMES is a different record",
    )
    l.update({b"ERR7618832": TARGET, b"YMES": PROXY})
    r.update(
        {fixed["tbm002004"]["tip"].encode(): TARGET, fixed["tbm005792"]["tip"].encode(): PROXY}
    )
    actual = table(counts, "mapping")
    check(len(l) == len(r) == len(actual) == 5821, "mapping size")
    for line in actual:
        i = int(line["tip"])
        check(
            l[line["kew"].encode()] == r[line["z24"].encode()] == i
            and int(line["corrected"]) == int(i in corr),
            "different register",
        )
    return l, r, corr


class Graph:
    def __init__(self, raw, mapping, old, centers=None):
        self.adj = []
        self.vertices = {}
        self.d = {}
        if not raw:
            return
        path = []
        used = Counter()
        selected = {}
        for tok in (OLD if old else CURRENT).findall(raw):
            if tok == b")":
                path.pop()
                continue
            v = len(self.adj)
            self.adj.append([])
            if path:
                self.adj[v].append(path[-1])
                self.adj[path[-1]].append(v)
            if tok == b"(":
                path.append(v)
                continue
            if old:
                pieces = tok.split(b"_")
                names = [x for x in pieces if RUN.fullmatch(x) or x == b"YMES"]
                used.update(names)
                if len(pieces) < 2 or len(names) != 1 or names[0] != pieces[-1]:
                    continue
                key = names[0]
            else:
                used[tok] += 1
                key = tok
            if key in mapping:
                selected[key] = v
        check(not path, "tree closure")
        self.vertices = {mapping[k]: v for k, v in selected.items() if used[k] == 1}
        if TARGET in self.vertices:
            if centers is None:
                centers = INNER | SISTER | {PROXY}
            for p in (centers | {TARGET}) & self.vertices.keys():
                dist = [-1] * len(self.adj)
                q = [self.vertices[p]]
                dist[q[0]] = 0
                for i in q:
                    for j in self.adj[i]:
                        if dist[j] < 0:
                            dist[j] = dist[i] + 1
                            q.append(j)
                check(len(q) == len(dist), "unconnected original tree")
                self.d[p] = {u: dist[v] for u, v in self.vertices.items()}

    def calls(self, x, c, d):
        e, a, b = self.d[TARGET], self.d[x], self.d[c]
        ea, eb, ab = e[x], e[c], a[c]

        def letter(t):
            p = ea + b[t]
            q = eb + a[t]
            r = ab + e[t]
            if p == q == r:
                return 3
            if p < q and q == r:
                return 0
            if q < p and p == r:
                return 1
            if r < q and q == p:
                return 2
            raise ValueError("non-additive distance")

        return [letter(t) for t in d]


def compare(counts, early, trees, outside=None):
    km, zm, changed = align(counts)
    names = {r["gene"]: r for r in rows(STUDY / "g36/originals.tsv") if r["release"] == "2.1"}
    coverage = index(counts, "coverage", "policy view position")
    own = index(counts, "own", "policy view position a c")
    joint = index(counts, "joint", "policy view position a c")
    partitions = {}
    if outside:
        for record in table(outside, "partition"):
            j = int(record["position"])
            ids = [int(s) for s in record["tips"].split(",")]
            pairs = record["pairs"].split(",")
            word = record["word"]
            check(
                len(set(ids)) == len(ids) == int(record["d"]) and len(word) == 2 * len(pairs),
                "invalid exterior trace",
            )
            for m, pair in enumerate(pairs):
                a, c = map(int, pair.split("/"))
                registry = partitions.setdefault((j, a, c), {})
                for i in ids:
                    check(i not in registry, "exterior repeated")
                    registry[i] = word[2 * m : 2 * m + 2]
    location = trees / "z24-loci/topologies.tsv.gz"
    (meta,) = [
        v
        for v in map(json.loads, (STUDY / "topologies/sources.jsonl").read_text().splitlines())
        if v["panel"] == "z24-loci"
    ]
    check(
        sha256(location.read_bytes()).hexdigest() == meta["gzip_sha256"]
        or sha256(gzip.decompress(location.read_bytes())).hexdigest() == meta["numeric_sha256"],
        "different Z24 panel",
    )
    genes = [r["gene"] for r in rows(STUDY / "maundia/loci.tsv")]
    total = Counter()
    with gzip.open(location, "rb") as f:
        check(f.readline() == b"locus\ttree\n", "columns")
        for j, (name, row) in enumerate(zip(genes, f, strict=True)):
            gene, z = row.rstrip().split(b"\t")
            check(gene.decode() == name, "locus alignment")
            k = None
            if name in names:
                k = (early / ("2.1-" + name + ".tree")).read_bytes()
                check(sha256(k).hexdigest() == names[name]["sha256"], "changed original")
            graphs = (Graph(k, km, True), Graph(z, zm, False))
            first, second = [set(g.vertices) for g in graphs]
            for mode, group in (("all", set()), ("omit", changed)):
                for view, available in (
                    ("kew", first),
                    ("z24", second),
                    ("paired", first & second),
                ):
                    x = available & INNER
                    c = available & SISTER
                    d = sorted(available - {TARGET, PROXY} - INNER - SISTER - group)
                    label = mode, view, str(j)
                    observed = coverage.pop(label)
                    expected = [
                        int(k is not None),
                        int(TARGET in available),
                        int(PROXY in available),
                        len(x),
                        len(c),
                        len(d),
                    ]
                    check(
                        [
                            int(observed[field])
                            for field in ("kew_file", "e", "proxy", "a", "c", "d")
                        ]
                        == expected,
                        "wrong observation scope",
                    )
                    digest = sha256(
                        sum(1 << i for i in d).to_bytes(2560, "little").hex().encode()
                    ).hexdigest()
                    check(digest == observed["outside_sha256"], "changed outer membership")
                    if TARGET not in available or not d:
                        continue
                    for i, h in product(x | (available & {PROXY}), c):
                        idx = (*label, str(i), str(h))
                        if view == "paired":
                            old, new = [g.calls(i, h, d) for g in graphs]
                            if outside and mode == "all" and i != PROXY:
                                registry = partitions.pop((j, i, h))
                                check(
                                    set(registry) == set(d)
                                    and all(
                                        registry[u] == V[a] + V[b]
                                        for u, a, b in zip(d, old, new, strict=True)
                                    ),
                                    "wrong exterior partition",
                                )
                                total["trace"] += len(d)
                            counts0 = Counter(zip(old, new, strict=True))
                            logged = joint.pop(idx)
                            check(
                                all(
                                    int(logged[V[s] + V[t]]) == counts0[s, t]
                                    for s, t in product(range(4), repeat=2)
                                ),
                                "shared direction mismatch",
                            )
                        else:
                            logged = own.pop(idx)
                            counts0 = Counter(graphs[int(view == "z24")].calls(i, h, d))
                            check(
                                all(int(logged[V[s]]) == counts0[s] for s in range(4)),
                                "separate direction mismatch",
                            )
                        total[view] += 1
            if j % 100 == 0:
                print(j, "direct distance rows", sum(total.values()), flush=True)
    check(not (own or joint or coverage or partitions), "extra observations")
    print("Direct numerical match", dict(total))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--counts", type=Path, default=COUNT)
    p.add_argument("--early", type=Path, required=True)
    p.add_argument("--trees", type=Path, required=True)
    p.add_argument("--outside", type=Path)
    a = p.parse_args()
    compare(a.counts, a.early, a.trees, a.outside)
