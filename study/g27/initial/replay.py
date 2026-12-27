"""Reconstruct both registrations from public numeric topologies. Run at repo root."""

import argparse
import csv
import gzip
import hashlib
import io
import json
import os
import re
import subprocess
import zipfile
from collections import defaultdict
from itertools import chain
from pathlib import Path
from typing import NamedTuple

G23 = Path("study/g23/inputs")
V2 = Path("study/voucher2")
NZ = 9512
NK = 20475
N = 353
LEFT = 4369
RIGHT = 9468
ZIPID = "4f6986218317925884851da4e7f498857e97279165b0f84bcd4063b27873f40a"
FILES = {
    "z24": "z24-loci",
    "z24retained": "z24-retained",
    "z24cut": "z24-contracted",
    "z24raw": "z24-raw",
}
PAIR = ("paired_kew4", "paired_nuclear")
POLICIES = ("same_unit", "literal_runs")
VERSIONS = ("expanded", "scoped")
MAIN = (*FILES, *PAIR)
SOURCES = [
    *(G23 / (s + ".tsv.gz") for s in ["candidates", "scaffold", "matching"]),
    V2 / "matching_delta.tsv",
    V2 / "changes.tsv",
    Path("site/data/nuclear.json.gz"),
]


def check(ok, context):
    if not ok:
        raise ValueError(context)


def table(p):
    with (
        gzip.open(p, "rt", encoding="utf-8")
        if p.suffix == ".gz"
        else p.open(encoding="utf-8")
    ) as f:
        yield from csv.DictReader(f, delimiter="\t")


def digest(p):
    h = hashlib.sha256()
    with p.open("rb") as f:
        for data in iter(lambda: f.read(1 << 20), b""):
            h.update(data)
    return h.hexdigest()


def dump(p, x):
    p.write_bytes((json.dumps(x, sort_keys=True, indent=2) + "\n").encode())


def identities():
    return {str(p): digest(p) for p in SOURCES}


class Scope(NamedTuple):
    a: tuple
    b: tuple
    c: tuple
    up: str
    state: str

    @property
    def visible(self):
        return self.state in ("direct", "changed_sister")


class Context:
    def __init__(self):
        self.order = {}
        for r in table(G23 / "candidates.tsv.gz"):
            key = r["node"]
            check(key not in self.order, "repeat candidate")
            self.order[key] = {k: r[k] for k in ("id", "samples", *MAIN)}
        self.parent = {}
        self.children = defaultdict(list)
        self.tips = {}
        self.names = {}
        root = ""
        for row in table(G23 / "scaffold.tsv.gz"):
            v, p = row["node"], row["parent"]
            check(
                v not in self.parent
                and (p in self.parent or not self.parent and not p),
                "scaffold order",
            )
            self.parent[v] = p
            if not p:
                root = v
            else:
                self.children[p].append(v)
            if row["left"]:
                tip = int(row["left"])
                check(
                    row["sample"] == f"k4-s{tip:05d}" and tip not in self.tips,
                    "Kew label",
                )
                self.tips[tip] = v
                self.names[v] = row["id"]
            elif p:
                check(self.order[v]["id"] == row["id"], "scaffold candidate identity")
        self.root = root
        check(
            len(self.order) == NK - 2
            and len(self.parent) == 2 * NK - 1
            and set(self.tips) == set(range(1, NK + 1)),
            "scaffold size",
        )
        check(
            set(self.order) == set(self.children) - {root}
            and all(len(c) == 2 for c in self.children.values()),
            "not binary",
        )
        self.desc = {v: (t,) for t, v in self.tips.items()}
        for v in reversed(self.parent):
            if v in self.children:
                a, b = self.children[v]
                self.desc[v] = self.desc[a] + self.desc[b]
                if v != root:
                    check(
                        int(self.order[v]["samples"]) == len(self.desc[v]),
                        "sample size",
                    )
                    ident = (
                        "tbc"
                        + hashlib.sha256(
                            "\0".join(
                                sorted(self.names[self.tips[t]] for t in self.desc[v])
                            ).encode()
                        ).hexdigest()[:20]
                    )
                    check(ident == self.order[v]["id"], "candidate identity")
        with gzip.open("site/data/nuclear.json.gz") as f:
            peers = [r[2] for r in json.load(f)["rows"] if r[2]]
        check(
            len(set(peers)) == len(peers) == NZ and peers[RIGHT - 1] == "s31858",
            "Z24 label",
        )
        delta = list(table(V2 / "matching_delta.tsv"))
        check(
            sorted(
                (
                    r["policy"],
                    r["peer"],
                    int(r["left"]),
                    int(r["right"]),
                    r["peer_sample"],
                )
                for r in delta
            )
            == sorted((p, "nuclear", LEFT, RIGHT, "s31858") for p in POLICIES),
            "unexpected change",
        )
        changes = {
            r["sample"]: r for r in table(V2 / "changes.tsv") if r["rule"] == "exact"
        }
        first, second, third = (
            changes[s] for s in ("k4-s04368", "k4-s04369", "s31858")
        )
        check(
            len(changes) == 3
            and len({r["unit_before"] for r in changes.values()}) == 3
            and first["unit_after"] == first["unit_before"]
            and second["unit_after"] == third["unit_after"] != first["unit_after"],
            "registration",
        )
        for tip, r in [(4368, first), (LEFT, second)]:
            check(self.names[self.tips[tip]] == r["record"], "anchor record")
        maps = {p: {} for p in POLICIES}
        for row in table(G23 / "matching.tsv.gz"):
            p = row["policy"]
            if row["peer"] != "nuclear" or p not in POLICIES:
                continue
            i, j = int(row["left"]), int(row["right"])
            check(
                i in self.tips
                and i not in maps[p]
                and 0 < j <= NZ
                and peers[j - 1] == row["peer_sample"],
                "pair identity",
            )
            maps[p][i] = j
        check(
            maps["literal_runs"].items() <= maps["same_unit"].items(), "scope nesting"
        )
        self.maps = {}
        self.scope = {}
        for p, n in zip(POLICIES, (8123, 7272), strict=True):
            m = maps[p]
            check(
                len(m) == len(set(m.values())) == n
                and {4368, LEFT}.isdisjoint(m)
                and RIGHT not in m.values(),
                "old map",
            )
            for v, links in zip(VERSIONS, (m, m | {LEFT: RIGHT}), strict=True):
                self.maps[p, v] = links
                self.scope[p, v] = self.project(links)
                check(
                    sum(t.visible for t in self.scope[p, v].values()) == len(links) - 2,
                    "projection cardinality",
                )
            check(
                self.project(
                    {i: j for i, j in self.maps[p, "scoped"].items() if i != LEFT}
                )
                == self.scope[p, "expanded"],
                "reverse projection",
            )

    def project(self, links):
        leaves = {v: tuple(i for i in g if i in links) for v, g in self.desc.items()}
        result = {}
        for v in self.order:
            a, b = (leaves[t] for t in self.children[v])
            child = v
            up = self.parent[v]
            c = ()
            while up:
                x, y = self.children[up]
                c = leaves[y if x == child else x]
                if c:
                    break
                child, up = up, self.parent[up]
            if not a or not b:
                state = "missing_" + ("a" if not a else "") + ("b" if not b else "")
            elif not up:
                state = "projected_root"
            elif up != self.parent[v]:
                state = "changed_sister"
            else:
                state = "direct"
            result[v] = Scope(a, b, c, up, state)
        return result

    def edges(self, p, v):
        return {k: s for k, s in self.scope[p, v].items() if s.visible}

    def queries(self, p, v):
        tests = {k: s[:3] for k, s in self.edges(p, v).items()}
        if v == "expanded":
            for k, new in self.edges(p, "scoped").items():
                small = tuple(tuple(i for i in t if i != LEFT) for t in new[:3])
                if tests.get(k) != small:
                    tests["removed_" + k] = small
        return tests


def trees(z, folder):
    base = f"TIBO-numeric-trees-r1/data/{folder}/"
    manifest = csv.DictReader(
        io.StringIO(z.read(base + "manifest.tsv").decode()), delimiter="\t"
    )
    with gzip.GzipFile(fileobj=z.open(base + "topologies.tsv.gz")) as f:
        check(f.readline() == b"locus\ttree\n", "header")
        bound = NK if folder == "loci" else NZ
        for row, line in zip(manifest, f, strict=True):
            key, tree = line.rstrip().split(b"\t")
            check(key.decode() == row["locus"], "locus pairing")
            ids = set(map(int, re.findall(rb"\d+", tree)))
            check(
                len(ids) == int(row["tips"]) == 1 + tree.count(b",")
                and min(ids) > 0
                and sum(i > bound for i in ids) == int(row["external"]),
                "manifest count",
            )
            if folder != "loci":
                check(max(ids) <= NZ + 12, "Z24 external range")
            yield key.decode(), tree, ids


def binary(p, v, col):
    return f"{p}-{v}-{col}.bin"


def count(archive, scratch):
    check(digest(archive) == ZIPID, "numeric tree archive")
    ctx = Context()
    scratch.mkdir(exist_ok=True, parents=True)
    scratch = scratch.resolve()
    program = scratch / "counter"
    subprocess.run(
        [
            "c++",
            "-O3",
            "-std=c++17",
            "-Wall",
            "-Wextra",
            str(Path(__file__).with_name("counter.cpp")),
            "-o",
            program,
        ],
        check=True,
        env={**os.environ, "TMPDIR": str(scratch)},
    )
    outputs = {}
    trace = {}
    with zipfile.ZipFile(archive) as z:
        for p, columns in [(POLICIES[0], (c,)) for c in FILES] + [
            (p, PAIR) for p in POLICIES
        ]:
            pair = columns == PAIR
            print(p, columns, flush=True)
            new = ctx.maps[p, "scoped"]
            profile = p + "_paired" if pair else columns[0]
            obs = []
            size = scratch / "trees"
            with size.open("wb") as f:
                left = trees(z, "loci" if pair else FILES[profile])
                right = (
                    trees(z, FILES["z24"])
                    if pair
                    else ((None, b"-", set()) for i in range(N))
                )
                for (key, a, x), (gene, b, y) in zip(left, right, strict=True):
                    check(not pair or gene == key, "locus order")
                    allowed = {
                        i
                        for i, j in new.items()
                        if (i in x and j in y if pair else j in x)
                    }
                    visible = int(LEFT in allowed)
                    external = 0 if pair else sum(i > NZ for i in x)
                    obs.append([key, visible, len(allowed) - visible, external])
                    f.write(a + b" " + b + b"\n")
            check(len(obs) == N and len({r[0] for r in obs}) == N, "locus number")
            trace[profile] = obs
            for v in VERSIONS:
                links = ctx.maps[p, v]
                pos = {t: i for i, t in enumerate(links)}
                mapping = (
                    list(links.items())
                    if pair
                    else [(i, 0) for i in chain(links.values(), range(NZ + 1, NZ + 13))]
                )
                tests = ctx.queries(p, v)
                paths = [scratch / binary(p, v, col) for col in columns]
                query = scratch / "query"
                with query.open("wb") as f:
                    f.write(f"{len(mapping)} {len(tests)} {N}\n".encode())
                    for i, j in mapping:
                        f.write(f"{i} {j}\n".encode())
                    for groups in tests.values():
                        for group in groups:
                            f.write(
                                (
                                    " ".join(
                                        [str(len(group)), *(str(pos[t]) for t in group)]
                                    )
                                    + "\n"
                                ).encode()
                            )
                    with size.open("rb") as g:
                        for data in iter(lambda: g.read(1 << 20), b""):
                            f.write(data)
                with query.open("rb") as f:
                    subprocess.run([program, *paths], stdin=f, check=True)
                query.unlink()
                for path in paths:
                    check(path.stat().st_size == 40 * N * len(tests), "binary length")
                    outputs[path.name] = digest(path)
                print(v, len(links), len(tests), sum(r[1] for r in obs), flush=True)
            size.unlink()
    dump(
        scratch / "counts.json",
        {"archive": ZIPID, "source": identities(), "cells": outputs, "trace": trace},
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("scratch", type=Path)
    args = parser.parse_args()
    count(args.archive, args.scratch)
