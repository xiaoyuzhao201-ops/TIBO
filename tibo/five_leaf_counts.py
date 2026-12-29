"""G43. Recover the three working-layer conflicts and enumerate all five-leaf views."""

import argparse
import subprocess
from collections import Counter
from math import prod
from pathlib import Path
from tempfile import TemporaryDirectory, TemporaryFile

from .benchmark import deliver
from .boundary_counts import CELL, MATRIX_FIELDS, contents, indexed
from .boundary_input import STUDY, Design
from .early_decisions import source
from .five_leaf_theory import ALPHABET, LABELS, PAIRS, THEORY, TRIPLES, check_witness
from .published_panels import numerical
from .systematics import dump, ensure, rows, tsv

HOME = STUDY / "g43"
COUNTS = HOME / "counts"
VERSION = "g20261227.43"
PRIMARY = "z24-loci"
PANELS = tuple(sorted((PRIMARY, "z24-retained", "z24-contracted", "z24-raw")))
NODES = ("i10-n00496", "i10-n08258", "i10-n08415")
COLUMNS = tuple(q + "_" + v for q in ("OL", "OR", "I") for v in ALPHABET)
KEYS = ("panel", "node", "unit", "position")
MATRIX = ("l", "r", "e", "c", "d", *COLUMNS)
TIPS = tuple("tip_" + x for x in LABELS)
METRIC = tuple("dist_" + p for p in PAIRS)


class Conflicts:
    def __init__(self, *, read=None):
        """Accept a verified TEL row reader, keeping the original file-based entry point."""
        base = Design(read=read)
        decisions = (
            read("g40.scores.blocks")
            if read is not None
            else rows(source(STUDY / "g40/scores", "blocks.tsv.gz"))
        )
        chosen = [
            (r["node"], r["block"])
            for r in decisions
            if r["layer"] == "working" and r["split_in"] == r["split_out"] == "1"
        ]
        ensure(sorted(k for k, _ in chosen) == list(NODES), "different G40 dual-requirement scope")
        self.arms = {}
        self.cases = {}
        self.anchors = set(base.registered["nuclear"].values())
        self.sample_order = {node: list(base.available(node, PRIMARY)) for node in NODES}
        for node, b in sorted(chosen):
            l, r, c = map(set, base.arms(node, PRIMARY))
            d = self.anchors - (l | r | c)
            self.arms[node] = (l, r, c, d)
            ensure(base.blocks[b] <= base.claims["working"][node].optional, "partial G40 block")
            for unit in sorted(base.blocks[b]):
                sample = base.samples[unit]
                ensure(set(sample) == {"nuclear"}, "unexpected additional study")
                record, tip = sample["nuclear"]
                self.cases[node, unit] = {"block": b, "record": record, "tip": tip}
        ensure(len(self.cases) == 6 and len(self.anchors) == 8124, "changed G43 registration")
        markers = (
            read("g40.counts.markers")
            if read is not None
            else rows(source(STUDY / "g40/counts", "markers.tsv.gz"))
        )
        self.loci = [r["locus"] for r in markers if r["panel"] == PRIMARY]
        ensure(len(self.loci) == len(set(self.loci)) == 353, "marker identities")

    def plan(self):
        yield f"9524 {len(self.anchors)} {len(self.cases)} {len(self.loci)}"
        yield " ".join(map(str, sorted(self.anchors)))
        for (node, _), meta in self.cases.items():
            yield str(meta["tip"])
            for arm in self.arms[node][:3]:
                yield " ".join(map(str, [len(arm), *sorted(arm)]))

    def units(self):
        for (node, unit), meta in self.cases.items():
            yield {
                "node": node,
                "unit": unit,
                **meta,
                **{
                    k: ",".join(map(str, sorted(v)))
                    for k, v in zip("LRCD", self.arms[node], strict=True)
                },
            }


def compiled(exe):
    subprocess.run(
        [
            "c++",
            "-O3",
            "-std=c++17",
            "-Wall",
            "-Wextra",
            "-pedantic",
            str(STUDY.parent / "tools/five_leaf.cpp"),
            "-o",
            str(exe),
        ],
        check=True,
    )


def archived(panel, d, folder):
    archive = STUDY / ("g40" if panel == PRIMARY else "g41") / "counts"
    ledger = {
        (r["node"], r["question"]): r
        for r in rows(source(archive, "ledger.tsv.gz"))
        if r["panel"] == panel and r["node"] in NODES
    }
    old = {}
    with (folder / (panel + ".bin.gz")).open("rb") as f:
        for r in indexed(folder, panel):
            node, q = r["node"], r["question"]
            if node not in NODES:
                continue
            ensure(
                {k: r[k] for k in MATRIX_FIELDS} == ledger.pop((node, q)),
                "different G40/G41 integer block",
            )
            raw = contents(f, r)
            order = d.sample_order[node]
            ensure(
                len(order) == int(r["units"]) and len(d.loci) == int(r["loci"]),
                "changed dimensions",
            )
            for target, u in d.cases:
                if target == node:
                    j = order.index(u)
                    old[node, u, q] = [
                        CELL.unpack_from(raw, (i * len(order) + j) * CELL.size)
                        for i in range(len(d.loci))
                    ]
    ensure(not ledger and len(old) == 2 * len(d.cases), "missing source block")
    return old


def marginal(cell):
    l, r, e, c, d, *counts = cell
    ol, orr, inner = counts[:4], counts[4:8], counts[8:]
    return {
        "O": (e, l + r, c, d, *(a + b for a, b in zip(ol, orr, strict=True))),
        "I": (l, r, e, c, *inner),
    }


def validate(cell, patterns):
    ensure(len(cell) == 17 and min(cell) >= 0 and cell[2] <= 1, "bad five-leaf dimensions")
    l, r, e, c, d = cell[:5]
    joint = prod(cell[:5])
    ensure(
        all(p in THEORY and v > 0 for p, v in patterns.items()) and sum(patterns.values()) == joint,
        "five-leaf coverage or impossible pattern",
    )
    for j, (expected, repeat) in enumerate(
        ((l * e * c * d, r), (r * e * c * d, l), (l * r * e * c, d))
    ):
        counts = cell[5 + 4 * j : 9 + 4 * j]
        ensure(sum(counts) == expected, "wrong four-leaf denominator")
        for k, v in zip(ALPHABET, counts, strict=True):
            ensure(
                sum(n for p, n in patterns.items() if p[j] == k) == v * repeat,
                "wrong replicated margin",
            )


def read_cell(f, arms, e):
    *cell, n = map(int, f.readline().split())
    ensure(0 <= n <= len(THEORY), "invalid five-leaf output width")
    patterns = {}
    for _ in range(n):
        word, count, *rest = f.readline().decode("ascii").split()
        tip = tuple(map(int, rest[:5]))
        ds = tuple(map(int, rest[5:]))
        ensure(
            word not in patterns
            and tip[2] == e
            and all(k in arm for k, arm in zip((tip[0], tip[1], *tip[3:]), arms, strict=True)),
            "wrong witness roles",
        )
        check_witness(word, tip, ds)
        patterns[word] = (int(count), tip, ds)
    validate(cell, {k: v[0] for k, v in patterns.items()})
    return tuple(cell), patterns


def panel_cells(exe, d, trees, panel):
    data = {}
    with TemporaryFile() as input_file, TemporaryFile() as stream:
        input_file.write(("\n".join(d.plan()) + "\n").encode("ascii"))
        for (marker, raw), original in zip(numerical(trees, panel), d.loci, strict=True):
            ensure(marker == original, "G43 marker ordering")
            input_file.write(raw + b"\n")
        input_file.seek(0)
        subprocess.run([str(exe)], stdin=input_file, stdout=stream, check=True)
        stream.seek(0)
        for i in range(len(d.loci)):
            for (node, u), meta in d.cases.items():
                data[node, u, i] = read_cell(stream, d.arms[node], meta["tip"])
        ensure(not stream.read(1), "unused counter output")
    return data


def run(trees, primary, alternate, out=None):
    d = Conflicts()
    all_patterns, coverage, dense, examples = [], [], [], []
    totals = {}
    with TemporaryDirectory() as tmp:
        exe = Path(tmp) / "five"
        compiled(exe)
        for p in PANELS:
            old = archived(p, d, primary if p == PRIMARY else alternate)
            info = totals[p] = Counter()
            data = panel_cells(exe, d, trees, p)
            for node, unit in d.cases:
                for pos, gene in enumerate(d.loci):
                    key = {"panel": p, "node": node, "unit": unit, "position": pos}
                    cell, patterns = data.pop((node, unit, pos))
                    m = marginal(cell)
                    for q in ("O", "I"):
                        ensure(old[node, unit, q][pos] == m[q], f"marginal disagreement {key} {q}")
                        info["checked_" + q] += 1
                        info["measured_" + q] += int(bool(sum(m[q][4:])))
                    observed = prod(cell[:5])
                    info["five_tuples"] += observed
                    info["joint_rows"] += int(bool(observed))
                    coverage.append({**key, "locus": gene, **dict(zip(MATRIX, cell, strict=True))})
                    joint = dict.fromkeys(TRIPLES, 0)
                    for word, (count, tips, distances) in sorted(patterns.items()):
                        row = {**key, "pattern": word, "count": count}
                        all_patterns.append(row)
                        joint[word[:3]] += count
                        examples.append(
                            {
                                **row,
                                "locus": gene,
                                **dict(zip(TIPS, tips, strict=True)),
                                **dict(zip(METRIC, distances, strict=True)),
                            }
                        )
                    dense.append(
                        {
                            **key,
                            "locus": gene,
                            "measured": int(bool(observed)),
                            "n": observed,
                            **joint,
                        }
                    )
            ensure(not data, "unused G43 rows")
            print(p, dict(info), flush=True)
    ensure(
        len(coverage) == 8472 and sum(v["five_tuples"] for v in totals.values()) == 34020526,
        "G43 coverage",
    )
    products = {
        "patterns": all_patterns,
        "joint": dense,
        "witnesses": examples,
        "margins": coverage,
        "units": list(d.units()),
        "theory.tsv": tsv(THEORY.values()),
        "summary.json": dump(totals),
    }
    return deliver(out or COUNTS, products, out is None)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("trees", "primary", "alternate"):
        parser.add_argument("--" + name, required=True, type=Path)
    parser.add_argument("--out", type=Path)
    print(run(**vars(parser.parse_args())))
