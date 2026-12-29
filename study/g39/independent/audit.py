"""Independent G39 enumeration. Use the public numeric loci bundle only."""

import argparse
import csv
import gzip
import io
import json
import re
import subprocess
import tempfile
from collections import Counter, defaultdict
from contextlib import contextmanager
from hashlib import sha256
from math import prod
from pathlib import Path

NODE = "i10-n00065"
PANELS = (
    "z24-loci",
    "onekp-loci",
    "z24-raw",
    "z24-contracted",
    "z24-retained",
    "z24-literal",
    "onekp-uncontracted",
)
BASE = {"z24-retained": "z24-loci", "z24-contracted": "z24-raw", "onekp-uncontracted": "onekp-loci"}
A = set(range(31, 332))
R = set(range(116, 122))
L = A - R
C = set(range(332, 4281)) | {17018}
D = set(range(1, 20476)) - A - C
NEAR = D - set(range(1, 31)) - {4756}
COLUMNS = "node panel question unit record tip locus x z y d xz xy yz u"


def require(ok, text):
    if not ok:
        raise ValueError(text)


def rows(path):
    with gzip.open(path, "rt", encoding="ascii", newline="") as stream:
        yield from csv.DictReader(stream, delimiter="\t")


@contextmanager
def write_table(path, header):
    with (
        path.open("wb") as file,
        gzip.GzipFile(filename="", fileobj=file, mode="wb", mtime=0) as raw,
        io.TextIOWrapper(raw, encoding="ascii", newline="") as stream,
    ):
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(header.split())
        yield writer.writerow


def signature(ids):
    return sha256("\0".join(sorted(ids)).encode("ascii")).hexdigest()[:20]


def register(study):
    """Reconstruct the relevant G10 zones and G28 optional units before counting."""
    root = study / "g28/results"
    incidence = {
        r["record"]: (r["study"], int(r["tip"])) for r in rows(study / "voucher2/incidence.tsv.gz")
    }
    sets = {r["key"]: set(filter(None, r["units"].split(","))) for r in rows(root / "sets.tsv.gz")}
    choices = {}
    for r in rows(root / "claims.tsv.gz"):
        if r["node"] == NODE:
            low, high = sets[r["bands"].split("/")[0]], sets[r["bands"].split("/")[-1]]
            require(r["status"] == "many" and len(low) == 61, "invalid frozen scope")
            choices[r["layer"]] = high - low
    require(
        choices["working"] < choices["strict"]
        and len(choices["working"]) == 91
        and len(choices["strict"]) == 148,
        "optional IDs",
    )
    scaffold = {65: A, 66: L, 655: R, 666: C, 8565: NEAR}
    observed = defaultdict(set)
    paths = {}
    for r in rows(study / "g27/g23/inputs/scaffold.tsv.gz"):
        tracks = (paths.get(r["parent"], set()) | {int(r["node"][5:])}) & (scaffold.keys() | {67, 236})
        paths[r["node"]] = tracks
        if r["left"]:
            left = int(r["left"])
            require(incidence[r["id"]] == ("kew4", left), "G10 order")
            for n in tracks:
                observed[n].add(left)
    require(
        all(observed[k] == v for k, v in scaffold.items())
        and 88 in observed[67]
        and 253 in observed[236],
        "G10 original children, sister or exterior",
    )
    focal = defaultdict(dict)
    anchor = defaultdict(dict)
    blocks = {}
    for r in rows(root / "units.tsv.gz"):
        records = r["records"].split(",")
        unit = r["unit"]
        require(unit == "tbu" + signature(records), "unit signature")
        if unit in choices["strict"]:
            require(not r["anchor"], "optional anchor")
            blocks[unit] = r["block"]
            for record in records:
                s, tip = incidence[record]
                require(unit not in focal[s], "repeated occurrence")
                focal[s][unit] = (record, tip)
        if r["anchor"]:
            left = incidence[r["anchor"]][1]
            for record in records:
                s, tip = incidence[record]
                if s != "kew4":
                    require(left not in anchor[s], "ambiguous anchor")
                    anchor[s][left] = tip
    require({k: len(v) for k, v in focal.items()} == {"nuclear": 138, "onekp": 24}, "optional sources")
    require(
        len(set(blocks.values())) == 130 and len({blocks[x] for x in choices["working"]}) == 81,
        "unexpected blocks",
    )
    refs = defaultdict(dict)
    for r in rows(study / "g27/g23/inputs/matching.tsv.gz"):
        if r["policy"] in ("same_unit", "literal_runs"):
            k = (r["peer"], r["policy"])
            refs[k][int(r["left"])] = int(r["right"])
    require(all(refs[s, "same_unit"] == anchor[s] for s in anchor), "anchor map")
    require(refs["nuclear", "literal_runs"].items() <= anchor["nuclear"].items(), "run restriction")
    return focal, refs, blocks, choices


def tests(panel, refs):
    """Class i is the partner of the optional tip e for direction i."""
    z24 = panel.startswith("z24-")
    study = "nuclear" if z24 else "onekp"
    policy = "literal_runs" if panel == "z24-literal" else "same_unit"
    pairs = refs[study, policy]
    a, l, r, c, d, near = ({pairs[x] for x in group if x in pairs} for group in (A, L, R, C, D, NEAR))
    conditions = {"O": (a, c, d), "I": (c, l, r), "Ostar": (a, c, near)}
    if not z24:
        require(
            a == {579, 584} and pairs[88] == 579 and pairs[253] == 584 and not r, "OneKP inner controls"
        )
        conditions.update(O579=({579}, c, d), O584=({584}, c, d), Iprojected=(c, {579}, {584}))
    return study, conditions


def source(folder, meta, f, queries, targets):
    """Stream loci to the counter, keeping independent group occupancies for checking."""
    print(len(queries), file=f)
    for groups in queries.values():
        for group in (*groups, targets):
            print(len(group), *sorted(group), file=f)
    loci = []
    digest = sha256()
    with gzip.open(folder / "topologies.tsv.gz", "rb") as raw:
        header = raw.readline()
        require(header == b"locus\ttree\n", "unexpected header")
        digest.update(header)
        for line in raw:
            digest.update(line)
            locus, tree = line.decode("ascii").strip().split("\t")
            present = set(map(int, re.findall("[0-9]+", tree)))
            sizes = {q: tuple(len(g & present) for g in groups) for q, groups in queries.items()}
            loci.append((locus, sizes, present & targets))
            print(locus, tree, file=f)
    require(digest.hexdigest() == meta["numeric_sha256"] and len(loci) == meta["loci"], "changed trees")
    f.seek(0)
    return loci


def consume(stream, put, panel, loci, queries, by_tip):
    coverage = Counter()
    n = 0
    for locus, sizes, present in loci:
        for i, q in enumerate(queries):
            for tip in sorted(by_tip):
                gene, *raw = stream.readline().split()
                test, code, e, t1, t2, t3, a, b, c, u = map(int, raw)
                require(gene == locus and code == tip and i == test, "misaligned counter output")
                require(e == int(tip in present) and (t1, t2, t3) == sizes[q], "different visibility")
                # For O: e,A,C,D. For I: L,R,e,C. The partner of e for IA is C.
                size = (e, t1, t2, t3) if q[0] == "O" else (t2, t3, e, t1)
                require(min(a, b, c, u) >= 0 and a + b + c + u == prod(size), "denominator")
                unit, record = by_tip[tip]
                put((NODE, panel, q, unit, record, tip, locus, *size, a, b, c, u))
                n += 1
                coverage[q, unit] += int(all(size))
                if q == "O":
                    coverage["seen", unit] += e
                    coverage["direct_both", unit] += int(all(size) and all(sizes["I"]))
    require(stream.readline() == "", "extra counter output")
    return coverage, n


def replay(args):
    study = args.root / "study"
    focal, refs, _, _ = register(study)
    source_index = {
        v["panel"]: v
        for v in map(json.loads, (study / "topologies/sources.jsonl").read_text().splitlines())
    }
    census = {
        (r["panel"], r["unit"]): r
        for r in rows(study / "expand_scope/focus.tsv.gz")
        if r["layer"] == "strict"
    }
    mapping = {
        "O": "direct_out",
        "I": "direct_in",
        "Ostar": "near_out",
        "Iprojected": "projected_in",
        "seen": "seen",
        "direct_both": "direct_both",
    }
    args.out.mkdir(parents=True, exist_ok=True)
    with write_table(args.out / "cells.tsv.gz", COLUMNS) as put:
        for panel in PANELS:
            peer, queries = tests(panel, refs)
            name = "z24-loci" if panel == "z24-literal" else panel
            by_tip = {tip: (unit, r) for unit, (r, tip) in focal[peer].items()}
            require(len(by_tip) == len(focal[peer]), "duplicated optional tip")
            with tempfile.TemporaryFile(mode="w+", encoding="ascii", dir=args.out) as f:
                loci = source(args.trees / name, source_index[name], f, queries, set(by_tip))
                with subprocess.Popen(
                    [args.counter.resolve()] + (["--enumerate"] if peer == "onekp" else []),
                    stdin=f,
                    stdout=subprocess.PIPE,
                    text=True,
                    encoding="ascii",
                ) as proc:
                    try:
                        coverage, n = consume(proc.stdout, put, panel, loci, queries, by_tip)
                        require(proc.wait() == 0, "counter error")
                    finally:
                        if proc.poll() is None:
                            proc.kill()
            for (q, unit), amount in coverage.items():
                if q in mapping:
                    expected = census[BASE.get(panel, panel), unit]
                    require(amount == int(expected[mapping[q]]), "unregistered occupancy")
            print(panel, n, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path("."))
    parser.add_argument("--trees", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--counter", type=Path, required=True)
    replay(parser.parse_args())
