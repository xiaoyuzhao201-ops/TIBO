"""Independent G50 median calculation. Use G40's raw registration, never its optional sample list."""

import argparse
import csv
import gzip
import json
import subprocess
import tempfile
from collections import Counter
from hashlib import sha256
from pathlib import Path

from study.g40.independent.audit import (
    CELL,
    PANELS,
    QUESTIONS,
    feed,
    registration,
    require,
    roles,
    rows,
    sides,
    tree,
)
from tibo.early_decisions import source
from tibo.systematics import tsv

HERE = Path(__file__).resolve().parent
STUDY = HERE.parents[1]
EXPECTED = {"z24-loci": 286349364, "onekp-loci": 13814540, "chen-loci": 3101430}
FIELDS = ["node", "panel", "question", "units", "loci", "sha256"]


def compile_cpp(name, exe):
    subprocess.run(
        [
            "c++",
            "-O3",
            "-std=c++17",
            "-pedantic",
            "-Wall",
            "-Wextra",
            str(HERE / (name + ".cpp")),
            "-o",
            str(exe),
        ],
        check=True,
    )


def panels(*, complement=False):
    units, anchor, _, refs = registration(STUDY)
    requested, _ = roles(STUDY, units)
    scaffold = tree(STUDY, anchor)
    _, children, parent = scaffold
    if complement:
        all_targets = {k for k in children if k and parent[k]}
        require(requested.keys() < all_targets and len(all_targets) == 20473, "G10 non-root scope")
        requested = sorted(all_targets - requested.keys())
        require(len(requested) == 14478, "G55 complement")
    by_record = {
        r["anchor"]: r["unit"] for r in rows(STUDY / "g28/results/units.tsv.gz") if r["anchor"]
    }
    require(len(by_record) == len(anchor) == 20475, "anchor identity")
    for panel, study in PANELS.items():
        ref = refs[study]
        at = {tip: by_record[anchor[left]] for left, tip in ref.items()}
        tips = {u: tip for tip, u in at.items()}
        require(len(ref) == len(at) == len(tips), "matching is not injective")
        cuts = dict(sides(scaffold, ref))
        cases = {}
        totals = Counter()
        for node in requested:
            left, right, sister = cuts[node]
            other = cuts[parent[node]][2] if parent[parent[node]] else []
            chosen = []
            for role, values in zip("LRCD", (left, right, sister, other), strict=True):
                chosen.extend(at[t] for t in values)
                totals[role] += len(values)
            require(len(set(chosen)) == len(chosen), "overlapping anchor roles")
            cases[node] = (left, right, sister, sorted(chosen))
        yield panel, ref, cases, tips, totals


def read_batches(stream, cases, loci):
    hashes = {(node, q): sha256() for node in cases for q in QUESTIONS}
    columns = []
    start = 0
    for node, (_, _, _, units) in cases.items():
        if not units:
            continue
        width = len(units) * CELL.size
        for q in QUESTIONS:
            columns.append((hashes[node, q], start, start + width))
            start += width
    for locus in loci:
        require(stream.readline() == (locus + "\n").encode("ascii"), "numeric locus order")
        data = memoryview(stream.read(start))
        require(len(data) == start, "incomplete integer record")
        for digest, a, b in columns:
            digest.update(data[a:b])
    require(not stream.read(1), "unused median stream")
    return {k: d.hexdigest() for k, d in hashes.items()}


def run_panel(exe, folder, meta, ref, cases, tips):
    manifest = (folder / "manifest.tsv").read_bytes()
    require(sha256(manifest).hexdigest() == meta["manifest_sha256"], "panel manifest")
    with tempfile.TemporaryFile("w+t", encoding="ascii") as f:
        loci = feed(f, meta, folder / "topologies.tsv.gz", ref, cases, tips)
        order = [
            r["locus"]
            for r in csv.DictReader(manifest.decode("ascii").splitlines(), delimiter="\t")
        ]
        require(loci == order and len(loci) == len(set(loci)), "bad locus order")
        with subprocess.Popen([str(exe)], stdin=f, stdout=subprocess.PIPE) as job:
            try:
                calculated = read_batches(job.stdout, cases, loci)
            except BaseException:
                job.terminate()
                raise
            require(job.wait() == 0, "anchor challenge failed")
    return calculated, len(loci)


def count(trees, exe, *, expected=EXPECTED, complement=False):
    meta = {
        r["panel"]: r
        for r in map(json.loads, (STUDY / "topologies/sources.jsonl").read_text().splitlines())
    }
    all_rows = []
    for panel, ref, cases, tips, totals in panels(complement=complement):
        hashes, n = run_panel(exe, trees / panel, meta[panel], ref, cases, tips)
        require(totals.total() * 2 * n == expected[panel], "different challenge scope")
        for (node, q), digest in hashes.items():
            all_rows.append(
                dict(zip(FIELDS, (node, panel, q, len(cases[node][-1]), n, digest), strict=True))
            )
        print(panel, dict(totals), expected[panel], flush=True)
    all_rows.sort(
        key=lambda r: (r["node"], tuple(PANELS).index(r["panel"]), QUESTIONS.index(r["question"]))
    )
    require(len(all_rows) == (86868 if complement else 35970), "incomplete group coverage")
    return tsv(all_rows).encode("ascii")


def run(trees=None, out=None):
    public = HERE / "ledger.tsv.gz"
    if trees:
        with tempfile.TemporaryDirectory() as tmp:
            exe = Path(tmp) / "median"
            compile_cpp("challenge", exe)
            body = count(trees, exe)
        if out is not None:
            with out.open("xb") as f:
                f.write(gzip.compress(body, mtime=0))
        else:
            require(gzip.decompress(public.read_bytes()) == body, "independent result differs")
    else:
        require(out is None, "new ledger needs numeric source trees")
        body = gzip.decompress(public.read_bytes())
        print("Comparing stored ledgers only.")
    require(
        body == gzip.decompress(source(HERE.parent / "counts", "ledger.tsv.gz").read_bytes()),
        "primary and independent integers differ",
    )
    print(sha256(body).hexdigest())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--trees", type=Path)
    parser.add_argument("--out", type=Path)
    run(**vars(parser.parse_args()))
