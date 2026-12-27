"""Validate and number the unmodified topologies in Kew Tree of Life 3.0."""

import gzip
import json
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory

from . import ROOT
from .benchmark import deliver
from .quartet_rows import encode, parse_published, prune
from .registry import verify_files
from .systematics import check_file, dump, ensure, rows, tsv

META = ROOT / "study/kew3_pair"
SAMPLES = ROOT / "study/maundia"
HOME = ROOT / "study/g32"
INPUTS = HOME / "inputs"
RESULTS = HOME / "results"
VERSION = "g20261227.32"
UNKNOWN = 10710
S = 6174
E = 6175
GENE_SHA = "f3421e632f9ca61a8e4bbedda6903cced1b49277a103c85df40893f1bf331064"
NOTES_SHA = "53c3cd045c9b2d1ce74ab752be0af197fb439d9ee6c7d0ae8c292161ff39e787"


def catalog():
    """Order follows gene_manifest, with one distinct species tree control."""
    lookup = list(rows(SAMPLES / "loci.tsv"))
    ensure(len({r["gene"] for r in lookup}) == len(lookup) == 353, "wrong Kew index")
    return [(0, "species")] + [(i, r["gene"]) for i, r in enumerate(lookup, 1)]


def bridge():
    labels = {}
    for r in rows(META / "pairs.tsv.gz"):
        k = int(r["k3_row"])
        ensure(
            1 <= k <= 10709 and k not in labels and r["runs"] and "," not in r["runs"],
            "invalid correspondence",
        )
        labels[k] = int(r["left"])
    ensure(
        len(labels) == len(set(labels.values())) == 7239
        and E not in labels
        and labels[S] == 43
        and 2640 not in labels,
        "different sample registration",
    )
    return labels


def original(source):
    from study.kew3_pair.check import parse_original

    hashes = {(int(r["release"]), r["type"]): r["sha256"] for r in rows(META / "sources.tsv")}
    with TemporaryDirectory() as folder:
        listing = Path(folder) / "labels.tsv"
        parse_original(source, 3, hashes, listing)
        numbering = {r["label"]: int(r["k3_row"] or UNKNOWN) for r in rows(listing)}
    expected = set(range(1, UNKNOWN + 1)) - {2640}
    ensure(set(numbering.values()) == expected and len(numbering) == 10709, "material coding")
    directory = source / "tree"
    manifest = source / "gene_manifest.txt"
    notes = source / "kew_tree_of_life_release_notes_3.0.txt"
    ensure(
        check_file(manifest) == GENE_SHA and check_file(notes) == NOTES_SHA, "source metadata changed"
    )
    loci = {r["gene"]: r for r in rows(SAMPLES / "loci.tsv")}
    order = catalog()
    ensure(
        [(i, r["Gene_ID"]) for i, r in enumerate(rows(manifest), 1) if r["In_tree"] == "Y"]
        == order[1:],
        "locus order changed",
    )
    trees = []
    ledger = []
    for ordinal, gene in order:
        path = directory / ("gene/" + gene + ".tree" if ordinal else "species/treeoflife.3.0.tree")
        content = path.read_bytes()
        d = sha256(content).hexdigest()
        ensure(
            d == (loci[gene]["file_sha256"] if ordinal else hashes[3, "tree"]),
            "different Kew tree " + gene,
        )
        tree, tags, supports = parse_published(content.decode("utf-8-sig"))
        ensure(tags <= numbering.keys(), "unknown original tip")
        indices = {numbering[t] for t in tags}
        ordered_hash = sha256(("".join(k + "\n" for k in sorted(tags))).encode()).hexdigest()
        if ordinal:
            r = loci[gene]
            ensure(
                len(indices) == int(r["leaves"])
                and ordered_hash == r["sorted_labels_sha256"]
                and (S in indices) == bool(int(r["SRR18139173"]))
                and (E in indices) == bool(int(r["ERR4180185"])),
                "different tip list",
            )
        else:
            ensure(indices == expected, "species tree not complete")
        newick = encode(prune(tree, numbering))
        ensure(
            newick.count(",") + 1 == len(indices) and newick.count("(") == len(supports) + 1,
            "unexpected contraction",
        )
        trees.append({"locus": gene, "tree": newick})
        ledger.append(
            {
                "ordinal": ordinal,
                "locus": gene,
                "source": path.relative_to(source).as_posix(),
                "source_sha256": d,
                "labels_sha256": ordered_hash,
                "leaves": len(indices),
                "internal_edges": len(supports),
                "missing_support": supports.count(None),
                "numeric_sha256": sha256(newick.encode("ascii")).hexdigest(),
            }
        )
        if ordinal % 50 == 0:
            print(gene, ordinal, len(indices), flush=True)
    ref = {
        "release": "Kew 3.0",
        "license": "CC BY 4.0",
        "gene_manifest": GENE_SHA,
        "notes": NOTES_SHA,
        "sequence_manifest": hashes[3, "manifest"],
        "species_tree": hashes[3, "tree"],
        "rows": len(trees),
        "gene_leaves": sum(r["leaves"] for r in ledger if r["ordinal"]),
        "unknown_label_id": UNKNOWN,
        "unused_record": 2640,
    }
    ensure(ref["gene_leaves"] == 2912295, "tip count")
    return {"topologies": trees, "ledger.tsv": tsv(ledger), "source.json": dump(ref)}


def produce(source, folder, verify=False):
    deliver(folder, original(source), verify)


def release_rows(folder):
    verify_files(folder, ("topologies.tsv.gz", "ledger.tsv", "source.json"))
    # Do not rely on the 128 KiB default field limit for Newick rows.
    with gzip.open(folder / "topologies.tsv.gz", "rb") as f:
        ensure(f.readline() == b"locus\ttree\n", "topology header")
        for (ordinal, key), r, line in zip(catalog(), rows(folder / "ledger.tsv"), f, strict=True):
            locus, tree = line.rstrip(b"\n").split(b"\t")
            ensure(
                key == locus.decode("ascii") == r["locus"]
                and ordinal == int(r["ordinal"])
                and sha256(tree).hexdigest() == r["numeric_sha256"],
                "invalid projected tree",
            )
            yield ordinal, key, tree


def kew4(folder):
    source = folder / "loci/topologies.tsv.gz"
    meta = next(
        r
        for r in map(json.loads, (ROOT / "study/topologies/sources.jsonl").read_text().splitlines())
        if r["panel"] == "loci"
    )
    data = gzip.decompress(source.read_bytes())
    ensure(sha256(data).hexdigest() == meta["numeric_sha256"], "different Kew 4.0 source")
    lines = data.splitlines()
    ensure(lines[0] == b"locus\ttree" and len(lines) == 354, "Kew 4.0 number of loci")
    lookup = {}
    for line in lines[1:]:
        locus, tree = line.split(b"\t")
        lookup[locus.decode("ascii")] = tree
    ensure(set(lookup) == {gene for _, gene in catalog()[1:]}, "nonidentical numbering")
    return lookup
