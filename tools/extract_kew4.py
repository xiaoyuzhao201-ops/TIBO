"""Read Kew Tree of Life Explorer 4.0 published topologies and sample metadata only.

Board of Trustees of the Royal Botanic Gardens, Kew. CC BY 4.0.
Cite Baker et al. 2022, doi:10.1093/sysbio/syab035 and Release 4.0.
See docs/research/24-expansion.md for field provenance and caveats.
"""
import argparse
from collections import Counter, defaultdict
import csv
import gzip
from hashlib import sha256
import io
import json
import math
from pathlib import Path
import re
import subprocess

BASE = "https://sftp.kew.org/pub/paftol/releases/4.0/"
FILES = {
    "sequence_manifest.txt": "972b0fa4c4bd1ee3206167565ec697a3e765971a53014bd4208e2b249eaa7eb5",
    "specimen_manifest.txt": "9836d93eb194cbbfefc413d70e524b666b647cfcf08a65a93a94287184feb4e9",
    "treeoflife.4.0.tree": "ff2cdf88a6f46da1f4155b36a4d9a96a838d415f9d609b8c8a284019f6e11b20",
    "treeoflife.all_support_values.4.0.tree": "6715c10b7b845b956d1b15fd00fc81d23dec665621c05c423e324a3b978af7ad",
    "treeoflife.wastral.4.0.tree": "cc61717b13170913664f51f5e219775fe87849cdeee43329014e6fe2e360950a",
}
METRICS = "q1 q2 q3 pp1 pp2 pp3 f1 f2 f3 localPP CULength SULength".split()
OUTGROUP = {"Ephedrales", "Gnetales", "Ginkgoales", "Cycadales", "Pinales"}
COMPOSITE = re.compile(r"[DES]RR\d+(?:_[DES]RR\d+)+")


def require(ok, message):
    if not ok:
        raise ValueError(message)


def url(name):
    return BASE + ("tree/species/" if name.endswith(".tree") else "") + name


def inputs(folder, fetch):
    for name, check in FILES.items():
        path = folder / name
        if not path.exists() and fetch:
            raw = subprocess.check_output(["curl", "-fsSL", "--max-time", "120", "--retry", "2",
                                           "--max-filesize", "6000000", url(name)])
            require(sha256(raw).hexdigest() == check, f"unexpected release file: {name}")
            folder.mkdir(parents=True, exist_ok=True)
            with path.open("xb") as f:
                f.write(raw)
        require(sha256(path.read_bytes()).hexdigest() == check, f"checksum mismatch: {name}")


def read_manifest(path):
    with path.open(encoding="utf-8", newline="") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    require(len(rows) == 20485 and all(None not in row and None not in row.values() for row in rows),
            f"malformed Kew manifest: {path}")
    return rows


def metadata(folder):
    seq = read_manifest(folder / "sequence_manifest.txt")
    vouchers = defaultdict(list)
    for v in read_manifest(folder / "specimen_manifest.txt"):
        vouchers[v["Species_name"]].append(v)
    require(Counter(r["Species_name"] for r in seq) == {k: len(v) for k, v in vouchers.items()},
            "specimen and accession manifests differ")
    counts = Counter(r["Sequence_ID"] for r in seq)
    index = {}
    for number, row in enumerate(seq, 2):
        acc, original = row["Sequence_ID"], row["Species_name"]
        name = original
        flags = []
        if acc == "ERR7619721":
            require(original == "Papuasicyos belensis", "unexpected Papuasicyos record")
            name = "Papuasicyos sp."
            flags.append("tree_manifest_name_conflict")
        if counts[acc] > 1:
            flags.append("reused_accession")
        if row["Repository_name"] == "Kew_internal":
            flags.append("internal_identifier")
        if name.endswith(" sp."):
            flags.append("unidentified_species")
        if len(vouchers[original]) == 1:
            v = vouchers[original][0]
        else:
            v = {}  # A name shared by two samples cannot identify the voucher.
            flags.append("ambiguous_voucher")
        suffix = name.replace(" ", "_").replace("-", "_") + "_" + acc
        require(suffix not in index, f"ambiguous label: {suffix}")
        index[suffix] = dict(scientific_name=name, genus=name.split()[0], accession=acc,
                             source=row["Repository_name"], project=row["Project_name"],
                             data_type=row["Sequence_type"], voucher=v.get("Voucher_information", ""),
                             herbarium=v.get("Collection_ID", ""), specimen_id=v.get("Specimen_ID", ""),
                             specimen_url=v.get("Specimen_URL", ""), manifest_row=str(number),
                             manifest_name=original, review_flag="|".join(flags))
    return index


def support(details, display, weighted):
    data = dict(part.split("=", 1) for part in details[2:-2].split(";")) if details else {}
    require(all(math.isfinite(float(x)) for x in data.values()), "non-finite detail")
    flags = []
    if "q1" in data:
        require(set(data) == set(METRICS), "unexpected ASTRAL annotation")
        nums = {k: float(x) for k, x in data.items()}
        require(data["pp1"] == data["localPP"] and abs(float(display) - nums["pp1"]) <= 0.005001,
                "rounded ASTRAL-IV and detailed tree differ")
        for base in ("q", "pp"):
            values = [nums[base + i] for i in "123"]
            require(abs(sum(values) - 1) < 0.0000011 and min(values) >= -1e-14 and max(values) <= 1,
                    "quartet or posterior values inconsistent")
        total = sum(nums["f" + i] for i in "123")
        require(total > 0 and all(abs(nums["q" + i] - nums["f" + i]/total) < 0.000003
                                  for i in "123"), "quartet normalization check failed")
        if nums["q3"] < 0 or nums["f3"] < 0:
            flags.append("negative_residue")
        if weighted == "-nan":
            flags.append("wastral_nan")
            weighted = ""
        else:
            require(0 <= float(weighted) <= 1, "weighted ASTRAL support out of range")
    else:
        require(set(data) <= {"SULength"} and not display and not weighted, "support mismatch")
        flags.append("no_support_label")
    return {**data, "astral_iv": display, "wastral": weighted, "support_flag": "|".join(flags)}


def parse(folder):
    detailed = (folder / "treeoflife.all_support_values.4.0.tree").read_text().strip()
    skeleton = re.sub(r"'[^']*'", "", detailed)
    labels = [re.findall(r"\)('[^']*')?", detailed)]
    for name in ("treeoflife.4.0.tree", "treeoflife.wastral.4.0.tree"):
        tree = (folder / name).read_text().strip()
        # Exact ordered rooted topology and every tip label. Every closing parenthesis
        # now refers to the same bipartition in all three trees, even across the root.
        require(re.sub(r"\)[^,);]*", ")", tree) == skeleton, "topology or leaf order differs")
        labels.append(re.findall(r"\)([^,);]*)", tree))
    require(all(len(v) == 20484 for v in labels), "node counts differ")
    annotations = iter(zip(*labels))
    tokens = iter(re.findall(r"[(),;]|[a-zA-Z0-9_.-]+", skeleton))

    def visit():
        item = next(tokens)
        if item != "(":
            return item, [], {}
        left = visit()
        require(next(tokens) == ",", "missing separator")
        right = visit()
        require(next(tokens) == ")", "unexpected branching")
        return "", [left, right], support(*next(annotations))

    tree = visit()
    require(next(tokens) == ";" and next(tokens, None) is None and next(annotations, None) is None,
            "tree suffix differs")
    return tree


def tips(node):
    label, children, _ = node
    if label:
        yield label
    for child in children:
        yield from tips(child)


def extract(folder):
    lookup = metadata(folder)
    full = parse(folder)
    outside, crown = full[1]
    out = list(tips(outside))
    labels = list(tips(crown))
    require(len(out) == 10 and {s.split("_")[0] for s in out} == OUTGROUP, "outgroup mismatch")
    require(len(labels) == 20475 and all(s.split("_")[0] not in OUTGROUP for s in labels),
            "unexpected angiosperm coverage")
    require(crown[1][0][0].startswith("Amborellales_Amborellaceae_Amborella_"), "root mismatch")
    for label in out:
        lookup.pop(label.split("_", 2)[2])

    tree, samples = [], []

    def emit(node, parent):
        label, children, metrics = node
        identifier, sid = f"k4-n{len(tree)+1:05}", ""
        if label:
            order, family, suffix = label.split("_", 2)
            row = lookup.pop(suffix)
            sid = f"k4-s{len(samples)+1:05}"
            samples.append(dict(sample=sid, family=family, order=order, label=label, **row))
        scope = "terminal" if label else ("internal" if parent else "original_crown_edge")
        tree.append(dict(id=identifier, parent=parent, sample=sid, scope=scope, **metrics))
        for child in children:
            emit(child, identifier)

    emit(crown, "")
    require(not lookup and len(tree) == 40949, "manifest coverage failed")
    return tree, samples


def write(path, fields, records):
    with path.open("wb") as raw, gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as gz:
        with io.TextIOWrapper(gz, encoding="utf-8", newline="") as stream:
            writer = csv.DictWriter(stream, fields, delimiter="\t", lineterminator="\n")
            writer.writeheader()
            writer.writerows(records)


def export(folder, dest, fetch=False):
    inputs(folder, fetch)
    tree, samples = extract(folder)
    dest.mkdir(exist_ok=True, parents=True)
    node_fields = ["id", "parent", "sample", *METRICS, "astral_iv", "wastral", "scope", "support_flag"]
    sample_fields = ("sample scientific_name genus family order label accession source project data_type "
                     "voucher herbarium specimen_id specimen_url manifest_row manifest_name review_flag").split()
    write(dest / "kew4.tsv.gz", node_fields, tree)
    write(dest / "kew4_samples.tsv.gz", sample_fields, samples)
    info = {
        "title": "Kew Tree of Life Explorer", "release": "4.0", "release_month": "2026-04",
        "credit": "Board of Trustees of the Royal Botanic Gardens, Kew",
        "citation": "Baker et al. (2022) https://doi.org/10.1093/sysbio/syab035 and Release 4.0",
        "license": "https://creativecommons.org/licenses/by/4.0/",
        "notes": BASE + "kew_tree_of_life_release_notes_4.0.txt",
        "source_files": [{"url": url(k), "sha256": v} for k, v in FILES.items()],
        "changes": "Kept the angiosperm subtree in source order. Joined branch annotations and manifests. Added local IDs and flags. No imputation.",
        "counts": {"nodes": len(tree), "outgroup_removed": 10, "samples": len(samples),
                   "names": len({r["scientific_name"] for r in samples}),
                   "multi_run": sum(bool(COMPOSITE.fullmatch(r["accession"])) for r in samples),
                   **{key: len({r[key] for r in samples}) for key in ["genus", "family", "order"]}},
        "sample_flags": Counter(f for r in samples for f in r["review_flag"].split("|") if f),
        "edge_flags": Counter(f for r in tree for f in r.get("support_flag", "").split("|") if f),
        "outputs": {p: sha256((dest / p).read_bytes()).hexdigest()
                    for p in ("kew4.tsv.gz", "kew4_samples.tsv.gz")},
    }
    (dest / "manifest.json").write_text(json.dumps(info, ensure_ascii=False, indent=2)+"\n", encoding="utf-8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache", type=Path)
    parser.add_argument("dest", type=Path)
    parser.add_argument("--fetch", action="store_true", help="Fetch missing Kew trees and manifests only")
    args = parser.parse_args()
    export(args.cache, args.dest, args.fetch)
