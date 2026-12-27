"""Check terminal labels only. No internal branches, support or root treatment."""

import csv
import re
from collections import Counter
from hashlib import sha256
from pathlib import Path

OLD = "ERR4180185"
NEW = "SRR18139173"
SPECIES = "Maundia triglochinoides"
BASE = "Alismatales_Maundiaceae_Maundia_triglochinoides_"
LEAF = re.compile(rb"(?<=[(,])\s*([^,():;]+)")
HOME = Path(__file__).resolve().parent


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def readtsv(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write_or_verify(name, rows, rebuild):
    data = "".join("\t".join(map(str, row)) + "\n" for row in rows)
    if rebuild:
        (HOME / name).write_text(data, encoding="utf-8")
    else:
        require((HOME / name).read_text(encoding="utf-8") == data, name)


def leaves(data):
    require(
        data.strip().endswith(b";")
        and data.count(b";") == 1
        and all(x not in data for x in [b"'", b'"', b"[", b"]"]),
        "unsupported Newick",
    )
    labels = [t.decode("utf-8").strip() for t in LEAF.findall(data)]
    require(
        len(labels) == data.count(b",") + 1 and all(labels), "incomplete label scan"
    )
    return Counter(labels)


def read_gene_manifest(path):
    rows = readtsv(path)
    ids = {x["Gene_ID"] for x in rows if x["In_tree"] == "Y"}
    require(len(ids) == len(rows) == 353, str(path))
    return ids


def check_loci(folder, rebuild=False):
    hashes = {row["path"]: row["sha256"] for row in readtsv(HOME / "sources.tsv")}
    for cached, relative in [
        ("k3-manifest", "gene_manifest.txt"),
        ("k3.0.tree", "tree/species/treeoflife.3.0.tree"),
    ]:
        require(
            sha256((folder / relative).read_bytes()).hexdigest() == hashes[cached],
            cached,
        )
    genes = read_gene_manifest(folder / "gene_manifest.txt")
    require(
        {p.stem for p in (folder / "tree/gene").glob("*.tree")} == genes,
        "gene filenames",
    )
    tree = leaves((folder / "tree/species/treeoflife.3.0.tree").read_bytes())
    require(len(tree) == 10709 and set(tree.values()) == {1}, "Kew 3.0")
    old, new = BASE + OLD, BASE + NEW
    require([tree[old], tree[new]] == [1, 1], "Maundia in Kew 3.0")
    orders = {s for s in tree if s.startswith("Alismatales_")}
    require(len(orders) == 208, "Alismatales tips")
    tally = Counter()
    rows = [
        [
            "gene",
            "file_sha256",
            "leaves",
            "unique",
            "outside_species_tree",
            "alismatales",
            "ERR4180185",
            "SRR18139173",
            "sorted_labels_sha256",
        ]
    ]
    for gene in sorted(genes):
        raw = (folder / "tree/gene" / f"{gene}.tree").read_bytes()
        labels = leaves(raw)
        missing = labels.keys() - tree.keys()
        require(
            not missing and set(labels.values()) == {1},
            f"{gene} outside species tree or duplicated tips",
        )
        status = (labels[old], labels[new])
        tally[status] += 1
        keys = "\n".join(sorted(labels)) + "\n"
        rows.append(
            [
                gene,
                sha256(raw).hexdigest(),
                sum(labels.values()),
                len(labels),
                len(missing),
                len(orders & labels.keys()),
                *status,
                sha256(keys.encode()).hexdigest(),
            ]
        )
    write_or_verify("loci.tsv", rows, rebuild)
    print("Kew 3.0 (ERR4180185, SRR18139173)", dict(sorted(tally.items())))


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("kew3", type=Path)
    parser.add_argument("--rebuild", action="store_true")
    args = parser.parse_args()
    check_loci(args.kew3, args.rebuild)
