"""按 AngioCal NFos 和发表的样本对提取时间树化石约束，不用分类名称推断节点。

Zuntini & Carruthers (2024), https://doi.org/10.5281/zenodo.10778207
CC BY 4.0。范围、变换和证据差异见 docs/research/28-fossils.md。
"""
import argparse
from collections import Counter
import csv
import gzip
from decimal import Decimal
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path
import re
from xml.etree import ElementTree as ET
from zipfile import ZipFile

if __package__:
    from . import extract_global_times as times
else:
    import extract_global_times as times

DATA = times.DATA.parent
SOURCE = "https://doi.org/10.5281/zenodo.10778207"
ARCHIVES = {
    "Figures_tables_files.zip": "42786688fa88032e7f30a2e57bf100d83752509b82b0144ba58af044695f3adf",
    "Scripts.zip": "d2c54004abd925b9ece6ed40e0368c82d6536cef4b60cc983c0d7865ed3c2edd",
}
BOOK = "Figures_tables_files/Supplementary_Tables.xlsx"
PAIRS = "Scripts/3_Figure_1/New_Calibrations.csv"
CONFIG = "Scripts/2_Calibration/input_for_treePL.treePL"
FIELDS = ("id anchor minimum fossil locator source status sample_a sample_b nfos treepl_id "
          "assignment angio_assignment flags age_quality node_quality reconciliation reference").split()
require = times.require


def workbook(path):
    with ZipFile(path) as archive, ZipFile(BytesIO(archive.read(BOOK))) as book:
        strings = ET.fromstring(book.read("xl/sharedStrings.xml"))
        shared = ["".join(x.itertext()) for x in strings]
        for n, first in [(6, 5), (7, 4)]:
            sheet = ET.fromstring(book.read(f"xl/worksheets/sheet{n}.xml"))
            records = []
            for row in sheet.findall(".//{*}row"):
                number = int(row.get("r"))
                if number < first:
                    continue
                record = {"line": str(number)}
                for cell in row.findall("{*}c"):
                    value = cell.findtext("{*}v")
                    if value is not None:
                        key = cell.get("r").rstrip("0123456789")
                        record[key] = shared[int(value)] if cell.get("t") == "s" else value
                records.append(record)
            yield records


def scripts(path):
    with ZipFile(path) as archive:
        pairs = list(csv.reader(archive.read(PAIRS).decode().splitlines(), delimiter="\t"))
        config = archive.read(CONFIG).decode().splitlines()
    definitions, minima = {}, {}
    for number, line in enumerate(config, 1):
        entry = re.fullmatch(r"(mrca|min)\s*=\s*calibration_(\d+)\s+(.+)", line.strip())
        if entry:
            kind, ident, value = entry.groups()
            target = definitions if kind == "mrca" else minima
            require(int(ident) not in target, f"duplicate {kind} {ident}")
            target[int(ident)] = value, number
    require(len(pairs) == 200 and len(definitions) == 175 and definitions.keys() == minima.keys(),
            "unexpected number of pairs or constraints")
    return pairs, definitions, minima


def load_tree(data):
    labels = {r["label"]: r["sample"] for r in times.read_tsv(data / "genetic/nuclear_samples.tsv.gz")}
    rows = times.read_tsv(data / "dates/tree.tsv.gz")
    tree = {r["id"]: r for r in rows}
    tips = {r["sample"]: r["id"] for r in rows if r["sample"]}
    require(len(labels) == 9512 and len(tree) == len(rows) == 19021 and len(tips) == 9511,
            "unexpected reference tree")
    paths = {}
    for node in rows:
        parent = node["parent"]
        paths[node["id"]] = (paths[parent] if parent else ()) + (node["id"],)

    def anchor(pair):
        a, b = (labels[t] for t in pair)
        require(a != b, "identical tips")
        left, right = paths[tips[a]], paths[tips[b]]
        index = next(i for i, (x, y) in enumerate(zip(left, right)) if x != y)
        require(index > 0, "disconnected samples")
        return a, b, tree[left[index - 1]]
    return anchor


def extract(cache, data):
    for filename, digest in ARCHIVES.items():
        require(sha256((cache / filename).read_bytes()).hexdigest() == digest, f"checksum {filename}")
    fossils, reported = workbook(cache / "Figures_tables_files.zip")
    primary = {v["A"]: v for v in fossils}
    pairs, definitions, minima = scripts(cache / "Scripts.zip")
    anchor = load_tree(data)
    require(len(primary) == len(fossils) == 234 and len(reported) == len({v["E"] for v in reported}) == 200,
            "AngioCal identifiers differ")
    for index, (record, pair) in enumerate(zip(reported, pairs), 1):
        tip1, tip2, nfos, age = pair
        base = primary[nfos]
        require(nfos == record["E"] and base["B"] == record["A"], f"fossil mismatch {index}")
        require(all(abs(Decimal(v) - Decimal(age)) < Decimal("1e-10")
                    for v in [record["B"], base["C"]]), f"age mismatch {index}")
        sample_a, sample_b, node = anchor([tip1, tip2])
        locator = f"S6!{base['line']} | S7!{record['line']} | New_Calibrations.csv L{index}"
        config_id = ""
        if index in definitions:
            definition, line1 = definitions[index]
            bound, line2 = minima[index]
            require(definition.split() == pair[:2] and Decimal(age) == Decimal(bound),
                    f"treePL record mismatch {index}")
            config_id = f"calibration_{index}"
            locator += f" | input_for_treePL.treePL L{line1},L{line2}"
        flags = []
        if record["D"].split() != pair[:2]:
            flags.append("tip_text_differs")
        if record["C"].split()[0] != base["V"]:
            flags.append("stem_crown_differs")
        elif record["C"] != base["D"]:
            flags.append("assignment_text_differs")
        for field in ["age154", "age247"]:
            delta = Decimal(node[field]) - Decimal(age)
            require(delta >= Decimal("-0.000010"), f"{field} below minimum for {nfos}")
            if delta < 0:
                flags.append(field + "_roundoff")
        yield (f"ac11-{int(nfos):03}", node["id"], age, record["A"], locator, SOURCE,
               "treepl_explicit" if config_id else "reported_only", sample_a, sample_b, nfos, config_id,
               record["C"], base["D"], "|".join(flags), base["S"], base["X"], base["Y"], base["U"])


def export(cache, output, data):
    records = list(extract(cache, data))
    output.mkdir(parents=True, exist_ok=True)
    path = output / "calibrations.tsv"
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(FIELDS)
        writer.writerows(records)
    info = {
        "title": "Phylogenomics and the rise of the angiosperms",
        "authors": ["Alexandre Rizzo Zuntini", "Tom Carruthers"],
        "version": "Zenodo 10778207 v1, AngioCal v1.1", "source": SOURCE,
        "publication": "https://doi.org/10.1038/s41586-024-07324-0",
        "license": "https://creativecommons.org/licenses/by/4.0/",
        "archives_sha256": ARCHIVES, "members": [BOOK, PAIRS, CONFIG],
        "changes": "Joined Tables 6 and 7 by NFos. Mapped published pairs to MRCA on the 9,511-tip tree. Kept configuration status separate from reported records.",
        "unit": "Ma", "tree": "data/dates/tree.tsv.gz",
        "tree_tsv_sha256": sha256(gzip.decompress((data / "dates/tree.tsv.gz").read_bytes())).hexdigest(),
        "rows": len(records), "distinct_anchors": len({r[1] for r in records}),
        "statuses": Counter(r[6] for r in records),
        "treepl_explicit_anchors": len({r[1] for r in records if r[10]}),
        "flags": Counter(flag for r in records for flag in r[13].split("|") if flag),
        "calibrations_sha256": sha256(path.read_bytes()).hexdigest(),
    }
    (output / "source.json").write_text(json.dumps(info, ensure_ascii=False, indent=2)+"\n", encoding="utf-8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--data", type=Path, default=DATA)
    args = parser.parse_args()
    export(args.cache, args.output, args.data)
