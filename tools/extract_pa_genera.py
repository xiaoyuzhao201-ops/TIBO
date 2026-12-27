"""按来源目、科和属汇总 PAFTOL 被子植物样本，--audit 在 stderr 列出对照差异。

Zuntini & Carruthers (2024), https://doi.org/10.5281/zenodo.10778207
CC BY 4.0，方法、归属边界和变更见 docs/research/06-families.md。
"""
import argparse
from collections import defaultdict
import csv
from io import BytesIO
from pathlib import Path
import re
import sys
from xml.etree import ElementTree as ET
from zipfile import ZipFile

if __package__:
    from .extract_families import TABLES, checked_zip
else:
    from extract_families import TABLES, checked_zip


COLUMNS = {
    "A": "label", "C": "Clade_1_rank", "F": "Order", "G": "Family",
    "H": "Genus", "N": "Order_APG", "O": "Family_APG",
}


def records(path):
    with checked_zip(path, TABLES) as archive:
        data = archive.read("Figures_tables_files/Supplementary_Tables.xlsx")
    with ZipFile(BytesIO(data)) as book:
        sheet = ET.fromstring(book.read("xl/workbook.xml")).find(".//{*}sheet")
        if sheet.get("name") != "Suppl. Tab. 1":
            raise ValueError("工作表不符")
        shared = ["".join(s.itertext()) for s in ET.fromstring(book.read("xl/sharedStrings.xml"))]
        with book.open("xl/worksheets/sheet1.xml") as xml:
            for _, row in ET.iterparse(xml):
                if not row.tag.endswith("}row"):
                    continue
                number = int(row.get("r"))
                values = {}
                for cell in row.findall("{*}c"):
                    col = cell.get("r").rstrip("0123456789")
                    if col in COLUMNS:
                        v = cell.findtext("{*}v")
                        values[col] = shared[int(v)] if cell.get("t") == "s" else v
                row.clear()
                if number == 3 and values != COLUMNS:
                    raise ValueError("补充表列名变化")
                if number > 3:
                    yield tuple(values.get(k) for k in COLUMNS)


def extract(path, audit=False):
    groups = defaultdict(list)
    comparisons = defaultdict(list)
    ids, outgroups = set(), 0
    for label, rank, order, family, genus, old_order, old_family in records(path):
        if not all([label, rank, order, family, genus]) or label in ids or not re.fullmatch(r"s\d{5}", label):
            raise ValueError(f"样本编号重复、格式异常或缺值 {label}")
        ids.add(label)
        if rank == "Gymnosperms":
            outgroups += 1
            continue
        groups[order, family, genus].append(label)
        if (order, family) != (old_order, old_family):
            status = "missing" if not old_order or not old_family else "conflict"
            comparisons[status, order, family, old_order, old_family].append(label)
    if (len(ids), outgroups, len({g[1] for g in groups}), len({g[0] for g in groups})) != (9524, 12, 424, 70):
        raise ValueError("表格的样本或分类范围异常")
    if audit:
        by_genus = defaultdict(set)
        for _, family, genus in groups:
            by_genus[genus].add(family)
        report = csv.writer(sys.stderr, delimiter="\t", lineterminator="\n")
        report.writerow(["status", "F", "G", "N", "O", "rows", "labels"])
        for key, labels in sorted(comparisons.items()):
            report.writerow([*key, len(labels), ",".join(sorted(labels))])
        for genus, names in sorted(by_genus.items()):
            if len(names) > 1:
                report.writerow(["multi_family", genus, ",".join(sorted(names))])
    return groups


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("tables", type=Path, help="Figures_tables_files.zip")
    parser.add_argument("--audit", action="store_true")
    args = parser.parse_args()
    groups = extract(args.tables, args.audit)
    writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    writer.writerow(["source_order", "source_family", "genus", "samples", "example"])
    for key, labels in sorted(groups.items()):
        writer.writerow([*key, len(labels), ",".join(sorted(labels)[:2])])
