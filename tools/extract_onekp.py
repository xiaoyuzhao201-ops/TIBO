"""Export the 2019 main OneKP ASTRAL-33%-FAA tree, retaining each angiosperm sample.

Only a Newick tree, FigTree NEXUS and published sample metadata are read.
Source attribution, licenses and interpretation: docs/research/17-onekp.md.
"""
import argparse
import csv
import gzip
import hashlib
from io import BytesIO
import math
from pathlib import Path
import re
from xml.etree import ElementTree
from zipfile import ZipFile

if __package__:
    from .extract_global import ROOT, require, write_tsv
else:
    from extract_global import ROOT, require, write_tsv

NEWICK = "445c788f62f2820fe1398050dec7b1e4c8685a7371aee1be2477fa849b71e387"
NEXUS = "d0ef207e26e6ff0bc818c153cd2133d5895091fd29e59ee4e688436264dcaf96"
TABLE = "f884322ba5861aa4c51a6e58e40ccb92ef38dd32c03be8f0f29c18adce177335"
GROUPS = {"BasalAngiosperms", "Chloranthales", "Magnoliids", "Monocots", "Eudicots"}
COLUMNS = ("sample", "scientific_name", "genus", "family", "order", "label",
           "species_raw", "classification", "possible_issues", "table_row", "table_name",
           "accession", "very_classification")
FIELDS = ("id", "parent", "sample", "lpp_percent", "length")


def checked(data, digest):
    require(hashlib.sha256(data).hexdigest() == digest, "Wrong release or input file")
    return data


def read_table(data):
    """Read index, name, public metadata accession and the plant grouping only."""
    with ZipFile(BytesIO(data)) as book:
        shared = ["".join(s.itertext()) for s in ElementTree.fromstring(book.read("xl/sharedStrings.xml"))]
        sheet = ElementTree.fromstring(book.read("xl/worksheets/sheet1.xml"))
    records = {}
    for row in sheet.findall(".//{*}row"):
        number = row.get("r")
        if number == "1":
            continue
        cells = {}
        for cell in row.findall("{*}c"):
            key = cell.get("r").rstrip("0123456789")
            value = cell.findtext("{*}v")
            if key in ("B", "C", "E", "O") and value:
                cells[key] = shared[int(value)] if cell.get("t") == "s" else value
        if cells.get("O") == "Magnoliophyta":
            require(cells["B"] not in records, "Duplicate sample in table")
            records[cells["B"]] = (number, cells["C"], cells.get("E", ""))
    return records


def metadata(nexus, table):
    taxa, samples = set(), {}
    for line in nexus.splitlines():
        if "Very_Classification=" not in line:
            continue
        code = line.strip().split("[")[0].strip("'")
        fields = dict(re.findall(r'([A-Za-z_0-9]+)="([^"]*)"', line))
        require(code == fields["Code2"] and code not in taxa, code)
        taxa.add(code)
        group = fields["Very_Classification"]
        if group not in GROUPS:
            continue
        row, table_name, accession = table[code]
        raw = fields["Species"]
        name = raw.replace("_", " ").strip()
        if name == "unknown":
            name = ""
        genus = name.split()[0] if name else ""
        classification = fields["Classification1"]
        order = classification.split()[-1]
        issues = fields["Possible_issues"]
        samples[code] = ("1kp-" + code, name, genus, "", order if order.endswith("ales") else "",
                         code, raw, classification, "" if issues == "None" else issues,
                         row, table_name, accession, group)
    require(len(taxa) == 1178 and table.keys() == samples.keys() and len(samples) == 692,
            "The taxonomy table and tree do not delimit the same tips")
    return taxa, samples


def check_nexus(nexus, newick):
    """Exact ordered topology and tip names, then check explicitly displayed labels."""
    astral = nexus.split("tree astral = [&R] ")[1].split(";")[0].replace("'", "")
    plain = re.sub(r"\[[^]]*\]|:[0-9.Ee+-]+", "", astral)
    require(re.sub(r"\)[0-9.:Ee+-]+", ")", newick.rstrip(";")) == plain, "Topology mismatch")
    labels = re.findall(r"\)(\[[^]]*\])?", astral)
    supports = re.findall(r"\)([0-9.]*)", newick)
    require(len(labels) == len(supports) == 1177, "Inner node mismatch")
    for raw, annotated in zip(supports, labels):
        match = re.search(r"label=([0-9.]+)", annotated)
        require(bool(match) == (raw not in ("", "100.0")), "Unexpected NEXUS label")
        if match:
            require(raw and math.isclose(float(match[1]) * 100, float(raw)), "Support mismatch")


def orient(newick, taxa, samples):
    """Build an undirected tree with edge labels, then cut the unique outgroup edge."""
    stack, links, sets, tips = [], [], [], {}
    outgroup = taxa - samples.keys()
    stems = []
    for token in re.findall(r"\)[^,);]*|[^(),;]+", newick):
        node = len(links)
        links.append([])
        if not token.startswith(")"):
            require(token in taxa and token not in tips.values(), token)
            tips[node] = token
            sets.append({token})
            stack.append((node, None))
            continue
        right, left = stack.pop(), stack.pop()
        sets.append(sets[left[0]] | sets[right[0]])
        if sets[node] == outgroup:
            stems.append(node)
        for child, edge in (left, right):
            links[node].append((child, edge))
            links[child].append((node, edge))
        stack.append((node, token[1:]))
    require(len(stack) == 1 and sets[-1] == taxa and len(stems) == 1, "Invalid tree")
    # The serialization root subdivides a terminal edge. Neither half has support.
    (x, a), (y, b) = links[-1]
    require(not a and not b and (x in tips or y in tips), "Unexpected root annotation")
    links[x][-1] = (y, "")
    links[y][-1] = (x, "")
    stem, = stems
    crown, annotation = links[stem][-1]
    branches = {}

    def visit(node, parent, edge):
        if node in tips:
            key = samples[tips[node]][0]
            branches[key] = ([], "", "")
            return key, {key}
        adjacent = links[node]
        index = next(i for i, (v, _) in enumerate(adjacent) if v == parent)
        parts = [visit(child, node, attr) for child, attr in adjacent[index+1:] + adjacent[:index]]
        require(len(parts) == 2 and edge, "Missing branch annotation")
        support, length = edge.split(":")
        require(0 <= float(support) <= 100 and 0 <= float(length) < math.inf, edge)
        group = parts[0][1] | parts[1][1]
        key = "1kp-node-" + hashlib.sha256(",".join(sorted(group)).encode()).hexdigest()[:16]
        require(key not in branches, "Duplicate node ID")
        branches[key] = ([c for c, _ in parts], support, length)
        return key, group

    root, members = visit(crown, stem, annotation)
    require(members == {v[0] for v in samples.values()} and len(branches) == 1383, "Sample loss")
    return root, branches


def preorder(root, branches, parent=""):
    children, support, length = branches[root]
    yield root, parent, "" if children else root, support, length
    for child in children:
        yield from preorder(child, branches, root)


def extract(tree, nexus, workbook, output):
    newick = checked(tree, NEWICK).decode().strip()
    nexus = checked(nexus, NEXUS).decode()
    table = read_table(checked(workbook, TABLE))
    taxa, samples = metadata(nexus, table)
    check_nexus(nexus, newick)
    root, branches = orient(newick, taxa, samples)
    rows = list(preorder(root, branches))
    output.mkdir(exist_ok=True, parents=True)
    write_tsv(output / "onekp.tsv.gz", FIELDS, rows)
    write_tsv(output / "onekp_samples.tsv.gz", COLUMNS,
              (samples[r[2][4:]] for r in rows if r[2]))


def compare(nuclear, onekp):
    with gzip.open(nuclear, "rt", encoding="utf-8") as f:
        reuse = [r for r in csv.DictReader(f, delimiter="\t") if r["source"] == "OneKP"]
    with gzip.open(onekp, "rt", encoding="utf-8") as f:
        records = {r["label"]: r for r in csv.DictReader(f, delimiter="\t")}
    labels = {v["scientific_name"] for v in records.values() if v["scientific_name"]}
    matches = [r for r in reuse if r["accession"] in records]
    print("OneKP source rows:", len(reuse), "matching IDs:", len(matches),
          "matching names:", sum(r["scientific_name"] in labels for r in reuse))
    for r in matches:
        v = records[r["accession"]]
        if r["scientific_name"] != v["scientific_name"]:
            print(r["sample"], v["label"], r["scientific_name"], v["scientific_name"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("newick", "nexus", "table"):
        parser.add_argument(key, type=Path)
    parser.add_argument("--output", type=Path, default=ROOT / "data/genetic")
    parser.add_argument("--compare", type=Path, help="optional nuclear_samples.tsv.gz")
    args = parser.parse_args()
    extract(args.newick.read_bytes(), args.nexus.read_bytes(), args.table.read_bytes(), args.output)
    if args.compare:
        compare(args.compare, args.output / "onekp_samples.tsv.gz")
