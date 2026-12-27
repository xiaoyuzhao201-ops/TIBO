"""Reorient Zuntini & Carruthers (2024) global ASTRAL edges at the gymnosperm split.

Python standard library only. See docs/research/13-global.md for provenance and
the meaning of branch annotations, particularly the parentless crown row.
"""
import argparse
import csv
import gzip
import hashlib
from io import BytesIO, StringIO
import math
from pathlib import Path
import re
from xml.etree import ElementTree
from zipfile import ZipFile

if __package__:
    from .extract_samples import (GLOBAL, ORIGINAL, TABLE, TABLE_HASH, check_archive,
                                  families, require)
else:
    from extract_samples import (GLOBAL, ORIGINAL, TABLE, TABLE_HASH, check_archive,
                                 families, require)

STATS = (*families.KEYS, "f1", "f2", "f3", "pp2", "pp3", "QC", "EN", "length")
TREE_HEADER = ("id", "parent", "sample", *STATS)
SAMPLE_HEADER = ("sample", "row", "scientific_name", "genus", "family", "order", "label",
                 "source", "voucher", "herbarium", "data_type", "accession",
                 "recovered_genes", "combined_astral_occupancy")
COLUMNS = ("A", "row", "J", "H", "G", "F", "AE", "B", "P", "Q", "T", "U", "V", "X")
ROOT = Path(__file__).resolve().parents[1]


def metadata(path):
    with ZipFile(path) as archive, ZipFile(BytesIO(archive.read(TABLE))) as book:
        shared = ["".join(s.itertext()) for s in ElementTree.fromstring(book.read("xl/sharedStrings.xml"))]
        sheet = ElementTree.fromstring(book.read("xl/worksheets/sheet1.xml"))
    samples, outgroup = {}, set()
    for row in sheet.findall(".//{*}row"):
        data = {"row": row.get("r")}
        if int(data["row"]) <= 3:
            continue
        for cell in row.findall("{*}c"):
            col = cell.get("r").rstrip("0123456789")
            value = cell.findtext("{*}v")
            if value and (col in COLUMNS or col == "C"):
                value = shared[int(value)] if cell.get("t") == "s" else value
                data[col] = value.replace("\n", "").rstrip("\t")
        sid = data["A"]
        require(re.fullmatch(r"s\d{5}", sid) and sid not in samples, sid)
        if data["C"] == "Gymnosperms":
            outgroup.add(sid)
        samples[sid] = tuple(data.get(k, "") for k in COLUMNS)
        require(all(samples[sid][:7]) and all(v.isdigit() for v in samples[sid][-2:]), sid)
    require(len(samples) == len({row[6] for row in samples.values()}) == 9524
            and len(outgroup) == 12, "Table size mismatch")
    return samples, outgroup


# A restricted parser for the pinned Newick files. Nodes are numbered postorder.
TOKEN = re.compile(r"'[^']*'|[(),;]|[^(),;'\s]+")


def parse(text, lookup):
    children, tips, edges = [], [], []
    tokens = iter(TOKEN.findall(text))
    token = next(tokens)

    def visit():
        nonlocal token
        parts = []
        sample = ""
        if token == "(":
            while token in ("(", ","):
                token = next(tokens)
                parts.append(visit())
            require(token == ")", "Missing closing parenthesis")
            token = next(tokens)
        else:
            sample = lookup[token.split(":")[0]]
        label = ""
        if token not in (",", ")", ";"):
            if not sample:
                label = token.split(":")[0]
            token = next(tokens)
            if token.startswith(":"):
                label += token
                token = next(tokens)
        children.append(parts)
        tips.append(sample)
        edges.append(label)
        return len(tips) - 1

    root = visit()
    require(token == ";" and next(tokens, None) is None, "Unexpected Newick suffix")
    leaves = [s for s in tips if s]
    require(len(leaves) == len(set(leaves)) and set(leaves) == set(lookup.values()), "Tip mismatch")
    return children, tips, edges, root


def orient(parsed, outgroup):
    """Undo the arbitrary degree-two root. Each edge keeps its original annotation."""
    children, tips, edges, root = parsed
    adjacent = [[] for _ in children]
    counts = []
    stem = None
    for node, parts in enumerate(children):
        if not parts:
            counts.append((1, int(tips[node] in outgroup)))
            continue
        require(len(parts) == 2, "Expected original binary tree")
        counts.append(tuple(map(sum, zip(*(counts[c] for c in parts)))))
        if counts[-1] == (len(outgroup), len(outgroup)):
            stem = node
        if node == root:
            a, b = parts
            require(not edges[a] and not edges[b], "Unexpected root support")
            adjacent[a].append((b, ""))
            adjacent[b].append((a, ""))
        else:
            for c in parts:
                adjacent[node].append((c, edges[c]))
                adjacent[c].append((node, edges[c]))
    require(stem is not None and len(adjacent[stem]) == 3, "No complete outgroup")
    crown, annotation = adjacent[stem][-1]
    branches, sizes = {}, {}

    def visit(node, parent, edge):
        # Preserve the cyclic order (left, right, old parent) along reversed edges.
        links = adjacent[node]
        incoming = next(i for i, (v, _) in enumerate(links) if v == parent)
        parts = []
        for v, label in links[incoming+1:] + links[:incoming]:
            parts.append(visit(v, node, label))
        if not parts:
            sid = tips[node]
            require(sid and sid not in outgroup, "Invalid ingroup tip")
            sizes[sid] = 1
            branches[sid] = ([], ("",) * len(STATS))
            return sid, frozenset([sid])
        require(len(parts) == 2 and edge.startswith("'["), "Missing internal edge")
        annotation, length = edge.rsplit(":", 1)
        fields = dict(s.split("=") for s in annotation[2:-2].split(";"))
        fields["length"] = length
        stats = tuple(fields[k] for k in STATS)
        values = {k: float(v) for k, v in fields.items()}
        require(all(math.isfinite(x) and x >= 0 for x in values.values()), edge)
        for prefix in ("q", "pp"):
            triplet = [values[prefix + i] for i in "123"]
            require(max(triplet) <= 1 and math.isclose(sum(triplet), 1), edge)
        require(int(fields["QC"]) > 0 and values["EN"] > 0, edge)
        for i in "123":
            require(math.isclose(values["f"+i] / values["EN"], values["q"+i]), edge)
        group = parts[0][1] | parts[1][1]
        key = clade_id(group)
        require(key not in branches, "Clade hash collision")
        sizes[key] = len(group)
        branches[key] = ([p[0] for p in parts], stats)
        return key, group

    root_id, members = visit(crown, stem, annotation)
    require(len(members) == 9512 and len(branches) == 19023, "Ingroup count mismatch")
    # Check the source quartet count using all four incident groups. The
    # outgroup remains part of the denominator even after removing its tips.
    def check_quartets(key, side_a, side_b):
        parts, stats = branches[key]
        if parts:
            a, b = parts
            expected = sizes[a] * sizes[b] * side_a * side_b
            require(int(stats[STATS.index("QC")]) == expected, f"Quartet count mismatch: {key}")
            check_quartets(a, sizes[b], side_a + side_b)
            check_quartets(b, sizes[a], side_a + side_b)

    check_quartets(root_id, *(counts[k][0] for k in children[stem]))
    return root_id, branches


def clade_id(group):
    return "z24-" + hashlib.sha256(",".join(sorted(group)).encode()).hexdigest()[:16]


def cross_check(named, branches, outgroup):
    """The independently rooted, renamed global tree must give the same clades."""
    children, tips, edges, _ = named
    groups, verified = [], set()
    shifted = []
    for node, parts in enumerate(children):
        if not parts:
            groups.append(None if tips[node] in outgroup else frozenset([tips[node]]))
        elif any(groups[c] is None for c in parts):
            groups.append(None)
        else:
            group = frozenset.union(*(groups[c] for c in parts))
            key = clade_id(group)
            require(key in branches and key not in verified, "Named tree clade mismatch")
            q1, _, _, pp1 = map(float, branches[key][1][:4])
            rounded = (round(pp1, 2), round(q1 * 100))
            display = None if edges[node] == "NA/NA" else tuple(map(float, edges[node].split("/")))
            if rounded != display:
                shifted.append((key, len(group), display, rounded))
            verified.add(key)
            groups.append(group)
    require(len(verified) == 9511, "Incomplete named tree comparison")
    # In this release the display labels follow vertices rather than splits on
    # the path from the original rooting to the crown. Never copy them over.
    require([n for _, n, _, _ in shifted] == [2, 5, 6883, 6940, 7075, 9490, 9491,
                                             9497, 9511, 9512], "Unexpected support mismatch")
    require(shifted[0][2] is None, "Expected NA/NA at former root")
    for prev, current in zip(shifted, shifted[1:]):
        require(prev[0] in branches[current[0]][0] and prev[3] == current[2],
                "Display annotation discrepancy changed")


def rows(root, branches, parent=""):
    children, stats = branches[root]
    yield (root, parent, "" if children else root, *stats)
    for child in children:
        yield from rows(child, branches, root)


def write_tsv(path, header, data):
    stream = StringIO()
    writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
    writer.writerow(header)
    writer.writerows(data)
    with path.open("wb") as output, gzip.GzipFile(filename="", mode="wb", fileobj=output,
                                                  compresslevel=9, mtime=0) as archive:
        archive.write(stream.getvalue().encode("utf-8"))


def extract(trees, tables, output):
    check_archive(trees, families.SHA256)
    check_archive(tables, TABLE_HASH)
    samples, outgroup = metadata(tables)
    with ZipFile(trees) as archive:
        original = parse(archive.read(ORIGINAL).decode(), {s: s for s in samples})
        root, branches = orient(original, outgroup)
        named = parse(archive.read(GLOBAL).decode(), {r[6]: k for k, r in samples.items()})
        cross_check(named, branches, outgroup)
    output.mkdir(parents=True, exist_ok=True)
    write_tsv(output / "nuclear.tsv.gz", TREE_HEADER, rows(root, branches))
    write_tsv(output / "nuclear_samples.tsv.gz", SAMPLE_HEADER,
              (samples[r[2]] for r in rows(root, branches) if r[2]))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("trees", type=Path)
    parser.add_argument("tables", type=Path)
    parser.add_argument("--output", type=Path, default=ROOT / "data/genetic")
    args = parser.parse_args()
    extract(args.trees, args.tables, args.output)
