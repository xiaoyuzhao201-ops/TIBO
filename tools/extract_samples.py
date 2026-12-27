"""Join the two published global trees by descendant sample IDs, never by node order."""
import argparse
from collections import Counter, defaultdict
import hashlib
from io import BytesIO
import json
import math
from pathlib import Path
import re
import sys
from xml.etree import ElementTree
from zipfile import ZipFile

if __package__:
    from . import extract_names as names, extract_paftol as families
else:
    import extract_names as names
    import extract_paftol as families

require = names.require
TABLE_HASH = "42786688fa88032e7f30a2e57bf100d83752509b82b0144ba58af044695f3adf"
TABLE = "Figures_tables_files/Supplementary_Tables.xlsx"
GLOBAL = "Trees/2_global_tree.tre"
ORIGINAL = "Trees/2_global_tree_original_label.tre"
ORDER = "Alismatales"
# Review leads only. Never use these IDs to relabel the tree or count accepted genera.
REVIEW = {
    "Cycnogeton dubium": "468812",
    "Cycnogeton multifructum": "468807",
    "Stylochaeton bogneri": "198353",
}


def check_archive(path, expected):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1048576), b""):
            digest.update(block)
    require(digest.hexdigest() == expected, f"Unexpected archive version: {path}")


def read_table(path):
    """Read only Supplementary Table 1, using its study classification (F–J)."""
    with ZipFile(path) as archive, ZipFile(BytesIO(archive.read(TABLE))) as sheet:
        strings = ["".join(item.itertext()) for item in
                   ElementTree.fromstring(sheet.read("xl/sharedStrings.xml"))]
        rows = ElementTree.fromstring(sheet.read("xl/worksheets/sheet1.xml"))
    samples = {}
    other_genera = set()
    for row in rows.findall(".//{*}row"):
        cells = {}
        for cell in row:
            key = cell.get("r").rstrip("0123456789")
            if key in ("A", "F", "G", "H", "I", "J", "N", "O", "AE"):
                value = cell.findtext("{*}v")
                if value:
                    cells[key] = strings[int(value)] if cell.get("t") == "s" else value
        if cells.get("F") != ORDER:
            other_genera.add(cells.get("H"))
            require(cells.get("G") not in families.FAMILIES, "Family outside order")
            continue
        sid, label = cells["A"], cells["AE"]
        require(sid not in samples and cells["G"] in families.FAMILIES, sid)
        require(label == "_".join(cells[k] for k in "FGHI"), label)
        require(cells["J"] == cells["H"] + " " + cells["I"], label)
        samples[sid] = {
            "row": int(row.get("r")), "label": label, "family": cells["G"],
            "genus": cells["H"], "scientific_name": cells["J"],
            "order_apg": cells.get("N"), "family_apg": cells.get("O"),
        }
    require(len(samples) == len({s["label"] for s in samples.values()}) == 178,
            "Sample count or label collision")
    require(other_genera.isdisjoint(s["genus"] for s in samples.values()), "Split genus")
    return samples


def reconcile(samples, path):
    wanted = {s["scientific_name"] for s in samples.values()}
    matches = defaultdict(list)
    records = {}
    with ZipFile(path) as archive:
        for row in names.select(archive, wanted, "taxon_name"):
            matches[row["taxon_name"]].append(row["plant_name_id"])
            records[row["plant_name_id"]] = row
        targets = {r["accepted_plant_name_id"] for r in records.values()} | set(REVIEW.values())
        for row in names.select(archive, targets - records.keys(), "plant_name_id"):
            records[row["plant_name_id"]] = row
    require(all(records[t]["taxon_status"] == "Accepted" for t in targets), "Broken name link")
    for sample in samples.values():
        label = sample["scientific_name"]
        ids = sorted(matches[label])
        accepted = None
        if label.endswith(" sp."):
            status = "undetermined"
        elif not ids:
            status = "no_exact_match"
        elif len(ids) > 1:
            status = "ambiguous"
        else:
            row = records[ids[0]]
            status = row["taxon_status"].lower()
            require(status in {"accepted", "synonym"} and row["taxon_rank"] == "Species", label)
            accepted = row["accepted_plant_name_id"]
            require(records[accepted]["family"] == sample["family"], label)
        sample["wcvp"] = {"status": status, "candidate_ids": ids, "accepted_id": accepted}
        if label in REVIEW:
            require(status == "no_exact_match", label)
            sample["wcvp"]["review_only_id"] = REVIEW[label]
    fields = ("taxon_name", "taxon_authors", "taxon_rank", "taxon_status", "family",
              "genus", "ipni_id", "powo_id", "accepted_plant_name_id")
    return {key: {k: row[k] for k in fields} for key, row in sorted(records.items())}


# Restricted to these two pinned Newick files. Quoted labels include semicolons.
TOKEN = re.compile(r"\(|\)(?:'[^']*'|[0-9./]*)(?::[^();,]*)?|[^(),;\s]+")


def subtree(text, lookup):
    """Keep intact clades. None marks a subtree containing at least one outgroup."""
    stack, edges, seen = [], {}, set()
    for token in TOKEN.findall(text):
        if token == "(":
            stack.append("(")
        elif token.startswith(")"):
            children = []
            while stack[-1] != "(":
                children.append(stack.pop())
            stack.pop()
            if None in children:
                stack.append(None)
                continue
            require(len(children) == 2, "Expected binary split")
            descendants = frozenset.union(*children)
            require(descendants not in edges, "Duplicate clade")
            edges[descendants] = (token[1:].split(":")[0], children[::-1])
            stack.append(descendants)
        elif token in lookup:
            sid = lookup[token]
            require(sid not in seen, sid)
            seen.add(sid)
            stack.append(frozenset([sid]))
        else:
            require(not token.startswith(ORDER + "_"), token)
            stack.append(None)
    require(stack == [None] and seen == set(lookup.values()) and frozenset(seen) in edges,
            "Missing, duplicated or interspersed tips")
    return edges


def build_tree(samples, path):
    with ZipFile(path) as archive:
        main = subtree(archive.read(GLOBAL).decode(),
                       {s["label"] + ":NaN": k for k, s in samples.items()})
        raw = subtree(archive.read(ORIGINAL).decode(), {k: k for k in samples})
    require(main.keys() == raw.keys() and len(main) == len(samples) - 1, "Global split mismatch")
    nodes = {}

    def visit(group):
        if len(group) == 1:
            sid, = group
            node = dict(id=sid, name=samples[sid]["label"], children=[], **dict.fromkeys(families.KEYS))
        else:
            short, children = main[group]
            full, original_children = raw[group]
            require(set(children) == set(original_children), short)
            fields = dict(item.split("=") for item in full[2:-2].split(";"))
            metrics = {k: float(fields[k]) for k in families.KEYS}
            require(all(0 <= v <= 1 for v in metrics.values()) and
                    math.isclose(sum(metrics[k] for k in ("q1", "q2", "q3")), 1), full)
            require(list(map(float, short.split("/"))) ==
                    [round(metrics["pp1"], 2), round(metrics["q1"] * 100)], short)
            digest = hashlib.sha256(",".join(sorted(group)).encode()).hexdigest()[:16]
            node = dict(id="z24-" + digest, name=ORDER if len(group) == len(samples) else None,
                        children=[visit(child) for child in children], **metrics,
                        global_label=short, original_children=[nodes[c]["id"] for c in original_children])
        nodes[group] = node
        return node

    tree = visit(frozenset(samples))
    require(len({n["id"] for n in nodes.values()}) == len(nodes), "Node ID collision")
    return tree, nodes


def audit(nodes, labels):
    """Restrict counts to retained tips but keep MRCA references in the full tree."""
    groups = defaultdict(set)
    for sid, label in labels.items():
        groups[label].add(sid)
    result = {}
    for label, members in sorted(groups.items()):
        clade = min((g for g in nodes if members <= g), key=len)
        others = sorted((clade & labels.keys()) - members)
        status = "singleton" if len(members) == 1 else (
            "non_monophyletic" if others else "monophyletic")
        result[label] = dict(count=len(members), status=status, mrca=nodes[clade]["id"],
                             mrca_count=len(members) + len(others), outsiders=others)
    return result


def compare_families(path, groups, nodes):
    """Match branches as sets of descendants. The family tree has no family stem metrics."""
    results = []

    def visit(node):
        if not node["children"]:
            return frozenset(k for k, fam in groups.items() if fam == node["name"])
        left, right = map(visit, node["children"])
        key = left | right
        require(key in nodes and left in nodes and right in nodes, "Family topology mismatch")
        sample_node = nodes[key]
        changes = [k for k in families.KEYS if node[k] != sample_node[k]]
        results.append(dict(node=sample_node["id"], different_fields=changes))
        return key

    require(visit(families.extract(path)) == set(groups) and len(results) == 13, "Missing families")
    return results


def extract(trees, tables, wcvp):
    check_archive(trees, families.SHA256)
    check_archive(tables, TABLE_HASH)
    check_archive(wcvp, names.SOURCE["sha256"])
    samples = read_table(tables)
    tree, nodes = build_tree(samples, trees)
    records = reconcile(samples, wcvp)
    family = {k: s["family"] for k, s in samples.items()}
    genus = {k: s["genus"] for k, s in samples.items()}
    accepted = {k: records[s["wcvp"]["accepted_id"]]["genus"]
                for k, s in samples.items() if s["wcvp"]["accepted_id"]}
    source = {k: genus[k] for k in accepted}
    groups = {k: audit(nodes, labels) for k, labels in
              (("families", family), ("genera", genus), ("filtered_source", source),
               ("filtered_wcvp", accepted))}
    summary = dict(tips=len(samples), internal_nodes=len(nodes)-len(samples),
                   wcvp=Counter(s["wcvp"]["status"] for s in samples.values()),
                   filtered_tips=len(accepted))
    for key, rows in groups.items():
        summary[key] = Counter(r["status"] for r in rows.values())
    return {
        "sources": {
            "paftol": {"doi": "10.5281/zenodo.10778207", "version": "v1",
                       "authors": "Alexandre Rizzo Zuntini & Tom Carruthers (2024)",
                       "license": "CC BY 4.0", "trees_sha256": families.SHA256,
                       "members": [GLOBAL, ORIGINAL, families.MEMBER],
                       "tables_sha256": TABLE_HASH, "table": TABLE, "sheet": "Suppl. Tab. 1"},
            "wcvp": dict(names.SOURCE, release="v16"),
        },
        "summary": summary, "tree": tree, "samples": samples, "wcvp_records": records,
        **groups, "family_comparison": compare_families(trees, family, nodes),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("trees", "tables", "wcvp"):
        parser.add_argument(key, type=Path)
    args = parser.parse_args()
    json.dump(extract(args.trees, args.tables, args.wcvp), sys.stdout, ensure_ascii=False,
              allow_nan=False, indent=2)
    print()
