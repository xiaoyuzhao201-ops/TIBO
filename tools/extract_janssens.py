"""Offline Janssens et al. 2020 supplement audit. Read only published trees and labels."""
import argparse
from collections import Counter, defaultdict
from gzip import GzipFile
from hashlib import sha256
from pathlib import Path
import re
from xml.etree import ElementTree as ET
from zipfile import ZipFile

BASE = Path(__file__).resolve().parents[1] / ".work/large-sources"
HASH = {
    1: "e49e3f949850578ea7b1e21d9b5eed6dd3e6fb88978e01e9765a63a9925445c4",
    2: "0b9b7bf536cb014248cfbaf94dae9597c4a3b04db7713f7077b2deb3ab0f6a3c",
    4: "a8c8f6fc50e4a04fd7cc356f7660028c5c99fbc911dc81fd204fe263314fdb73",
    5: "ac9ef75ef0b36023f7be3107a2ef199f30d594cde82b496723539004959bc70a",
}


def check(test, what):
    if not test:
        raise ValueError(what)


def key(name):
    return "_".join(name.strip().rstrip("*").split()).replace("WITHDASH", "-")


def registers(path):
    with ZipFile(path) as z:
        strings = ["".join(si.itertext()) for si in ET.fromstring(z.read("xl/sharedStrings.xml"))]
        sheet = ET.fromstring(z.read("xl/worksheets/sheet1.xml")).find("{*}sheetData")
    labels, positions = {}, defaultdict(list)
    for i, row in enumerate(sheet, 1):
        check([c.get("r") for c in row] == [f"{x}{i}" for x in "ABCDEF"], i)
        check(all(c.get("t") == "s" for c in row), i)
        cells = tuple(strings[int(c.findtext("{*}v"))] for c in row)
        if i == 1:
            check(cells[:4] == ("SPECIES", "GENUS", "FAMILY", "ORDER"), cells)
            check(cells[4].startswith("matK") and cells[5].startswith("rbcL"), cells)
            continue
        k = key(cells[0])
        check(labels.setdefault(k, cells) == cells, k)
        positions[k].append(str(i))
    return labels, {k: ",".join(v) for k, v in positions.items()}


class Tree:
    """Parser for three hash-pinned, single-tree documents. Internal numbers count '('."""
    def __init__(self, path, number):
        src = path.read_text(encoding="ascii")
        trans = {}
        if number == 5:
            text = src.split("Translate")[1].split(";")[0]
            trans = dict(re.findall(r"^\s*(\d+)\s+([^,\n;]+)", text, re.M))
            check(len(trans) == 36106, "Translate")
            check(Counter(re.findall(r"posterior=([^,\]]+)", src)) == {"1.0": 36104}, "S5")
        s = src[src.index("("):].split(";")[0]
        if number == 4:
            check("[" not in s, "S4 annotations")
        s = re.sub(r"\[[^]]*\]", "", s)
        s = re.sub(r":[0-9eE.+-]+", "", s)
        self.children, self.up, self.clade = {}, {}, {}
        self.byset, self.raw, self.codes = {}, {}, {}
        stack = []
        tokens = re.findall(r"[(),]|[a-zA-Z0-9_-]+", s)
        check("".join(tokens) == s, number)
        for t in tokens:
            if t == ",":
                continue
            if t == ")":
                u = stack.pop()
                kids = self.children[u]
                check(len(kids) > 1, u)
                group = frozenset().union(*(self.clade[k] for k in kids))
                check(group not in self.byset, u)
                self.byset[group] = u
                self.clade[u] = group
                continue
            if t == "(":
                u = len(self.children) + 1
                self.children[u] = []
            else:
                name = trans[t] if trans else t
                u = key(name)
                check(u not in self.raw, u)
                self.raw[u], self.codes[u] = name, t
                self.clade[u] = frozenset((u,))
            if stack:
                self.children[stack[-1]].append(u)
                self.up[u] = stack[-1]
            if t == "(":
                stack.append(u)
        check(not stack and len(self.raw) == len(self.clade[1]), number)
        if trans:
            check(set(trans) == set(self.codes.values()), "no missing translation codes")

    def placement(self, group):
        """No pruning. Test rooted-clade compatibility in the full source leaf space."""
        if group in self.byset:
            return "exact", self.byset[group]
        leaf = min(group)
        if leaf not in self.raw:
            return "missing_leaf", ""
        node = self.up[leaf]
        while not group <= self.clade[node]:
            if node == 1:
                return "missing_leaf", ""
            node = self.up[node]
        conflict = any((self.clade[k] & group) and not self.clade[k] <= group
                       for k in self.children[node])
        return ("incompatible" if conflict else "unresolved"), node


def write(folder, name, columns, rows):
    path = folder / name
    with path.open("xb") as f:
        out = GzipFile(filename="", mode="wb", fileobj=f, mtime=0) if name.endswith(".gz") else f
        try:
            out.write(("\t".join(columns.split()) + "\n").encode())
            for row in rows:
                line = "\t".join(map(str, row))
                check(not ("\r" in line or "\n" in line) and line.count("\t")+1 == len(columns.split()), row)
                out.write((line+"\n").encode())
        finally:
            if out is not f:
                out.close()


def build(folder, output):
    paths = {}
    for n, digest in HASH.items():
        p = folder / ("bdj-08-e39677-s00" + str(n) + (".xlsx" if n == 1 else ".tre"))
        check(sha256(p.read_bytes()).hexdigest() == digest, p)
        paths[n] = p
    labels, rows = registers(paths[1])
    cons, bs, dated = (Tree(paths[n], n) for n in (2, 4, 5))
    check(set(labels) == set(cons.raw), "S1 and S2")
    check(set(dated.raw) <= set(bs.raw), "S5 and S4")
    out = {"Cycas_revoluta", "Zamia_pumila", "Taxus_baccata", "Pinus_sylvestris", "Ginkgo_biloba"}
    check({"OUT_"+n.split("_")[0] for n in out} == {n for n in dated.raw if n.startswith("OUT_")}, out)
    blocks, constraints, nodes, strict, edges, register, excluded = [], [], [], [], [], [], []
    selected, omit, mapped = {}, {}, {}
    for cid, kids in cons.children.items():
        group = cons.clade[cid]
        terminal = all(isinstance(k, str) for k in kids)
        status5, root = dated.placement(group)
        status4, pos4 = bs.placement(group)
        kind = "root" if cid == 1 else ("terminal_star" if terminal else "backbone")
        constraints.append((cid, cons.up.get(cid, ""), kind, len(group), len(kids), status5, root, status4, pos4))
        if not terminal:
            continue
        reason = ("outgroup" if group & out else "under_four" if len(group) < 4 else
                  "not_exact_s5" if status5 != "exact" else "")
        bid = f"j20-b{cid:03}"
        mapped.update(dict.fromkeys(group, bid))
        if reason:
            omit.update(dict.fromkeys(group, reason))
        else:
            selected[root] = (bid, status4)
        blocks.append((bid, cid, len(group), min(group), max(group),
                       "|".join(sorted({labels[x][2] for x in group})), status5, root, status4, pos4,
                       reason or "included", int(not reason and status4 == "exact")))

    def sid(k):
        return f"j20-s{int(dated.codes[k]):05}"

    def visit(n, parent, ancestor, block, both):
        if isinstance(n, str):
            sample = sid(n)
            record = (sample, parent, sample, block)
            nodes.append(record)
            if both:
                strict.append((sample, ancestor, sample, block))
            register.append((sample, labels[n][0].rstrip("*"), *labels[n][1:4], *labels[n][4:],
                             labels[n][0], rows[n], cons.raw[n], bs.raw[n], dated.raw[n], dated.codes[n],
                             block, int(both)))
            return
        uid = f"j20-n{n:05}"
        group = dated.clade[n]
        check((group in cons.byset) == (not parent), uid)
        status, pos = bs.placement(group)
        ok = both and status == "exact"
        nodes.append((uid, parent, "", block))
        if ok:
            strict.append((uid, ancestor, "", block))
            ancestor = uid
        edges.append((uid, block, n, len(group), "boundary_removed" if not parent else "within_star",
                      status, pos, int(ok), "no_usable_support"))
        for k in dated.children[n]:
            visit(k, uid, ancestor, block, both)

    for root, (bid, status) in sorted(selected.items()):
        visit(root, "", "", bid, status == "exact")
    kept = {key(r[7]) for r in register}
    for x in sorted((set(labels) | set(bs.raw) | set(dated.raw)) - kept):
        why = ("outgroup" if x in out or x.startswith("OUT_") else "s4_only" if x not in labels and x not in dated.raw
               else "unmatched_s5" if x not in labels else omit.get(x, "outside_terminal_star"))
        excluded.append((x, why, mapped.get(x, ""), rows.get(x, ""), *labels.get(x, ("",)*6),
                         cons.raw.get(x, ""), bs.raw.get(x, ""), dated.raw.get(x, ""), dated.codes.get(x, "")))
    check(len(kept) == len(register) == 35081 and len(selected) == 283, "forest")
    check(sum(bool(r[2]) for r in strict) == 24191, "intersection")
    check(sum(not r[1] for r in strict) == 242, "intersection roots")
    output.mkdir(parents=True, exist_ok=False)
    for name, data in (("tree", nodes), ("strict", strict)):
        write(output, name+".tsv.gz", "id parent sample block", data)
    write(output, "material.tsv.gz", "sample scientific_name genus family order matK rbcL species_raw s1_rows s2_label s4_label s5_label s5_index block strict", register)
    write(output, "strict-material.tsv.gz", "sample scientific_name genus family order matK rbcL species_raw s1_rows s2_label s4_label s5_label s5_index block strict", (r for r in register if r[-1]))
    write(output, "excluded.tsv.gz", "key reason block s1_rows species_raw genus family order matK rbcL s2_label s4_label s5_label s5_index", excluded)
    write(output, "blocks.tsv", "block s2_node tips first_key last_key families s5_status s5_mrca s4_status s4_mrca decision strict", blocks)
    write(output, "constraints.tsv", "s2_node parent kind tips children s5_status s5_mrca s4_status s4_mrca", constraints)
    write(output, "edges.tsv.gz", "id block s5_node tips constraint s4_status s4_mrca strict support", edges)
    print("S5", len(nodes), "nodes;", len(register), "tips;", len(selected), "blocks")
    print("S4+S5", len(strict), "nodes;", sum(bool(r[2]) for r in strict), "tips")
    print(Counter((r[4],r[5],r[7]) for r in edges))
    print(Counter(r[1] for r in excluded))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", nargs="?", type=Path, default=BASE)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    build(args.source, args.output)
