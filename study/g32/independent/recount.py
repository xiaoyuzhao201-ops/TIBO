"""G32. Derive local quartet states directly from Kew 3.0 edge splits."""

import argparse
import csv
import gzip
import hashlib
import io
import re
import sys
from collections import Counter
from itertools import combinations, product
from pathlib import Path

BASE = Path(__file__).resolve().parent
sys.path.insert(0, str(BASE))
S, E = 0, 1
LABEL = {S: "S", E: "E"}
IDS = {"SRR18139173": S, "ERR4180185": E}
DIR = ("AB", "AC", "AD", "U")
Q1, Q2 = "i10-n00092", "i10-n00094"
MAIN = {Q1: ((44, 67), (37, 42), (36, 36)), Q2: ((44, 53), (54, 67), (37, 42))}
DIRECT = {"B_C": ((44, 67), (37, 42)), "B1_B2": ((44, 53), (54, 67))}
MATRIX = [a + "_" + b for a, b in product(DIR, repeat=2)]
DECIMAL = r"[+\-]?(?:[0-9]*\.)?[0-9]+(?:[eE][+\-]?[0-9]+)?"
META = re.compile(f"(?:{DECIMAL})?(?::{DECIMAL})?")
SOURCE = Path("study/pair_scope")


def check(ok, msg):
    if not ok:
        raise ValueError(msg)


def read(path):
    with gzip.open(path, "rt", encoding="utf8") if path.suffix == ".gz" else path.open(encoding="utf8") as fp:
        yield from csv.DictReader(fp, delimiter="\t")


def tsv(columns, rows):
    out = io.StringIO()
    w = csv.writer(out, delimiter="\t", lineterminator="\n")
    w.writerow(columns.split() if isinstance(columns, str) else columns)
    w.writerows(rows)
    return out.getvalue().encode("ascii")


def digest(raw):
    return hashlib.sha256(raw).hexdigest()


def mask(ids):
    n = 0
    for x in ids:
        check(not (n >> x) & 1, ("duplicate", x))
        n |= 1 << x
    return n


def show(bits):
    return ",".join(LABEL.get(i, str(i)) for i in range(bits.bit_length()) if (bits >> i) & 1)


def parse(text):
    return mask(S if t == "S" else E if t == "E" else int(t) for t in text.split(","))


def edge(m, full):
    # Either orientation denotes the same unrooted bipartition.
    return min((m, full ^ m), key=lambda x: (x.bit_count(), x))


def project(text, labels):
    """Parse the published Newick iteratively. Ignore all numeric annotations."""
    stack = []
    clades = set()
    need_child = True
    full = 0
    prev = ""
    for t in re.findall(r"[(),;]|[^(),;]+", text.strip()):
        if t == "(":
            check(need_child, "opening")
            stack.append([])
        elif t == ",":
            check(stack and not need_child, "separator")
            need_child = True
        elif t == ")":
            check(not need_child and len(stack[-1]) >= 2, "closing")
            sub = sum(stack.pop())
            clades.add(sub)
            if stack:
                stack[-1].append(sub)
            else:
                check(sub == full, "root")
        elif t == ";":
            check(not stack and not need_child, "tree end")
        elif need_child:
            label, _, length = t.partition(":")
            check(stack and label and (not length or re.fullmatch(DECIMAL, length)), "tip")
            run = label.rsplit("_", 1)[-1]
            bit = 1 << labels[run] if run in labels else 0
            check(not full & bit, ("repeated tip", run))
            full |= bit
            stack[-1].append(bit)
            need_child = False
        else:
            check(prev == ")" and META.fullmatch(t), "internal annotation")
        prev = t
    check(prev == ";" and full in clades and text.count(";") == 1, "single Newick")
    return full, {v for x in clades if (v := edge(x, full)).bit_count() >= 2}


def inputs():
    labels = dict(IDS)
    refs = {}
    pairs = {r["runs"]: r for r in read(Path("study/kew3_pair/pairs.tsv.gz"))}
    check(
        len(pairs) == 7239 and pairs["SRR18139173"]["left"] == "43" and "ERR4180185" not in pairs, "crosswalk"
    )
    for r in read(SOURCE / "runs.tsv"):
        i = int(r["left"])
        if not (36 <= i <= 67) or i == 43:
            continue
        run = r["run"]
        p = pairs[run]
        check((p["left"], p["sample"], p["record"]) == (r["left"], r["sample"], r["record"]), "identity")
        check(run not in labels and i not in refs, "duplicate reference")
        labels[run] = i
        refs[i] = set(r["genes"].split(","))
    check(len(refs) == 14, "reference domain")
    order = list(read(SOURCE / "arrival.tsv"))
    rows = [
        (r["gene"], n, {S, E} | {i for i, g in refs.items() if r["gene"] in g})
        for n, r in enumerate(order, 1)
        if r["srr"] == r["err"] == "1"
    ]
    check(len(rows) == 66 and len(order) == 353, "joint presence")
    return labels, order, rows + [("species", 0, {S, E, *refs})]


def rebuild(root, labels, order, rows):
    seq = list(read(root / "sequence_manifest.txt"))
    ids = [r["Sequence_ID"].strip() for r in seq]
    check(
        ids[6173:6175] == ["SRR18139173", "ERR4180185"] and all(ids.count(x) == 1 for x in labels), "manifest"
    )
    genes = list(read(root / "gene_manifest.txt"))
    check([r["Gene_ID"] for r in genes] == [r["gene"] for r in order], "locus order")
    lines = []
    for g, n, expected in rows:
        rel = "tree/species/treeoflife.3.0.tree" if not n else f"tree/gene/{g}.tree"
        raw = (root / rel).read_bytes()
        tips, splits = project(raw.decode(), labels)
        check(tips == mask(expected), ("unexpected sample scope", g, show(tips ^ mask(expected))))
        lines.append((g, n, digest(raw), show(tips), "|".join(map(show, sorted(splits)))))
    return tsv("gene ordinal sha256 tips splits", lines)


def validate(compact, rows):
    seen = []
    for r in compact:
        g, n = r["gene"], int(r["ordinal"])
        tips = parse(r["tips"])
        splits = tuple(map(parse, r["splits"].split("|"))) if r["splits"] else ()
        check(
            len(splits) == len(set(splits))
            and all((v & tips) == v and v == edge(v, tips) and v.bit_count() >= 2 for v in splits),
            "split",
        )
        for x, y in combinations(splits, 2):
            check(not (x & y and x & ~y and y & ~x and tips & ~(x | y)), ("incompatible edges", g))
        seen.append((g, n, tips))
        yield g, n, tips, splits
    check(seen == [(g, n, mask(exp)) for g, n, exp in rows], "order or coverage")


def direction(splits, a, b, c, d):
    # A resolved quartet is certified by any 2|2 split, always the same.
    A, B, C, D = (1 << i for i in (a, b, c, d))
    q = A | B | C | D
    check(q.bit_count() == 4, "four distinct tips")
    for split in splits:
        t = split & q
        if t.bit_count() == 2:
            pair = t if t & A else q ^ t
            return "AB" if pair & B else "AC" if pair & C else "AD"
    return "U"


def sets(tips, intervals):
    return product(*([i for i in range(lo, hi + 1) if (tips >> i) & 1] for lo, hi in intervals))


def recount(compact, rows):
    fixed = []
    near = []
    dual = []
    pairs = []
    for gene, n, tips, splits in validate(compact, rows):
        for node, bounds in MAIN.items():
            counts = Counter()
            marginal = [Counter(), Counter()]
            for x, y, z in sets(tips, bounds):
                s, e = (
                    direction(splits, f, x, y, z) if node == Q1 else direction(splits, x, y, f, z)
                    for f in (S, E)
                )
                fixed.append((gene, n, node, x, y, z, s, e))
                counts[s + "_" + e] += 1
                marginal[0][s] += 1
                marginal[1][e] += 1
            for d in DIR:
                check(marginal[0][d] == sum(counts[d + "_" + x] for x in DIR), "S marginal")
                check(marginal[1][d] == sum(counts[x + "_" + d] for x in DIR), "E marginal")
            check(
                sum(counts.values()) == sum(marginal[0].values()) == sum(marginal[1].values()), "triple total"
            )
            near.append((gene, n, node, sum(counts.values()), *(counts[k] for k in MATRIX)))
        for panel, bounds in DIRECT.items():
            counts = Counter()
            for x, y in sets(tips, bounds):
                d = direction(splits, S, E, x, y)
                counts[d] += 1
                pairs.append((gene, n, panel, x, y, d))
            dual.append((gene, n, panel, sum(counts.values()), *(counts[k] for k in DIR)))
    check(Counter(r[2] for r in fixed if r[1]) == {Q1: 1495, Q2: 3423}, "paired totals")
    check(Counter(r[2] for r in pairs if r[1]) == {"B_C": 1495, "B1_B2": 1420}, "double-focal totals")
    return {
        "near.tsv": tsv(["gene", "ordinal", "node", "n", *MATRIX], near),
        "dual.tsv": tsv(["gene", "ordinal", "panel", "n", *DIR], dual),
        "pairs.tsv": tsv("gene ordinal panel r1 r2 direction", pairs),
        "fixed.tsv": tsv("gene ordinal node r1 r2 r3 S E", fixed),
    }, fixed


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--v3", type=Path, help="Kew 3.0 source folder")
    parser.add_argument("--build", type=Path, help="regenerate in a separate folder, requires --v3")
    args = parser.parse_args()
    labels, order, rows = inputs()
    out = args.build or BASE
    if args.build:
        check(args.v3 and out.resolve() != BASE, "new directory and sources required")
        out.mkdir(parents=True, exist_ok=True)
    if args.v3:
        data = rebuild(args.v3, labels, order, rows)
        if args.build:
            (out / "splits.tsv").write_bytes(data)
        else:
            check(data == (BASE / "splits.tsv").read_bytes(), "source projection")
    data, fixed = recount(read(out / "splits.tsv"), rows)
    from summarise import summary

    data.update(summary(fixed, (Q1, Q2), DIR, MATRIX, tsv))
    for k, v in data.items():
        if args.build:
            (out / k).write_bytes(v)
        else:
            check((BASE / k).read_bytes() == v, k)
    print(
        "Verified 66 genes and species tree.", len(fixed), "visible reference triples including species tree."
    )


if __name__ == "__main__":
    main()
