"""Extract OneKP Figure 2 tree shapes, or their paired uncontracted controls.

CyVerse DOI 10.25739/8m7t-4e85, ODC PDDL. See docs/research/71-onekp-trees.md.
No network access. Write a new directory only, or compare with the existing release.
"""
import argparse
import csv
import gzip
from hashlib import sha256
from io import BytesIO
from pathlib import Path
import re

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
NAME = "Best.33.FAA.tre"
SOURCE = "f61956deceae2f7f912a59b474aa6e983292fd83a2490099addf717f1ea47cd9"
FULL = "Best.FAA.tre"
ORIGINAL = "54e38226e129509347b4a511e8c2fb4408f96ecd526c909181036c8e93974033"
WORK = ROOT / ".work/onekp-genes"
# Sorted leaf labels of estimated_species_tree.tree (one ASCII label and LF per row).
UNIVERSE = "6e9622a7a25450c12ec8766885b18ed073222efcd5437581fe402645b5eadc9c"
LEAF = re.compile(r"(?<=[(,])([A-Za-z0-9_.]+)(?=:)")
ANNOTATION = re.compile(r"(?<=\))[0-9.]+(?=:)|:[+0-9.eE-]+")


def require(ok, message):
    if not ok:
        raise ValueError(message)


def reference():
    def read(name):
        with gzip.open(DATA / "genetic" / name, "rt", encoding="utf-8", newline="") as f:
            return list(csv.DictReader(f, delimiter="\t"))

    rows = read("onekp_samples.tsv.gz")
    labels = {row["sample"]: row["label"] for row in rows}
    require(len(rows) == len(labels) == len(set(labels.values())) == 692, "sample label collision")
    children, tips = {"": []}, {}
    for row in read("onekp.tsv.gz"):
        key = row["id"]
        require(key not in children, "duplicate reference node")
        children[key] = []
        children[row["parent"]].append(key)
        if row["sample"]:
            tips[key] = labels[row["sample"]]
    require(len(children[""]) == 1, "reference root")
    stack = children[""].copy()
    order = []
    while stack:
        node = stack.pop()
        if node in tips:
            require(not children[node], "internal sample")
            order.append(tips[node])
        else:
            require(len(children[node]) >= 2, "invalid child count")
            stack.extend(reversed(children[node]))
    require(len(order) == len(set(order)) == 692, "reference tip set")
    return order


def read_lines(path, digest):
    raw = path.read_bytes()
    require(sha256(raw).hexdigest() == digest, f"unexpected OneKP archive: {path}")
    lines = raw.split(b"\n")
    require(len(lines) == 411 and not lines[-1] and b"\r" not in raw, "expected 410 LF rows")
    return lines[:-1]


def splits(line, codes):
    """Canonical bipartitions and integral support labels, ignoring the traversal root."""
    stack, edges = [], {}
    used = 0
    for token in re.findall(r"\(|\)[^,);]*|[^(),;]+", line.decode("ascii")):
        if token == "(":
            stack.append([])
        elif token.startswith(")"):
            children = stack.pop()
            require(len(children) >= (2 if stack else 3), "degree-two vertex")
            part = sum(children)
            if stack:
                support = float(token[1:].split(":")[0])
                require(support.is_integer() and 0 <= support <= 100, "non-integral support")
                edges[part] = int(support)
                stack[-1].append(part)
            else:
                require(part == used, "incomplete bipartition")
        else:
            bit = codes[token.split(":")[0]]
            require(not used & bit, "duplicate tip")
            used |= bit
            stack[-1].append(bit)
    result = {min(k, used ^ k): v for k, v in edges.items()}
    require(not stack and len(result) == len(edges), "repeated split")
    return used, result


def audit(folder):
    main = read_lines(folder / NAME, SOURCE)
    full = read_lines(folder / FULL, ORIGINAL)
    labels = {x for line in main for x in LEAF.findall(line.decode("ascii"))}
    codes = {v: 1 << i for i, v in enumerate(sorted(labels))}
    seen = set()
    original = retained = ties = with_ties = 0
    for i, (a, b) in enumerate(zip(main, full), 1):
        mask, kept = splits(a, codes)
        other, all_edges = splits(b, codes)
        require(mask == other and mask not in seen, f"tip identity on line {i}")
        seen.add(mask)
        require(len(all_edges) == mask.bit_count()-3, f"not binary on line {i}")
        require(kept == {k:v for k,v in all_edges.items() if v >= 33}, f"contraction on line {i}")
        original += len(all_edges)
        retained += len(kept)
        ties += sum(v == 33 for v in kept.values())
        with_ties += 33 in kept.values()
    print(f"paired={len(seen)} full={original} retained={retained} removed={original-retained}",
          f"support33={ties} rows_with_33={with_ties}")


def extract(path, uncontracted=False):
    name, digest = (FULL, ORIGINAL) if uncontracted else (NAME, SOURCE)
    lines = read_lines(path, digest)
    trees = [line.decode("ascii") for line in lines]
    taxa = {v for tree in trees for v in LEAF.findall(tree)}
    digest = sha256(("".join(v + "\n" for v in sorted(taxa))).encode("ascii")).hexdigest()
    require(len(taxa) == 1178 and digest == UNIVERSE, "species-tree labels do not match")
    ref = reference()
    external = sorted(taxa.difference(ref))
    require(len(external) == 486, "unexpected reference coverage")
    codes = {label: i for i, label in enumerate(ref + external, 1)}
    manifest = ["locus\tfile\tbytes\tsha256\ttips\treference\texternal\tinternal\tunresolved\n"]
    outgroups = ["tip\tlabel\n"] + [f"{codes[x]}\t{x}\n" for x in external]
    buf = BytesIO()
    with gzip.GzipFile(filename="", mode="wb", fileobj=buf, mtime=0) as stream:
        stream.write(b"locus\ttree\n")
        for i, tree in enumerate(trees, 1):
            members = LEAF.findall(tree)
            n = len(members)
            require(n == len(set(members)), f"duplicate label on line {i}")
            a = sum(codes[v] <= len(ref) for v in members)
            # Substitute labels before erasing the annotations. All delimiters
            # and all multifurcations retain their exact order in the input.
            shape = ANNOTATION.sub("", LEAF.sub(lambda m: str(codes[m[1]]), tree))
            require(re.fullmatch(r"[(0-9,)]*;", shape) and shape.count(",") == n - 1,
                    f"unsupported notation on line {i}")
            arity = []
            for ch in shape:
                if ch == "(":
                    arity.append(1)
                elif ch == ",":
                    arity[-1] += 1
                elif ch == ")":
                    degree = arity.pop()
                    require(degree >= (2 if arity else 3), f"degree on line {i}")
            require(not arity, f"unclosed node on line {i}")
            internal = shape.count("(") - 1
            record = (i, f"{name}#L{i}", len(lines[i-1]), sha256(lines[i-1]).hexdigest(),
                      n, a, n-a, internal, n-3-internal)
            manifest.append("\t".join(map(str, record)) + "\n")
            stream.write(f"{i}\t{shape}\n".encode("ascii"))
    return {"topologies.tsv.gz": buf.getvalue(), "outgroups.tsv": "".join(outgroups).encode("ascii"),
            "manifest.tsv": "".join(manifest).encode("ascii")}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", nargs="?", type=Path, help="tree file, or directory for --audit")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--uncontracted", action="store_true", help="use the paired Best.FAA.tre")
    mode.add_argument("--audit", action="store_true", help="only verify all paired tree splits")
    parser.add_argument("--output", type=Path, help="new directory, never overwritten")
    args = parser.parse_args()
    if args.audit:
        if args.output:
            parser.error("--audit does not write files")
        audit(args.source or WORK)
        return
    files = extract(args.source or WORK / (FULL if args.uncontracted else NAME), args.uncontracted)
    reference_dir = DATA / ("onekp-uncontracted" if args.uncontracted else "onekp-loci")
    if args.output:
        args.output.mkdir(parents=True, exist_ok=False)
    for name, data in files.items():
        if args.output:
            with (args.output / name).open("xb") as f:
                f.write(data)
        else:
            require((reference_dir / name).read_bytes() == data, f"byte mismatch: {name}")
        print(name, len(data), sha256(data).hexdigest())


if __name__ == "__main__":
    main()
