"""Offline provenance audit of derived TIBO topology panels, using tree files only.

The five primary G23 inputs and four original-neighbourhood sensitivity panels
are supported. No accessions, locality data or sequence files are required.
The script does not fetch, extract archives, or modify any input.
Each panel needs topologies.tsv.gz and manifest.tsv. The four public trees
site/data/{kew4,nuclear,chen,onekp}.json.gz establish terminal numbering.
"""

import argparse
import csv
import gzip
import json
import re
from hashlib import sha256
from pathlib import Path

GROUPS = {
    "loci": ("kew4", 20475, 10, 353),
    "z24-loci": ("nuclear", 9512, 12, 353),
    "z24-raw": ("nuclear", 9512, 12, 353),
    "z24-contracted": ("nuclear", 9512, 12, 353),
    "z24-retained": ("nuclear", 9512, 12, 353),
    "chen-loci": ("chen", 91, 4, 1005),
    "chen-contracted": ("chen", 91, 4, 1005),
    "onekp-loci": ("onekp", 692, 486, 410),
    "onekp-uncontracted": ("onekp", 692, 486, 410),
}
KEW_SHA = "ff2cdf88a6f46da1f4155b36a4d9a96a838d415f9d609b8c8a284019f6e11b20"
ONEKP = {
    "onekp-loci": (
        "Best.33.FAA.tre",
        "f61956deceae2f7f912a59b474aa6e983292fd83a2490099addf717f1ea47cd9",
    ),
    "onekp-uncontracted": (
        "Best.FAA.tre",
        "54e38226e129509347b4a511e8c2fb4408f96ecd526c909181036c8e93974033",
    ),
}
ZPATH = {
    "z24-loci": "07_treeshrink/genes/g{}/output.tre",
    "z24-raw": "06_gene_trees/g{}-fasttree.tre",
    "z24-contracted": "07_treeshrink/genes/g{}/input.tre",
}
LEAF = re.compile(rb"(?<=[(,])[^(),:;]+")
TOKEN = re.compile(rb"[(]|[)][^(),:;]*|(?<=[(,])[^(),:;]+")
NUMBER = re.compile(rb"[0-9]+")


def digest(v):
    return sha256(v).hexdigest()


def insist(truth, why):
    if not truth:
        raise ValueError(why)


def raw_trees(p):
    with gzip.open(p / "topologies.tsv.gz", "rb") as f:
        insist(next(f) == b"locus\ttree\n", "unknown numeric header")
        for line in f:
            label, tree = line.rstrip(b"\n").split(b"\t")
            yield label.decode("ascii"), tree


def emitted(top):
    if len(top) == 2:
        left, right = top
        if left.startswith(b"("):
            top = [left[1:-1], right]
        else:
            insist(right.startswith(b"("), "root arity")
            top = [left, right[1:-1]]
    return b"(" + b",".join(top) + b");"


def numeric(raw, mapping, shrink=False, select=None):
    """Retain source order. The only removed vertices are serialization roots,
    contracted Chen weak edges when requested, and unary nodes on restriction."""
    stack = []
    seen = set()
    s = raw.strip()
    insist(s.startswith(b"(") and s.endswith(b";"), "tree boundary")
    for piece in TOKEN.findall(s):
        if piece == b"(":
            stack.append([])
        elif piece.startswith(b")"):
            node = stack.pop()
            if not stack:
                top = node
            elif not node:
                insist(select is not None, "empty subtree")
            elif len(node) == 1:
                insist(select is not None, "unary source subtree")
                stack[-1].append(node[0])
            elif shrink and int(piece[1:]) <= 50:
                stack[-1].extend(node)
            else:
                stack[-1].append(b"(" + b",".join(node) + b")")
        else:
            insist(piece not in seen, "duplicate label")
            seen.add(piece)
            if select is None or piece in select:
                stack[-1].append(mapping[piece] if mapping else piece)
    insist(not stack and (select is None or select <= seen), "unclosed tree or missing label")
    return emitted(top), seen


def references(site, study):
    table = json.loads(gzip.decompress((site / (study + ".json.gz")).read_bytes()))["rows"]
    samples = []
    for i, (p, _, label, *_) in enumerate(table):
        insist((0 <= p < i if i else p == -1), "source tree parent")
        if label:
            samples.append(label)
    insist(len(samples) == len(set(samples)), "sample collision")
    return samples


def kew_release(path, site):
    raw = path.read_bytes()
    insist(digest(raw) == KEW_SHA, "Kew species tree checksum")
    tips = LEAF.findall(raw)
    refs = references(site, "kew4")
    insist(
        len(tips) == len(set(tips)) == 20485 and refs == [f"k4-s{i:05d}" for i in range(1, 20476)],
        "Kew roster",
    )
    # Compare all projected internal memberships to the public source tree.
    order = {k: j + 1 for j, k in enumerate(tips[10:])}
    branches = set()
    stack = []
    for piece in TOKEN.findall(raw):
        if piece == b"(":
            stack.append([])
        elif piece.startswith(b")"):
            children = stack.pop()
            if children:
                interval = (children[0][0], children[-1][1])
                if len(children) > 1:
                    branches.add(interval)
                if stack:
                    stack[-1].append(interval)
        elif piece in order:
            i = order[piece]
            stack[-1].append((i, i))
    tree = json.loads(gzip.decompress((site / "kew4.json.gz").read_bytes()))["rows"]
    intervals = [[] for _ in tree]
    for i in reversed(range(len(tree))):
        p, _, sample, *_ = tree[i]
        if sample:
            bounds = (int(sample[4:]),) * 2
        else:
            bounds = min(v[0] for v in intervals[i]), max(v[1] for v in intervals[i])
            branches.remove(bounds)
        if p >= 0:
            intervals[p].append(bounds)
    insist(not branches and not stack, "unmatched Kew projection")
    return tips[10:], sorted(tips[:10])


def manifest(p):
    with (p / "manifest.tsv").open(encoding="ascii") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def per_panel(opts, key):
    directory = opts.panels / key
    study, n, extra, nloci = GROUPS[key]
    entries = manifest(directory)
    ids = [r["locus"] for r in entries]
    insist(len(set(ids)) == len(ids) == nloci and ids == sorted(ids, key=int), "locus identities")
    if study in ("nuclear", "kew4"):
        insist(
            digest("".join("g" + k + "\n" for k in ids).encode())
            == "3e10cf54a5f5f5eae1fa07202e45fe36a212e591409deea445e1706b49885737",
            "Kew/Z24 locus list",
        )
    else:
        insist(ids == [str(v) for v in range(1, nloci + 1)], "locus line numbering")
    if study == "kew4":
        names, external = kew_release(opts.species, opts.site)
    else:
        labels = references(opts.site, study)
        if study == "nuclear":
            names = [x.encode("ascii") for x in labels]
            external = b"s17275 s17409 s17419 s17711 s17789 s18015 s18047 s18137 s18215 s18225 s18411 s18419".split()
        elif study == "chen":
            insist(all(x.startswith("c22-") for x in labels), "unexpected Chen code")
            names = [x[4:].encode("ascii") for x in labels]
            external = b"acoramer atri291 austscan nympcolor".split()
            insist(
                [r["file"] for r in entries] == sorted(r["file"] for r in entries), "Chen path order"
            )
        else:
            insist(all(x.startswith("1kp-") for x in labels), "unexpected OneKP code")
            names = [x[4:].encode("ascii") for x in labels]
            source_file, source_digest = ONEKP[key]
            payload = (opts.onekp / source_file).read_bytes()
            insist(digest(payload) == source_digest, "OneKP checksum")
            all_lines = payload.splitlines()
            insist(len(all_lines) == nloci, "unexpected OneKP line count")
            external = sorted(set(LEAF.findall(payload)) - set(names))
    mapping = {label: str(j).encode("ascii") for j, label in enumerate(names + external, 1)}
    insist(len(names) == n and len(external) == extra and len(mapping) == n + extra, "terminal mapping")
    if (directory / "outgroups.tsv").is_file():
        with (directory / "outgroups.tsv").open(encoding="ascii") as f:
            actual = [
                (int(r["tip"]), r["label"].encode("ascii")) for r in csv.DictReader(f, delimiter="\t")
            ]
        insist(actual == list(enumerate(external, n + 1)), "outside labels")
    if key == "z24-retained":
        raw_panel = raw_trees(opts.panels / "z24-raw")
        final_panel = raw_trees(opts.panels / "z24-loci")
    checksum = sha256(b"locus\ttree\n")
    total = 0
    terminal_count = 0
    member_list = []
    for j, (r, (locus, expected)) in enumerate(zip(entries, raw_trees(directory), strict=True)):
        insist(locus == r["locus"] and re.fullmatch("[0-9]+", locus), "locus label")
        filename = r["file"]
        if key == "loci":
            insist(filename == locus + ".tree", "unexpected Kew path")
            raw = (opts.kew / filename).read_bytes()
        elif key in ZPATH:
            insist(filename == ZPATH[key].format(locus), "unexpected Z24 path")
            sha = r["sha256"]
            insist(re.fullmatch("[a-f0-9]{64}", sha), "Z24 hash syntax")
            grouped = opts.z24 / "pure" / sha
            raw = (grouped if grouped.is_file() else opts.z24 / filename).read_bytes()
        elif key == "z24-retained":
            original, whole = next(raw_panel)
            subset, final = next(final_panel)
            insist(
                locus == original == subset
                and digest(whole) == r["source_sha256"]
                and digest(final) == r["selector_sha256"],
                "Z24 selector",
            )
            keep = set(NUMBER.findall(final))
            observed, prior = numeric(whole, None, select=keep)
            insist(len(prior) - len(keep) == int(r["omitted"]), "Z24 restriction count")
            raw = observed + b"\n"
        elif study == "chen":
            insist(
                re.fullmatch(r"cluster[0-9]+_[0-9]+\.raxml_bs\.tre", filename), "unexpected Chen path"
            )
            raw = (opts.chen / "2_MO_alignment_trees" / "MO_1005genes_trees" / filename).read_bytes()
        else:
            insist(filename == source_file + "#L" + locus, "OneKP line indexing")
            raw = all_lines[j]
        insist(
            digest(raw) == r["sha256"] and len(raw) == int(r["bytes"]),
            "source digest or count " + key + " " + locus,
        )
        if key != "z24-retained":
            observed, _ = numeric(raw, mapping, shrink=key == "chen-contracted")
        insist(observed == expected, "projected numeric topology " + key + " " + locus)
        leaves = NUMBER.findall(observed)
        insist(
            len(leaves) == int(r["tips"]) and sum(int(x) > n for x in leaves) == int(r["external"]),
            "leaf census",
        )
        if "internal" in r:
            insist(int(r["internal"]) == observed.count(b"(") - 1, "edge census")
        total += len(raw)
        terminal_count += len(leaves)
        member_list.append(r["sha256"] + "  " + filename + "\n")
        checksum.update(locus.encode() + b"\t" + observed + b"\n")
    label_hash = digest(b"".join(x + b"\n" for x in names + external))
    return {
        "panel": key,
        "loci": nloci,
        "tips": terminal_count,
        "source_bytes": total,
        "manifest_sha256": digest((directory / "manifest.tsv").read_bytes()),
        "members_sha256": digest("".join(member_list).encode("ascii")),
        "ordered_labels_sha256": label_hash,
        "numeric_sha256": checksum.hexdigest(),
        "gzip_sha256": digest((directory / "topologies.tsv.gz").read_bytes()),
    }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--panels", type=Path, default=Path("data"))
    p.add_argument("--site", type=Path, default=Path("site/data"))
    p.add_argument("--kew", type=Path, default=Path(".raw/Kew-4.0-gene"))
    p.add_argument("--species", type=Path, default=Path(".work/pristine/kew/treeoflife.4.0.tree"))
    p.add_argument("--z24", type=Path, default=Path(".work/z24-genes"))
    p.add_argument("--chen", type=Path, default=Path(".work/chen-genes"))
    p.add_argument("--onekp", type=Path, default=Path(".work/onekp-genes"))
    p.add_argument("--panel", action="append", choices=GROUPS)
    args = p.parse_args()
    for k in args.panel or GROUPS:
        print(json.dumps(per_panel(args, k), sort_keys=True), flush=True)


if __name__ == "__main__":
    main()
