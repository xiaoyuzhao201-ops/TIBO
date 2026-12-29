"""G41. Exact unrooted split containment on the full published numerical leaf sets."""

import argparse
import csv
import gzip
import json
import re
from collections import Counter
from hashlib import sha256
from pathlib import Path

SETS = {
    "z24": ("z24-raw", "z24-contracted", "z24-retained", "z24-loci"),
    "onekp": ("onekp-uncontracted", "onekp-loci"),
    "chen": ("chen-loci", "chen-contracted"),
}
CHECKS = {
    "z24": (
        (0, 1, "contract"),
        (0, 2, "restrict"),
        (1, 3, "restrict"),
        (2, 3, "contract"),
        (0, 3, "both"),
    ),
    "onekp": ((0, 1, "contract"),),
    "chen": ((0, 1, "contract"),),
}
LIMITS = {"z24": 9524, "onekp": 1178, "chen": 95}
TOKENS = re.compile(rb"[()]|[0-9]+")
ORDER = (
    "before",
    "after",
    "kind",
    "locus",
    "tips_before",
    "tips_after",
    "left_only",
    "right_only",
    "left_splits",
    "right_splits",
    "lost",
    "gained",
    "same_leaves",
    "status",
    "first_added",
)


def require(ok, message):
    if not ok:
        raise ValueError(message)


def body(raw, limit):
    """Numerical tables have frozen, independently verified syntax and SHA-256 digests."""
    stack = [0]
    leaves = 0
    below = []
    for token in TOKENS.findall(raw):
        if token == b"(":
            stack.append(0)
        elif token == b")":
            require(len(stack) > 1, "unpaired parenthesis")
            mask = stack.pop()
            require(mask and mask & (mask - 1), "empty or unary leaf branch")
            stack[-1] |= mask
            below.append(mask)
        else:
            n = int(token)
            require(0 < n <= limit, "unknown leaf")
            bit = 1 << (n - 1)
            require(not leaves & bit, "repeated leaf")
            leaves |= bit
            stack[-1] |= bit
    require(
        raw.endswith(b";") and stack == [leaves] and below and below[-1] == leaves, "truncated tree"
    )
    return leaves, below


def project(data, shared):
    """Orient every bipartition away from the same *numbered* reference leaf.

    Restrict both sides to the exact common leaf set. Duplicate projections
    (including the two root edges) collapse. Trivial splits have no quartet.
    """
    leaves, below = data
    require(shared and not shared & ~leaves, "bad projected reference")
    pivot = shared & -shared
    total = shared.bit_count()
    splits = set()
    for edge in below:
        side = edge & shared
        size = side.bit_count()
        if 1 < size < total - 1:
            splits.add((shared ^ side) if side & pivot else side)
    return splits


def compare(left, right, kind, cache=None, tags=(0, 1)):
    if cache is None:
        cache = {}
    m, n = left[0], right[0]
    common = m & n
    require(common.bit_count() >= 4, "fewer than four common leaves")
    for tag, x in zip(tags, (left, right), strict=True):
        if (tag, common) not in cache:
            cache[tag, common] = project(x, common)
    a, b = (cache[tag, common] for tag in tags)
    added = b - a
    lost = len(a) - len(b) + len(added)
    same = int(m == n)
    matched = (
        not n & ~m
        and not added
        and (kind != "contract" or same)
        and (kind != "restrict" or lost == 0)
    )
    return {
        "tips_before": m.bit_count(),
        "tips_after": n.bit_count(),
        "left_only": (m & ~n).bit_count(),
        "right_only": (n & ~m).bit_count(),
        "left_splits": len(a),
        "right_splits": len(b),
        "lost": lost,
        "gained": len(added),
        "same_leaves": same,
        "status": "matches" if matched else "exception",
        "first_added": format(min(added), "x") if added else "",
    }


def trees(path, meta):
    panel = meta["panel"]
    manifest = (path / panel / "manifest.tsv").read_bytes()
    require(sha256(manifest).hexdigest() == meta["manifest_sha256"], "manifest")
    records = csv.DictReader(manifest.decode("ascii").splitlines(), delimiter="\t")
    members = sha256()
    digest = sha256()
    seen = set()
    with gzip.open(path / panel / "topologies.tsv.gz", "rb") as f:
        header = f.readline()
        require(header == b"locus\ttree\n", "unknown numerical header")
        digest.update(header)
        for raw, r in zip(f, records, strict=True):
            digest.update(raw)
            members.update((r["sha256"] + "  " + r["file"] + "\n").encode("ascii"))
            gene, text = raw.rstrip(b"\n").split(b"\t")
            gene = gene.decode("ascii")
            require(gene == r["locus"] and gene not in seen, "bad locus ordering")
            seen.add(gene)
            info = body(text, LIMITS[panel.partition("-")[0]])
            require(info[0].bit_count() == int(r["tips"]), "leaf count differs")
            yield gene, info
    require(
        len(seen) == meta["loci"]
        and digest.hexdigest() == meta["numeric_sha256"]
        and members.hexdigest() == meta["members_sha256"],
        "source table digest",
    )


def run(study, folder, out):
    sources = {
        r["panel"]: r
        for r in map(json.loads, (study / "topologies/sources.jsonl").read_text().splitlines())
    }
    out.mkdir(parents=True, exist_ok=False)
    metrics = {}
    selected = []
    with (out / "comparisons.tsv").open("x", encoding="ascii", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=ORDER, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for name, group in SETS.items():
            require(
                len({sources[p]["ordered_labels_sha256"] for p in group}) == 1,
                "different leaf numbering",
            )
            selected.extend(sources[p] for p in group)
            for pack in zip(*(trees(folder, sources[p]) for p in group), strict=True):
                require(len({r[0] for r in pack}) == 1, "different marker identities")
                cache = {}
                for i, j, kind in CHECKS[name]:
                    found = compare(pack[i][1], pack[j][1], kind, cache, (i, j))
                    writer.writerow(
                        {
                            "before": group[i],
                            "after": group[j],
                            "kind": kind,
                            "locus": pack[i][0],
                            **found,
                        }
                    )
                    counter = metrics.setdefault(group[i] + " -> " + group[j], Counter())
                    for k in ("left_only", "right_only", "lost", "gained", "same_leaves"):
                        counter[k] += found[k]
                    counter["loci"] += 1
                    counter["exceptions"] += int(found["status"] != "matches")
            print(name, flush=True)
    (out / "sources.jsonl").write_text(
        "".join(json.dumps(m, sort_keys=True) + "\n" for m in selected), encoding="ascii"
    )
    (out / "summary.json").write_text(
        json.dumps(metrics, indent=2, sort_keys=True) + "\n", encoding="ascii"
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--study", type=Path, default=Path("study"))
    p.add_argument("--trees", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    run(args.study, args.trees, args.out)
