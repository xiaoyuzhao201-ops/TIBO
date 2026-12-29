"""Check G73 sector counts independently with original projected tree splits."""

import argparse
import csv
import gzip
import re
from collections import Counter, defaultdict
from hashlib import sha256
from pathlib import Path

HERE = Path(__file__).resolve().parents[1]
STUDY = HERE.parent
TOKEN = re.compile(rb"\(|\)|(?<=[(,])[^:(),;]+")
RUN = re.compile(rb"(?<![A-Za-z0-9])[DES]RR[0-9]+(?![A-Za-z0-9])")


def read(path):
    with (gzip.open if path.suffix == ".gz" else open)(
        path, "rt", encoding="utf-8-sig"
    ) as f:
        yield from csv.DictReader(f, delimiter="\t")


def index(raw, ids, legacy=False):
    tokens = TOKEN.findall(raw)
    if legacy:
        counts = Counter(x for token in tokens for x in RUN.findall(token))
    splits, stack, paths = [], [], {}
    for token in tokens:
        if token == b"(":
            stack.append(len(splits))
            splits.append(0)
        elif token == b")":
            b = splits[stack.pop()]
            if stack:
                splits[stack[-1]] |= b
        else:
            if legacy:
                run = token.split(b"_")[-1]
                if run not in ids or counts[run] != 1 or RUN.findall(token) != [run]:
                    continue
                t, h = ids[run]
                assert sha256(token).hexdigest() == h
            else:
                t = int(token)
            if t in WANTED:
                paths[t] = tuple(stack)
            splits[stack[-1]] |= 1 << t
    return splits, paths


def classify(tree, e, x, c, outer):
    # A pairs x with e, so D must lie on the same split side as c alone.
    # B pairs e with c, isolating x alongside D. C pairs e with D.
    splits, paths = tree
    sectors = []
    for z, a, b in ((c, x, e), (x, e, c), (e, x, c)):
        first, second = set(paths[z]), set(paths[a]) & set(paths[b])
        marked = first - set(paths[a]) - set(paths[b])
        reverse = second - first
        inside = splits[min(marked)] if marked else 0
        outside = ~splits[max(reverse)] if reverse else 0
        sectors.append((inside | outside) & outer)
    sectors.append(outer & ~(sectors[0] | sectors[1] | sectors[2]))
    assert sum(v.bit_count() for v in sectors) == outer.bit_count()
    return sectors


def arms(version):
    mapping = {
        int(r["left"]): int(r["right"])
        for r in read(STUDY / "g27/g23/inputs/matching.tsv.gz")
        if r["peer"] == "nuclear" and r["policy"] == "literal_runs"
    }
    rows = [
        r
        for r in read(STUDY / "older_kew/identity/accepted.tsv.gz")
        if r["version"] == version
        and r["correction_list"] == "0"
        and int(r["left"]) in mapping
    ]
    ids = {
        r["runs"].encode(): (mapping[int(r["left"])], r["leaf_sha256"]) for r in rows
    }
    tips = {t for t, h in ids.values()}
    assert tips == {
        int(r["tip"])
        for r in read(HERE / "counts/links.tsv.gz")
        if r["version"] == version
    }
    parent = {}
    groups = defaultdict(set)
    for r in read(STUDY / "g27/g23/inputs/scaffold.tsv.gz"):
        n = r["node"]
        parent[n] = r["parent"]
        if r["left"] and int(r["left"]) in mapping:
            t = mapping[int(r["left"])]
            if t in tips:
                while n:
                    groups[n].add(t)
                    n = parent[n]
    pool = {
        int(r["tip"]): (r["run"].encode(), r["leaf_sha256"])
        for r in read(STUDY / "g70/counts/registration.tsv")
        if r["version"] == version and r["eligible"] == "1"
    }
    active = {}
    for r in read(HERE / "counts/coverage.tsv"):
        if r["version"] != version:
            continue
        n = r["node"]
        e = int(r["e"])
        a, c, d = groups[n], groups[parent[n]] - groups[n], tips - groups[parent[n]]
        assert r["missing"] == "".join(
            x for x, v in zip("eACD", (e in pool, a, c, d)) if not v
        )
        if not r["missing"]:
            run, digest = pool[e]
            ids[run] = (e, digest)
            active[n, e] = (a, c, sum(1 << j for j in d))
    return ids, active


WANTED = {int(r["tip"]) for r in read(STUDY / "g67/counts/materials.tsv")}


def main(trees, originals):
    if not __debug__:
        raise RuntimeError("requires assertions")
    files = {(r["release"], r["gene"]): r for r in read(STUDY / "g36/originals.tsv")}
    data = defaultdict(list)
    for r in read(HERE / "counts/cells.tsv.gz"):
        data[int(r["position"]), r["version"], r["panel"]].append(r)
    versions = {v: arms(v) for v in ("1.1", "2.1")}
    panels = {
        p: read(trees / p / "topologies.tsv.gz")
        for p in sorted({p for i, v, p in data})
    }
    total = 0
    for i in range(353):
        current = {}
        for p, it in panels.items():
            row = next(it)
            current[p] = index(row["tree"].encode(), None)
        for v, (ids, active) in versions.items():
            locus = row["locus"]
            if (v, locus) in files:
                blob = (originals / f"{v}-{locus}.tree").read_bytes()
                assert sha256(blob).hexdigest() == files[v, locus]["sha256"]
                old = index(blob, ids, True)
            else:
                old = ([0], {})
            for p, new in current.items():
                common = old[0][0] & new[0][0]
                for r in data.pop((i, v, p)):
                    assert r["locus"] == locus and int(r["missing_file"]) == int(
                        (v, locus) not in files
                    )
                    e = int(r["e"])
                    a, c, d = active[r["node"], e]
                    aa = [j for j in a if (common >> j) & 1]
                    cc = [j for j in c if (common >> j) & 1]
                    out = d & common
                    assert [len(aa), len(cc), out.bit_count()] == [
                        int(r[k]) for k in "ACD"
                    ]
                    if not ((common >> e) & 1 and aa and cc and out):
                        assert not r["AA"]
                        continue
                    counts = Counter()
                    for x in aa:
                        for s in cc:
                            left = classify(old, e, x, s, out)
                            right = classify(new, e, x, s, out)
                            for j, m in zip("ABCU", left):
                                for k, n in zip("ABCU", right):
                                    counts[j + k] += (m & n).bit_count()
                    assert all(int(r[k]) == t for k, t in counts.items()), (
                        v,
                        locus,
                        r,
                        counts,
                    )
                    total += sum(counts.values())
    assert not data
    print(total, "paired quartet observations including repeated treatments")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--trees", type=Path, required=True)
    p.add_argument("--originals", type=Path, required=True)
    a = p.parse_args()
    main(a.trees, a.originals)
