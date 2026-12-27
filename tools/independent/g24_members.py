"""Independent G24 scope audit from public numeric tree files only.

Usage from a public checkout:
    python3 -IB tools/independent/g24_members.py --out /path/to/new-directory
    python3 -IB tools/independent/g24_members.py --verify /path/to/existing-directory

For each G10 local group A, inspect all overlapping Kew subtrees B by
a left-to-right traversal with binary searches on sorted anchor positions.
The ordinal of Kew's first terminal is 1. The signature in crossings.tsv is
SHA-256 over X|Z|Y, each region sorted numerically, serialized in unpadded
decimal ASCII separated by commas. There is no trailing pipe or newline.
D is the complement of those three regions in {1,...,20475}. No sample names,
new observations, gene votes or published support values enter the comparison.
"""

import argparse
import csv
import gzip
import io
import json
from bisect import bisect_left, bisect_right
from collections import Counter
from hashlib import sha256
from pathlib import Path

N = 20475


def check(ok, why):
    if not ok:
        raise ValueError(why)


def sha(data):
    return sha256(data).hexdigest()


def numbers(group):
    return ",".join(map(str, group))


def signature(*groups):
    return sha("|".join(map(numbers, groups)).encode("ascii"))


def rows(blob):
    return list(csv.DictReader(io.StringIO(gzip.decompress(blob).decode("utf-8")), delimiter="\t"))


def tsv(records):
    s = io.StringIO()
    writer = csv.DictWriter(s, fieldnames=tuple(records[0]), delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerows(records)
    return s.getvalue().encode("ascii")


class Tree:
    def __init__(self, table):
        self.parent = {}
        self.children = {}
        self.tip = {}
        self.internals = []
        seen = set()
        for k, p, x in table:
            check(
                k and k not in self.parent and (not self.parent if not p else p in self.parent),
                "missing parent, repeated record or multiple roots",
            )
            self.parent[k] = p
            self.children[k] = []
            if p:
                self.children[p].append(k)
            else:
                self.root = k
            if x:
                check(1 <= x <= N and x not in seen, "terminal outside scope or repeated")
                self.tip[k] = x
                seen.add(x)
            else:
                self.internals.append(k)
        check(len(seen) == N and len(self.internals) == N - 1, "wrong number of leaves or forks")
        self.members = {}
        for k in reversed(self.parent):
            child = self.children[k]
            if k in self.tip:
                check(not child, "sample on internal node")
                self.members[k] = (self.tip[k],)
            else:
                check(len(child) == 2, "expected binary tree")
                self.members[k] = tuple(sorted(self.members[child[0]] + self.members[child[1]]))
        check(self.members[self.root] == tuple(range(1, N + 1)), "disconnected tree")

    def sister(self, k):
        a, b = self.children[self.parent[k]]
        return b if k == a else a

    def daughter_sets(self, k):
        return {self.members[u] for u in self.children[k]}


def inputs(root):
    folder = root / "study/g23/inputs"
    blobs = {
        path: path.read_bytes()
        for path in (
            folder / "scaffold.tsv.gz",
            folder / "candidates.tsv.gz",
            root / "site/data/kew4.json.gz",
        )
    }
    sources = {path.relative_to(root).as_posix(): sha(blob) for path, blob in blobs.items()}
    scaffold = rows(blobs[folder / "scaffold.tsv.gz"])
    candidates = rows(blobs[folder / "candidates.tsv.gz"])
    source = json.loads(gzip.decompress(blobs[root / "site/data/kew4.json.gz"]))["rows"]
    ordinal = {r["sample"]: int(r["left"]) for r in scaffold if r["sample"]}
    check(len(ordinal) == N and all(s == f"k4-s{i:05d}" for s, i in ordinal.items()), "anchor ordinal")
    g = Tree((r["node"], r["parent"], ordinal.get(r["sample"], 0)) for r in scaffold)
    sample_ids = {ordinal[r["sample"]]: r["id"] for r in scaffold if r["sample"]}
    stable = {r["node"]: r["id"] for r in scaffold}
    check(len(stable) == len(set(stable.values())) == 2 * N - 1, "duplicate group ID")
    for k in g.internals:
        expected = (
            "tbc" + sha("\0".join(sorted(sample_ids[x] for x in g.members[k])).encode("ascii"))[:20]
        )
        check(expected == stable[k], "incorrect descendant signature")

    def numeric():
        pos = 0
        for i, (p, k, s, *_) in enumerate(source):
            check((p == -1 if not i else 0 <= p < i), "Kew parent index")
            if s:
                pos += 1
                check(ordinal.get(s) == pos, "Kew position disagrees with anchor")
            yield k, (source[p][1] if i else ""), pos if s else 0

    kew = Tree(numeric())
    for k in kew.internals:
        v = kew.members[k]
        check(len(v) == v[-1] - v[0] + 1, "Kew descendants not contiguous")
    check(
        len(candidates) == N - 2 and {r["node"] for r in candidates} == set(g.internals) - {g.root},
        "candidate roster",
    )
    local = []
    for r in candidates:
        k = r["node"]
        check(
            stable[k] == r["id"] and int(r["samples"]) == len(g.members[k]), "wrong candidate identity"
        )
        check(
            r["local"] in ("0", "1") and (r["gate"] == "candidate") == (r["local"] == "1"),
            "local gate disagreement",
        )
        if r["local"] == "1":
            check(r["passing_starts"] == "3" and r["forced"] == "353", "missing local criteria")
            local.append(k)
    check(len(local) == 11963, "wrong number of eligible G10 groups")
    return g, kew, stable, sorted(local), sources


def inspect(g, peer, stable, k):
    A = g.members[k]
    members = set(A)
    daughters = g.daughter_sets(k)
    sister = g.members[g.sister(k)]
    eq = ""
    mrca = peer.root
    enclosing = 0
    inside = 0
    maximal = 0
    comparisons = []
    # Any pruned subtree is either disjoint or wholly contained in A. Its
    # descendants cannot cross A. When B contains A we follow both child nodes.
    stack = [peer.root]
    while stack:
        b = stack.pop()
        B = peer.members[b]
        low = bisect_left(A, B[0])
        high = bisect_right(A, B[-1])
        n = high - low
        if not n:
            continue
        if n == len(A):
            mrca = b
            if n == len(B):
                eq = b
            elif b != peer.root:
                enclosing += 1
        if n == len(B):
            maximal += 1
            inside += len(B) - 1 - int(b == eq)
            continue
        if n < len(A):
            x = A[low:high]
            z = A[:low] + A[high:]
            y = tuple(i for i in B if i not in members)
            d = N - len(x) - len(y) - len(z)
            check(
                len(x) == len(members.intersection(B)) and x and z and y and d >= 0, "invalid crossing"
            )
            check(len(x) + len(y) == len(B) and len(x) + len(z) == len(A), "wrong partition sizes")
            near_a = {x, z} == daughters
            near_b = {x, y} == peer.daughter_sets(b)
            other = peer.members[peer.sister(b)]
            # The sister can be on either side of the external pair. These
            # diagnostics refer to F only. A fitted gene panel may also have
            # external records not present in this comparison universe.
            a_partition = near_a and (
                sister == y or (len(sister) == d and not set(sister).intersection(y))
            )
            b_partition = near_b and (
                other == z or (len(other) == d and not set(other).intersection(z))
            )
            comparisons.append(
                {
                    "node": k,
                    "id": stable[k],
                    "branch": b,
                    "x": len(x),
                    "z": len(z),
                    "y": len(y),
                    "d": d,
                    "signature": signature(x, z, y),
                    "first_x": x[0],
                    "first_z": z[0],
                    "first_y": y[0],
                    "g10_children": int(near_a),
                    "kew_children": int(near_b),
                    "g10_four_on_f": int(a_partition),
                    "kew_four_on_f": int(b_partition),
                }
            )
        stack.extend(reversed(peer.children[b]))
    check(bool(eq) != bool(comparisons), "a fully bifurcating tree must match or cross")
    check(inside == len(A) - maximal - int(bool(eq)), "contained subtree count")
    other = N - 2 - len(comparisons) - int(bool(eq)) - inside - enclosing
    check(other >= 0, "wrong relationship counts")
    comparison = sorted(comparisons, key=lambda r: r["branch"])
    check(len({r["signature"] for r in comparison}) == len(comparison), "duplicate crossing")
    row = {
        "node": k,
        "id": stable[k],
        "members": len(A),
        "member_sha256": signature(A),
        "status": "shared" if eq else "conflict",
        "same": eq,
        "smallest_container": mrca,
        "container_size": len(peer.members[mrca]),
        "strict_subgroups": inside,
        "strict_supergroups_nonroot": enclosing,
        "disjoint_nonroot": other,
        "rivals": len(comparison),
        "empty_d": sum(r["d"] == 0 for r in comparison),
        "children_equal": int(daughters == peer.daughter_sets(eq)) if eq else "",
        "sister_equal": int(sister == peer.members[peer.sister(eq)]) if eq else "",
    }
    return row, comparison


def make(root):
    g, kew, stable, keys, sources = inputs(root)
    ledger = []
    pairs = []
    for k in keys:
        row, group = inspect(g, kew, stable, k)
        ledger.append(row)
        pairs.extend(group)
    degree = Counter(r["branch"] for r in pairs)
    check(len({(r["node"], r["branch"]) for r in pairs}) == len(pairs), "duplicate pair")
    report = {
        "inputs_sha256": sources,
        "f": N,
        "eligible": len(ledger),
        "classifications": dict(Counter(r["status"] for r in ledger)),
        "shared_and_same_children": sum(r["children_equal"] == 1 for r in ledger),
        "shared_and_same_sister": sum(r["sister_equal"] == 1 for r in ledger),
        "shared_and_same_neighbourhood": sum(
            r["children_equal"] == r["sister_equal"] == 1 for r in ledger
        ),
        "pairs": len(pairs),
        "distinct_kew_rivals": len(degree),
        "reused_kew_rivals": sum(v > 1 for v in degree.values()),
        "structural_no_d": sum(r["d"] == 0 for r in pairs),
        "smallest_d": min(r["d"] for r in pairs),
        "same_g10_four_regions_on_f": sum(r["g10_four_on_f"] for r in pairs),
        "same_kew_four_regions_on_f": sum(r["kew_four_on_f"] for r in pairs),
        "same_both_four_regions_on_f": sum(r["kew_four_on_f"] * r["g10_four_on_f"] for r in pairs),
        "maximum_rivals": max(r["rivals"] for r in ledger),
    }
    result = {"branches.tsv": tsv(ledger), "crossings.tsv": tsv(pairs)}
    report["outputs_sha256"] = {key: sha(raw) for key, raw in result.items()}
    result["summary.json"] = (json.dumps(report, indent=2, sort_keys=True) + "\n").encode("ascii")
    return result


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root", type=Path, default=Path.cwd())
    mode = p.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out", type=Path)
    mode.add_argument("--verify", type=Path)
    a = p.parse_args()
    result = make(a.root)
    if a.out:
        a.out.mkdir(parents=True, exist_ok=False)
    for name, raw in result.items():
        if a.out:
            with (a.out / name).open("xb") as f:
                f.write(raw)
        else:
            check((a.verify / name).read_bytes() == raw, "altered output " + name)
    print(result["summary.json"].decode(), end="")


if __name__ == "__main__":
    main()
