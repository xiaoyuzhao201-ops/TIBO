"""Independent audit of scope37 with the standard library and archived study tables only."""

import argparse
import csv
import gzip
import json
import re
from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
from math import prod
from pathlib import Path
from struct import Struct

STUDY = Path(__file__).resolve().parents[1]
OUT = "tel_followup/"
CELL = Struct("<4H4Q")
LABELS = ("xz", "xy", "yz", "unresolved")
COLUMNS = ("x", "z", "y", "d", *LABELS)
ORDER = "NSME"
DELTAS = ("NS", "SM", "NM")
MANIFEST = "0717df71dcaae6b81618e396f967828dbe783278e8cf8c75c43512591b87067e"


def check(ok, *context):
    if not ok:
        raise ValueError(str(context))


def rows(name):
    opener = gzip.open if name.endswith(".gz") else open
    with opener(STUDY / name, "rt", encoding="utf-8", newline="") as stream:
        yield from csv.DictReader(stream, delimiter="\t", strict=True)


def keyed(name, *columns):
    result = {}
    for r in rows(OUT + name):
        key = tuple(r[x] for x in columns)
        check(key not in result, "duplicate", name, key)
        result[key] = r
    return result


def numeric(x):
    return format(float(x), ".17g")


def verify(r, **fields):
    for name, value in fields.items():
        check(r[name] == str(value), "unexpected", r.get("test"), name, r[name], value)


def count_panel(manifest, name):
    size = 353 * 2837 * CELL.size
    expected = manifest["files"][name]
    with gzip.open(STUDY / f"g37/counts/{name}.bin.gz", "rb") as src:
        raw = src.read(size + 1)
    check(
        len(raw) == size == expected["size"] and sha256(raw).hexdigest() == expected["sha256"], name
    )
    return raw


def decisions(vectors):
    n = len(vectors)
    if not n:
        return "missing"
    if n == 1:
        return "single"
    for d in range(3):
        values = [row[d] for row in vectors]
        if 2 * (sum(values) - max(values)) > n - 1:
            return LABELS[d]
    return "mixed"


def profile(r, entries, withdraw=False):
    """Use reduced fractions for each observation, retaining positions before filtering."""
    vectors = [tuple(Fraction(i, sum(row)) for i in row) for _, _, row in entries]
    vote = decisions(vectors)
    n = len(vectors)
    verify(r, usable=n, vote=vote)
    for b in (0, 1):
        subset = [vec for (i, _, _), vec in zip(entries, vectors, strict=True) if i % 2 == b]
        verify(r, **{"half" + str(b): decisions(subset), "n" + str(b): len(subset)})
    means = {}
    worst = None
    evidence = {}
    for i, d in enumerate(LABELS):
        scores = [v[i] for v in vectors]
        total = sum(scores)
        if n:
            means[d] = total / n
        values = {
            d: numeric(means[d]) if n else "",
            "count_" + d: sum(row[i] for _, _, row in entries),
        }
        if i < 3:
            bound = (total - max(scores)) / (n - 1) if n > 1 else None
            values["min_" + d] = numeric(bound) if n > 1 else ""
        verify(r, **values)
        if d == vote and withdraw:
            ranked = sorted(range(n), key=scores.__getitem__, reverse=True)
            high, second = ranked[:2]
            if n > 2:
                worst = (total - scores[high] - scores[second]) / (n - 2)
            evidence = dict(
                mean=means[d],
                worst_one=entries[high][1],
                min_one=bound,
                next_gene=entries[second][1] if n > 2 else "",
                min_two=worst if n > 2 else "",
            )
    if withdraw:
        status = (
            "not_directional"
            if not evidence
            else "too_few"
            if worst is None
            else "kept"
            if 2 * worst > 1
            else "lost"
        )
        verify(r, drop_two=status)
    return means, evidence


def enumerate_deletions(entries, fields):
    """For each opposed comparison, literally try every pair as an independent minimum check."""
    d = LABELS.index(fields["vote"])
    scores = {g: Fraction(row[d], sum(row)) for _, g, row in entries}
    n = len(entries)
    total = sum(scores.values())
    one = {g: (total - p) / (n - 1) for g, p in scores.items()}
    check(
        one[fields["worst_one"]] == min(one.values()) == Fraction(fields["min_one"]), "withdraw one"
    )
    best = min((total - a - b) / (n - 2) for a, b in combinations(scores.values(), 2))
    check(best == Fraction(fields["min_two"]), "withdraw two")
    return n * (n - 1) // 2


def audit(manifest):
    primary = {r[k] for r in rows("g33/inputs/cases.tsv.gz") for k in ("base", "a", "b") if r[k]}
    check(len(primary) == 2746, "G33 primary questions")
    windows = keyed("windows.tsv.gz", "early", "test", "window")
    effects = keyed("effects.tsv.gz", "early", "test")
    exact = keyed("opposed.tsv", "early", "test", "window")
    raw = keyed("loci.tsv.gz", "early", "test", "gene")
    changes = []
    stats = Counter()
    width = len(manifest["tests"])
    for v in "12":
        native = count_panel(manifest, "n" + v)
        paired = count_panel(manifest, "m" + v + "34_" + v)
        for j, test in enumerate(manifest["tests"]):
            key = (v, test)
            effect = effects.pop(key)
            verify(effect, primary=int(test in primary))
            parts = {w: [] for w in ORDER}
            for i, g in enumerate(manifest["genes"]):
                offset = CELL.size * (width * i + j)
                a = CELL.unpack_from(native, offset)
                b = CELL.unpack_from(paired, offset)
                check(
                    prod(a[:4]) == sum(a[4:])
                    and prod(b[:4]) == sum(b[4:])
                    and all(x >= y for x, y in zip(a, b, strict=True)),
                    key,
                    g,
                )
                if effect["opposed"] == "1":
                    row = raw.pop((*key, g))
                    for k, t in (("N", a), ("M", b)):
                        check(tuple(int(row[k + "_" + d]) for d in COLUMNS) == t, key, g)
                if not sum(a[4:]):
                    continue
                source = (i, g, a[4:])
                parts["N"].append(source)
                if sum(b[4:]):
                    parts["M"].append((i, g, b[4:]))
                    parts["S"].append(source)
                else:
                    parts["E"].append(source)
            means = {}
            for w, entries in parts.items():
                window = windows.pop((*key, w))
                verify(window, vote=effect[w], primary=int(test in primary))
                means[w], fields = profile(window, entries, True)
                if effect["opposed"] == "1":
                    proof = exact.pop((*key, w))
                    verify(
                        proof,
                        **fields,
                        vote=effect[w],
                        drop_two=window["drop_two"],
                        usable=len(entries),
                    )
                    stats["deletion_pairs"] += enumerate_deletions(entries, proof)
            n, s, m, e = (effect[w] for w in ORDER)
            verify(effect, opposed=int(n != m and n in LABELS[:3] and m in LABELS[:3]))
            if test in primary:
                stats["primary"] += 1
                stats["measured"] += bool(parts["M"])
                stats["N_ne_M"] += n != m
                stats["S_recovers_M"] += n != m and s == m
                stats["S_keeps_N"] += n != m and s == n
                stats["S_only"] += n == m and s != n
                stats["opposed"] += int(effect["opposed"])
            item = {k: effect[k] for k in ("early", "test", "primary", *ORDER)}
            for d in LABELS:
                delta = {
                    pair: means[y][d] - means[x][d] if means[x] and means[y] else None
                    for pair in DELTAS
                    for x, y in [pair]
                }
                check(
                    len(parts["N"]) * means["N"].get(d, 0)
                    == sum(len(parts[w]) * means[w].get(d, 0) for w in "SE"),
                    key,
                    d,
                    "partition",
                )
                if delta["NM"] is not None:
                    check(delta["NM"] == delta["NS"] + delta["SM"], "additivity", key, d)
                for pair, value in delta.items():
                    display = numeric(value) if value is not None else ""
                    item[pair + "_" + d] = display
                    if pair[1] == "M":
                        verify(effect, **{pair[0] + "_" + d: display})
            changes.append(item)
        del native, paired
    check(not any((windows, effects, exact, raw)), "unconsumed entries")
    return changes, stats


def identities():
    """Reconcile original run sets and full G33 arm assignments before any tree calculation."""
    g35 = {r["test"] for r in rows("g35/results/questions.tsv.gz")}
    g36 = {r["test"] for r in rows("g36/results/contexts.tsv.gz")}
    shared = g35 & g36
    check(len(shared) == 1, "shared question")
    test = shared.pop()
    arms = next(r for r in rows("g33/inputs/matrix.tsv.gz") if r["test"] == test)
    pairs = {r["left"]: r for r in rows("kew3_pair/pairs.tsv.gz")}
    original = {k: set(arms[k].split(",")) - {""} for k in "xzy"}
    check(arms["mode"] == "exclude" and not arms["d"], "expected full exterior")
    original["d"] = set(pairs) - set.union(*original.values())
    grass = {r["left"]: r["run"] for r in rows("g35/inputs/materials.tsv.gz") if r["main"] == "1"}
    older = defaultdict(dict)
    for row in rows("older_kew/identity/accepted.tsv.gz"):
        older[row["version"][0]][row["left"]] = row["runs"]
    recorded = keyed("overlap.tsv.gz", "test", "left")
    for arm, tips in original.items():
        for t in tips:
            sample = pairs[t]
            entry = recorded.pop((test, t))
            verify(entry, role=arm, runs=sample["runs"], record=sample["record"])
            for label, source in (("grass", grass), ("k1", older["1"]), ("k2", older["2"])):
                verify(entry, **{label: int(t in source)})
                if t in source:
                    check(source[t] == sample["runs"], t, source[t])
    check(not recorded, "unexpected run")
    fixed = []
    for arm in "xzy":
        (tip,) = original[arm] & grass.keys()
        fixed.append(tip)
    check(
        not original["z"] & grass.keys() & (older["1"].keys() | older["2"].keys()),
        "unexpected early shared Z",
    )
    return test, fixed, original["d"] & grass.keys()


def ancestors(tree, tips):
    """Each bit is one opening parenthesis. A tip inherits its stack of open clades."""
    if tree == ".":
        return {}
    ancestors = {}
    stack = [0]
    next_bit = 1
    check(re.fullmatch("[0-9(),]+;", tree), "non-numeric tree")
    for value in re.findall(r"[()]|[0-9]+", tree):
        if value == "(":
            stack.append(stack[-1] | next_bit)
            next_bit <<= 1
        elif value == ")":
            stack.pop()
        elif value in tips:
            check(value not in ancestors, "nonunique tip")
            ancestors[value] = stack[-1]
    check(len(stack) == 1, "tree brackets")
    return ancestors


def split(paths, x, z, y, d):
    """A resolved split maximizes total shared ancestors in its two induced pairs."""
    a, b, c, e = (paths[k] for k in (x, z, y, d))
    totals = [
        (a & b).bit_count() + (c & e).bit_count(),
        (a & c).bit_count() + (b & e).bit_count(),
        (b & c).bit_count() + (a & e).bit_count(),
    ]
    low, second, high = sorted(totals)
    check(low == second, "tree inconsistent")
    return "U" if high == low else "ABC"[totals.index(high)]


def joint(manifest):
    test, fixed, outside = identities()
    tips = set(fixed) | outside
    panels = ("main", "strict", "reduced")
    modes = ("34", "134", "234", "1234")
    order = {gene: i for i, gene in enumerate(manifest["genes"])}
    grass = defaultdict(dict)
    for r in rows("g35/inputs/trees.tsv.gz"):
        if r["gene"] in order:
            grass[r["panel"]][r["gene"]] = r["tree"]
    genes = set.intersection(*(set(grass[p]) for p in panels))
    check(len(genes) == 307, "shared unsplit loci")
    missing = defaultdict(set)
    for r in rows("g36/inputs/ledger.tsv.gz"):
        if r["missing_file"] == "1":
            missing[r["gene"]].add(r["version"][0])
    table = keyed("shared.tsv.gz", "test", "mode", "gene")
    grades = keyed("profiles.tsv", "test", "mode", "panel")
    series = defaultdict(list)
    bundle = defaultdict(dict)
    measured = Counter()
    quartets = Counter()
    for r in rows("g36/inputs/trees.tsv.gz"):
        g = r["gene"]
        if g not in genes:
            continue
        batch = bundle[g]
        batch[r["version"][0]] = r["tree"]
        if len(batch) < 4:
            continue
        for p in panels:
            batch[p] = grass[p][g]
        paths = {k: ancestors(tree, tips) for k, tree in bundle.pop(g).items()}
        for mode in modes:
            active = (*panels, *mode)
            common = set.intersection(*(set(paths[k]) for k in active))
            ds = sorted(common & outside, key=int)
            words = []
            if common.issuperset(fixed):
                words = ["".join(split(paths[p], *fixed, d) for p in active) for d in ds]
            counts = Counter(words)
            verify(
                table.pop((test, mode, g)),
                **{k: int(t in common) for k, t in zip("xzy", fixed, strict=True)},
                d=len(ds),
                n=len(words),
                exterior=",".join(ds),
                words=",".join(words),
                cells=",".join(f"{k}:{n}" for k, n in sorted(counts.items())),
                missing=",".join(sorted(set(mode) & missing[g])),
            )
            if words:
                measured[mode] += 1
                quartets[mode] += len(words)
                for i, p in enumerate(active):
                    totals = Counter(w[i] for w in words)
                    series[mode, p].append((order[g], g, tuple(totals[k] for k in "ABCU")))
    for mode in modes:
        for k in (*panels, *mode):
            profile(grades.pop((test, mode, k)), series[mode, k])
    check(not any((bundle, table, grades)), "unconsumed GPWG III comparisons")
    return {mode: dict(loci=measured[mode], quartets=quartets[mode]) for mode in modes}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--decomposition", type=Path, help="create a new TSV with all three changes"
    )
    args = parser.parse_args()
    data = (STUDY / "g37/counts/manifest.json").read_bytes()
    check(sha256(data).hexdigest() == MANIFEST, "G37 manifest")
    manifest = json.loads(data)
    changes, stats = audit(manifest)
    joint_counts = joint(manifest)
    if args.decomposition:
        with args.decomposition.open("x", encoding="utf-8", newline="") as target:
            writer = csv.DictWriter(
                target, fieldnames=list(changes[0]), delimiter="\t", lineterminator="\n"
            )
            writer.writeheader()
            writer.writerows(changes)
    print(json.dumps(dict(questions=len(changes), stats=stats, joint=joint_counts), indent=2))


if __name__ == "__main__":
    main()
