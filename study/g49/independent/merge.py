"""Independently combine G47 and G49 individual changes by material identity."""

from collections import Counter, defaultdict
from itertools import groupby
from operator import itemgetter

from study.g40.constraints.history import LAYERS, check, read, verified
from study.g41.constraints.audit import PANELS
from tibo.conflict_choices_sources import ORIGINAL, panels

FIELDS = ("split_in", "split_out", "all_in", "all_out")


def direction(q, v, s, t):
    if v not in ("B", "C"):
        return 0
    return (1 if q == "I" else 2) * (5 if v == s == t else 4)


def order(study):
    verified(study / "g40/counts", "markers.tsv.gz")
    labels = {p: [] for p in ORIGINAL}
    for r in read(study / "g40/counts/markers.tsv.gz"):
        v = labels[r["panel"]]
        check(len(v) == int(r["position"]), "locus sequence")
        v.append(r["locus"])
    return labels


def points(labels):
    return [
        ("g40", -1, ""),
        *((p, i, g) for p, markers in labels.items() for i, g in enumerate(markers)),
    ]


def selected(old, new):
    """Each bit remains true iff at least one named material still supplies it."""
    return {i for i, members in old.items() if members ^ new.get(i, set())} | {
        i for i, v in new.items() if i not in old and v
    }


def votes(row):
    n, a, b = (int(row[k]) for k in ("n", "n0", "n1"))
    v, x, y = (row[k] for k in ("vote", "half0", "half1"))
    check(
        a + b == n
        and a >= 0
        and b >= 0
        and all(
            (t == 0) == (word == "missing") and (t == 1) == (word == "single")
            for t, word in ((n, v), (a, x), (b, y))
        ),
        "individual coverage",
    )
    return n, a, b, v, x, y, direction(row["question"], v, x, y)


def build(panel, base, changes, genes, units, expected):
    originals = {}
    at = defaultdict(lambda: defaultdict(set))
    before = defaultdict(int)
    for r in base:
        k, x, q = r["node"], r["unit"], r["question"]
        check(
            q in ("I", "O") and (k, x, q) not in originals,
            "duplicate individual profile",
        )
        pair = k, units[x]
        ref = votes(r)
        originals[k, x, q] = (r["record"], r["tip"], ref)
        bits = ref[-1]
        before[pair] |= bits
        for flag in (1, 2, 4, 8):
            if bits & flag:
                at[pair][flag].add(x)
    deltas = defaultdict(dict)
    changed = Counter()
    previous = -1
    for pos, rows in groupby(changes, lambda r: int(r["position"])):
        check(previous < pos < len(genes), "non-sequential perturbation")
        previous = pos
        toggles = defaultdict(lambda: defaultdict(set))
        seen = set()
        for r in rows:
            key = r["node"], r["unit"], r["question"]
            check(
                key not in seen and r["locus"] == genes[pos],
                "wrong individual or locus",
            )
            seen.add(key)
            changed[pos, r["question"]] += 1
            raw, tip, a = originals[key]
            b = votes(r)
            check(
                raw == r["record"]
                and tip == r["tip"]
                and a[0] - 1 == b[0]
                and a[1 + pos % 2] - 1 == b[1 + pos % 2]
                and a[2 - pos % 2] == b[2 - pos % 2]
                and a[3:6] != b[3:6],
                "deletion changed identity or wrong half",
            )
            k, x, q = key
            for flag in (1, 2, 4, 8):
                if (a[6] ^ b[6]) & flag:
                    toggles[k, units[x]][flag].add(x)
        for pair, flips in toggles.items():
            new = sum(selected(at[pair], flips))
            if new != before[pair]:
                deltas[pos][pair] = new
    check(changed == expected, ("missing individual changes", panel))
    print(
        panel,
        len(originals),
        changed.total(),
        sum(map(len, deltas.values())),
        "profiles, changes, component deltas",
        flush=True,
    )
    return dict(before), dict(deltas)


def collect(study, units, labels):
    found = {}
    for a, b in (("g40", "g47"), ("g41", "g49")):
        where = study / a / "scores"
        changed = study / b / "scores"
        verified(where, "profiles.tsv.gz")
        verified(changed, "changes.tsv.gz")
        original = groupby(read(where / "profiles.tsv.gz"), itemgetter("panel"))
        events = groupby(read(changed / "changes.tsv.gz"), itemgetter("panel"))
        counters = study / b / "counts"
        verified(counters, "markers.tsv.gz")
        expected = defaultdict(Counter)
        for r in read(counters / "markers.tsv.gz"):
            p, pos = r["panel"], int(r["position"])
            genes = labels[p.split("-")[0] + "-loci"]
            check(0 <= pos < len(genes) and genes[pos] == r["locus"], "bad marker")
            for q in ("O", "I"):
                check((pos, q) not in expected[p], "duplicate counter")
                expected[p][pos, q] = int(r["changed_" + q])
        for name, rows in original:
            check(name not in found and name in expected, "unexpected study")
            required = expected.pop(name)
            if required.total():
                name2, changes = next(events)
                check(name == name2, "marker alignment")
            else:
                changes = ()
            genes = labels[name.split("-")[0] + "-loci"]
            check(len(required) == 2 * len(genes), "missing counter")
            found[name] = build(name, rows, changes, genes, units, required)
        check(not expected and next(events, None) is None, "unused profile changes")
    check(set(found) == set(ORIGINAL) | set(PANELS[1:]), "missing study")
    return found


def original(study, panel):
    path = study / ("g40" if panel == "g40" else "g41") / "scores"
    file = "blocks.tsv.gz" if panel == "g40" else panel + ".blocks.tsv.gz"
    verified(path, file)
    rows = {layer: {} for layer in LAYERS}
    for r in read(path / file):
        target = rows[r["layer"]]
        pair = r["node"], r["block"]
        check(pair not in target, "duplicate block")
        target[pair] = sum(int(r[f]) << i for i, f in enumerate(FIELDS))
    return rows


def merged(study, panel, pieces, labels):
    origin = original(study, panel)
    active = panels(panel)
    combined = {}
    for layer in LAYERS:
        for pair, valid in origin[layer].items():
            if pair not in combined:
                value = 0
                for q in active:
                    value |= pieces[q][0].get(pair, 0)
                combined[pair] = value
            check(
                combined[pair] == valid, ("zero-removal mismatch", panel, layer, pair)
            )
    for source in active:
        check(pieces[source][0].keys() <= combined.keys(), "unrepresented profile")
    events = {layer: defaultdict(list) for layer in LAYERS}
    rows = []
    for source, q in zip(ORIGINAL, active):
        others = [pieces[p][0] for p in active if p != q]
        for index, locus in enumerate(labels[source]):
            changes = pieces[q][1].get(index, {})
            for pair, bits in sorted(changes.items()):
                old = combined[pair]
                new = bits | others[0].get(pair, 0) | others[1].get(pair, 0)
                if new == old:
                    continue
                for layer in LAYERS:
                    if pair in origin[layer]:
                        point = source, index, locus
                        rows.append((panel, *point, layer, *pair, old, new))
                        for i, act in ((1, "in"), (2, "out")):
                            if (old ^ new) & i:
                                events[layer][point].append((*pair, act))
    return origin, events, rows


def verify(rows, study):
    for name in ("g47", "g49"):
        folder = study / name / "scores"
        verified(folder, "blocks.tsv.gz")
        expected = Counter(tuple(r.values()) for r in read(folder / "blocks.tsv.gz"))
        actual = Counter(
            tuple(map(str, row if name == "g49" else row[1:]))
            for row in rows
            if name == "g49" or row[0] == "g40"
        )
        check(
            expected == actual,
            ("individual-to-block mismatch", name, len(expected), len(actual)),
        )
        print(name, len(actual), "identical block changes", flush=True)
