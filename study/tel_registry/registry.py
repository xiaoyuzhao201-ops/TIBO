"""Offline membership audit. Read only the released TIBO tables."""

import argparse
import csv
import gzip
import io
import json
import sys
from collections import Counter, defaultdict
from hashlib import sha256
from itertools import combinations
from pathlib import Path

csv.field_size_limit(2_000_000)
HOME = Path(__file__).resolve().parent
sys.path.insert(0, str(HOME))
import anchors

POLICIES = ("previous", "expanded", "scoped")
STUDIES = ("kew4", "nuclear", "chen", "onekp")
MODELS = ["extent", "strict", "conditional", "compatible", "bundled", "guarded", "combined", "joint"]
USED = set()


def check(ok, *message):
    if not ok:
        raise ValueError(message)


def digest(ids):
    return sha256("\0".join(sorted(ids)).encode("ascii")).hexdigest()


def tag(kind, ids):
    return kind + digest(ids)[:20]


def parts(text):
    return text.split(",") if text else []


def rows(root, name):
    path = (root / name).resolve(strict=True)
    check(path.is_relative_to(root), name)
    USED.add(name)
    with (
        gzip.open(path, "rt", encoding="utf8") if path.suffix == ".gz" else path.open(encoding="utf8")
    ) as f:
        reader = csv.DictReader(f, delimiter="\t")
        check(len(set(reader.fieldnames)) == len(reader.fieldnames), name, "headers")
        for r in reader:
            check(None not in r and None not in r.values(), name, "width")
            yield r


def indexed(root, name, key):
    table = {}
    for r in rows(root, name):
        check(r[key] and r[key] not in table, name, r[key])
        table[r[key]] = r
    return table


def reverse(assignment):
    ans = defaultdict(set)
    for i, u in assignment.items():
        ans[u].add(i)
    return ans


def graph(rec, labels):
    # Full overlap degrees must be known before comparing complete sets.
    bins = defaultdict(list)
    for i, keys in labels.items():
        for k in keys:
            bins[k].append(i)
    near = defaultdict(set)
    for peers in bins.values():
        for a, b in combinations(peers, 2):
            s, t = rec[a]["study"], rec[b]["study"]
            if s != t:
                near[a, t].add(b)
                near[b, s].add(a)
    close = {i: {i} for i in rec}
    for (i, _), hits in near.items():
        if len(hits) == 1:
            (j,) = hits
            if near[j, rec[i]["study"]] == {i}:
                close[i].add(j)
    return close


def links(root, rec):
    index = indexed(root, "voucher2/incidence.tsv.gz", "record")
    check(index.keys() == rec.keys() and len(rec) == 30770, "universe")
    for k in ("tip", "sample"):
        check(len({(r["study"], r[k]) for r in index.values()}) == len(rec), "duplicate", k)
    for i, r in index.items():
        check(all(rec[i][k] == r[k] for k in ("study", "sample")), i)

    def key(col):
        return {i: frozenset(parts(r[col])) for i, r in index.items()}

    raw, base = key("literal"), key("expanded")
    scoped = base.copy()
    changes = [r for r in rows(root, "voucher2/changes.tsv") if r["rule"] == "joint"]
    check(len(changes) == len({r["record"] for r in changes}) == 3, "scope")
    for r in changes:
        i = r["record"]
        check(
            base[i] == {r["expanded"]}
            and raw[i] == {r["scoped"]}
            and r["unit_before"] == rec[i]["expanded"],
            i,
        )
        scoped[i] = raw[i]
    direct = graph(rec, raw)
    previous = {i: r["previous"] for i, r in rec.items()}
    previous_groups = reverse(previous)
    naive = {i: frozenset(j for j in direct[i] if raw[i] == raw[j]) for i in rec}
    check(all(v == naive[j] for i, v in naive.items() for j in v), "literal control")
    literal_difference = {
        "units": len(set(naive.values())),
        "changed": sum(v != previous_groups[previous[i]] for i, v in naive.items()),
    }
    result = {"previous": previous_groups}
    for policy, labels, prefix in [("expanded", base, ""), ("scoped", scoped, "g27/")]:
        overlap = graph(rec, labels)
        # In both frozen views every overlap component is a clique. The
        # complete-key group within a clique is already its common refinement.
        for i, group in overlap.items():
            check(all(overlap[j] == group for j in group), "nonclique", i)
        own = {i: tag("tbu", [j for j in near if labels[j] == labels[i]]) for i, near in overlap.items()}
        result[policy] = reverse(own)
        expected = {i: r["expanded"] for i, r in rec.items()}
        if policy == "scoped":
            expected.update({r["record"]: r["unit_after"] for r in changes})
        check(own == expected, policy, "assignment")
        tests = set()
        for i, near in overlap.items():
            if rec[i]["study"] != "kew4":
                continue
            for j in near - {i}:
                peer = rec[j]["study"]
                tests.add((peer, "overlap", index[i]["tip"], index[j]["tip"], index[j]["sample"]))
                if own[i] != own[j]:
                    continue
                tests.add((peer, "same_unit", index[i]["tip"], index[j]["tip"], index[j]["sample"]))
                if (
                    peer == "nuclear"
                    and j in direct[i]
                    and raw[i] == raw[j]
                    and all(x.startswith("r") for x in raw[i])
                ):
                    tests.add((peer, "literal_runs", index[i]["tip"], index[j]["tip"], index[j]["sample"]))
        observed = [
            tuple(r[k] for k in ("peer", "policy", "left", "right", "peer_sample"))
            for r in rows(root, prefix + "g23/inputs/matching.tsv.gz")
        ]
        check(tests == set(observed) and len(tests) == len(observed), policy, "peer registration")
        for i, r in rec.items():
            r[policy] = own[i]
    for policy, units in result.items():
        for u, members in units.items():
            check(
                u == tag("tbu", members) and len({rec[i]["study"] for i in members}) == len(members),
                policy,
                u,
            )
    return result, raw, base, literal_difference


def deltas(rec, units, raw, base):
    moved = {i for i, r in rec.items() if r["previous"] != r["expanded"]}
    by = {}
    for op, a, b in [("join", "expanded", "previous"), ("split", "previous", "expanded")]:
        for key, g in units[a].items():
            if not (g & moved) or len(g) == 1:
                continue
            check(len(g) == 2 and all(len(units[b][rec[i][b]]) == 1 for i in g), op, key)
            x, y = sorted(g, key=lambda i: STUDIES.index(rec[i]["study"]))
            check(
                rec[x]["study"] == "kew4"
                and base[x]
                and base[x] == base[y]
                and rec[x]["scoped"] == rec[y]["scoped"] == key,
                key,
            )
            label = (
                "missing"
                if not raw[x] or not raw[y]
                else "equal"
                if raw[x] == raw[y]
                else "partial"
                if raw[x] & raw[y]
                else "disjoint"
            )
            by[key] = [
                op,
                x,
                y,
                rec[y]["study"],
                label,
                int(all(t.startswith("r") for t in raw[x] | raw[y])),
            ]
    check(len(moved) == 2 * len(by) and {i for r in by.values() for i in r[1:3]} == moved, "delta coverage")
    return by


def witnesses(root, rec, raw, base):
    # Names are read only for this downstream counterexample.
    refs = indexed(root, "voucher2/terminals.tsv", "sample")
    by_name = {(r["study"], r["sample"]): i for i, r in rec.items() if r["study"] in ("kew4", "nuclear")}
    pairs = [
        ("k4-s06578", "s03957"),
        ("k4-s03795", "s13113"),
        ("k4-s03795", "s13341"),
        ("k4-s04369", "s31858"),
        ("k4-s04368", "s31858"),
    ]
    data = []
    for a, b in pairs:
        x, y = by_name["kew4", a], by_name["nuclear", b]
        flags = [refs[a][k] == refs[b][k] for k in ("label", "accession", "biosample")]
        check(
            flags[1] == bool(raw[x] and raw[x] == raw[y])
            and flags[2] == bool(base[x] and base[x] == base[y]),
            a,
            b,
        )
        flags += [rec[x][p] == rec[y][p] for p in POLICIES]
        data.append((x, y, *map(int, flags)))
    return data


def groups(root, rec, units, delta):
    prior = indexed(root, "registry/inputs/clades.tsv.gz", "id")
    extra = indexed(root, "g27/extent/results/extra.tsv.gz", "id")
    source = indexed(root, "g27/extent/results/groups.tsv.gz", "id")
    check(not prior.keys() & extra.keys() and prior.keys() | extra.keys() == source.keys(), "members")
    blocked = {}
    count = Counter()
    anchors = {i for i, r in rec.items() if r["study"] == "kew4"}
    for k, r in source.items():
        raw = prior[k] if k in prior else extra[k]
        seq = [f"tbm{int(x):06d}" for x in parts(raw["records"])]
        g = frozenset(seq)
        check(
            seq == sorted(g)
            and len(g) == int(r["n"])
            and digest(g) == r["records_sha"]
            and k == "tbg" + r["records_sha"][:20],
            k,
        )
        check(
            set(parts(r["history"])) == set(parts(raw.get("views", "")))
            and int(r["anchors"]) == len(g & anchors),
            k,
        )
        r["set"] = g
        for p in POLICIES:
            seen = {rec[i][p] for i in g}
            split = {u for u in seen if not units[p][u] <= g}
            check(
                len(split) == int(r[p + "_cut"])
                and ((not split) == (r["pattern"][POLICIES.index(p)] == "1")),
                k,
                p,
            )
            if split:
                check(p != "previous" and split == blocked.setdefault(k, split), k, p)
            else:
                check(len(seen) == int(r[p + "_n"]) and digest(seen) == r[p + "_sha"], k, p)
        if k in blocked:
            check(r["pattern"] == "100" and all(delta[u][0] == "join" for u in blocked[k]), k)
            count.update(blocked[k])
    cuts = {
        (k, p, u, next(iter(units[p][u] & source[k]["set"])), next(iter(units[p][u] - source[k]["set"])))
        for k, b in blocked.items()
        for u in b
        for p in POLICIES[1:]
    }
    split_rows = [
        tuple(r[f] for f in ("id", "policy", "unit", "inside", "outside"))
        for r in rows(root, "g27/extent/results/splits.tsv.gz")
    ]
    check(len(cuts) == len(split_rows) and cuts == set(split_rows), "cut witnesses")
    return source, blocked, count


def comparisons(root, rec, units, source, blocked):
    # Directly compare original record sets, only for whole target units.
    by_view = defaultdict(set)
    for k, r in source.items():
        for v in parts(r["history"]):
            by_view[v].add(k)
    seen = set()
    total = Counter()
    universe = frozenset(rec)
    root_id = tag("tbg", universe)
    for row in rows(root, "registry/results/comparisons.tsv.gz"):
        p, q, k, m = [row[f] for f in ("from", "to", "group", "model")]
        a, b = p + "_" + m, q + "_" + m
        check({p, q} == set(POLICIES[:2]) and m in MODELS and k in by_view[a] and (a, k) not in seen, a, k)
        seen.add((a, k))
        g = source[k]["set"]
        check(len(g) == int(row["records"]), k)
        if k in blocked:
            status = "split_unit"
            u = row["unit"]
            check(
                p == "previous"
                and len(blocked[k]) == int(row["count"])
                and u in blocked[k]
                and units[q][u] & g == {row["inside"]}
                and units[q][u] - g == {row["outside"]},
                k,
            )
        elif k in by_view[b]:
            status = "exact"
            check(row["mrca"] == k and row["extra_units"] == "0", k)
        else:
            mr = row["mrca"]
            check(mr == root_id or mr in by_view[b], k, mr)
            sup = universe if mr == root_id else source[mr]["set"]
            check(g < sup and len({rec[i][q] for i in sup - g}) == int(row["extra_units"]), k)
            crossing = set()
            for kk in by_view[b]:
                h = source[kk]["set"]
                if h == sup or len(h) >= len(sup) or h.isdisjoint(g):
                    continue
                check(not (g <= h), k, "closer ancestor", kk)
                if not h <= g:
                    crossing.add(kk)
            status = "crossing" if crossing else "compatible"
            if crossing:
                check(row["branch"] in crossing, k, "opponent")
                h = source[row["branch"]]["set"]
                for col, pool in [("intersection", g & h), ("target_only", g - h), ("other_only", h - g)]:
                    check(units[q][row[col]] <= pool, k, col)
        check(row["status"] == status, k, status)
        total[p + "_" + status] += 1
    check(
        len(seen) == sum(len(by_view[p + "_" + m]) for p in POLICIES[:2] for m in MODELS),
        "history coverage",
    )
    return total


def tsv(header, body):
    s = io.StringIO()
    writer = csv.writer(s, delimiter="\t", lineterminator="\n")
    writer.writerow(header)
    writer.writerows(body)
    return s.getvalue().encode("ascii")


def read_text_bytes(name):
    data = name.read_bytes()
    return gzip.decompress(data) if name.suffix == ".gz" else data


def collect(root):
    USED.clear()
    rec = indexed(root, "registry/inputs/records.tsv.gz", "record")
    units, raw, base, literal = links(root, rec)
    delta = deltas(rec, units, raw, base)
    source, blocked, count = groups(root, rec, units, delta)
    stable, metrics = anchors.audit(root, rec, source, (check, rows, indexed, tag, MODELS))
    verdicts = comparisons(root, rec, units, source, blocked)
    controls = witnesses(root, rec, raw, base)
    changes = [[k, *r, count[k]] for k, r in sorted(delta.items())]
    barriers = []
    for k, b in sorted(blocked.items()):
        r = source[k]
        outside = set().union(*(units["expanded"][u] for u in b)) - r["set"]
        foreign = sum(rec[i]["study"] == "kew4" for i in outside)
        check(len(outside) == len(b), k, "single missing partner")
        barriers.append(
            [
                k,
                r["n"],
                r["anchors"],
                len(parts(r["history"])),
                sum(
                    len(parts(r[x]))
                    for x in ("working_old", "working_unique", "strict_old", "strict_unique")
                ),
                len(b),
                foreign,
                ",".join(sorted(b)),
            ]
        )
    report = {
        "records": len(rec),
        "units": {p: len(v) for p, v in units.items()},
        "literal_control": literal,
        "events": dict(Counter(r[0] for r in delta.values())),
        "blocked": {
            "distinct": len(blocked),
            "historical": sum(bool(source[k]["history"]) for k in blocked),
            "unit_links": sum(count.values()),
            "unit_count": len(count),
            "no_anchors": sum(int(source[k]["anchors"]) == 0 for k in blocked),
            "add_anchors": sum(bool(r[-2]) for r in barriers),
            "only_anchors_outside": sum(r[-2] == r[-3] for r in barriers),
            "direct": dict(Counter(f"{delta[u][3]}_{delta[u][4]}_runs{delta[u][5]}" for u in count)),
        },
        "crosswalk": dict(verdicts),
        "anchors": metrics,
    }
    files = []
    for name in sorted(USED):
        body = read_text_bytes(root / name)
        files.append([name, len(body), sha256(body).hexdigest()])
    return {
        "sources.tsv": tsv(["path", "bytes", "sha256"], files),
        "changes.tsv": tsv(
            ["unit", "event", "kew", "peer", "study", "literal", "runs", "blocked"], changes
        ),
        "blocked.tsv": tsv(
            ["group", "records", "anchors", "history", "g26", "cuts", "add_anchors", "units"], barriers
        ),
        "controls.tsv": tsv(
            [
                "kew",
                "peer",
                "same_label",
                "same_accession",
                "same_biosample",
                "previous",
                "expanded",
                "scoped",
            ],
            controls,
        ),
        "stable.tsv.gz": tsv(stable[0], stable[1:]),
        "summary.json": (json.dumps(report, sort_keys=True, indent=2) + "\n").encode(),
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--study", type=Path, default=Path("study"))
    cli.add_argument("--out", type=Path)
    args = cli.parse_args()
    outputs = collect(args.study.resolve(strict=True))
    if args.out:
        args.out.mkdir(parents=True, exist_ok=False)
    for name, data in outputs.items():
        if args.out:
            (args.out / name).write_bytes(gzip.compress(data, mtime=0) if name.endswith(".gz") else data)
        else:
            check(read_text_bytes(HOME / name) == data, name)
    print("Verified", len(USED), "public inputs and", len(outputs), "derived files")
