"""Trace every G40 conflict back to all its direct material and panel profiles."""

import argparse
import gzip
import json
from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from struct import Struct

from .audit import baseline
from .history import HERE, LAYERS, Universe, check, read, verified
from .storage import Tables, destination

STUDIES = {"z24-loci": "nuclear", "onekp-loci": "onekp", "chen-loci": "chen"}
CELL = Struct("<4H4Q")


def decide(cells):
    if len(cells) < 2:
        return "single" if cells else "missing"
    for j in range(3):
        shares = [Fraction(x[j], sum(x)) for x in cells]
        total = sum(shares)
        if all(2 * (total - value) > len(cells) - 1 for value in shares):
            return "ABC"[j]
    return "mixed"


def verify_cells(directory, markers, wanted, ledger):
    """Check compressed group/arm blocks, then enumerate leave-one-out fractions."""
    meta = json.loads((directory / "manifest.json").read_bytes())
    checks = Counter()
    for panel in STUDIES:
        check(meta["panels"][panel]["loci"] == markers[panel], ("locus order", panel))
        with (directory / f"{panel}.bin.gz").open("rb") as file:
            for row in read(directory / f"{panel}.tsv"):
                key = row["node"], panel, row["question"]
                if key not in wanted:
                    continue
                width, n, digest = ledger[key]
                file.seek(int(row["offset"]))
                data = gzip.decompress(file.read(int(row["bytes"])))
                check(
                    len(data) == width * n * CELL.size
                    and sha256(data).hexdigest() == digest,
                    ("integer block", key),
                )
                for j, expected in wanted.pop(key).items():
                    keep = []
                    for i in range(n):
                        x, z, y, d, *counts = CELL.unpack_from(
                            data, (i * width + j) * CELL.size
                        )
                        check(
                            sum(counts) == x * y * z * d
                            and (x if key[-1] == "O" else y) <= 1,
                            ("denominator", key, i, j),
                        )
                        if sum(counts):
                            keep.append((i, counts))
                    actual = []
                    for half in (None, 0, 1):
                        vals = [
                            counts
                            for i, counts in keep
                            if half is None or i % 2 == half
                        ]
                        actual.extend((len(vals), decide(vals)))
                    check(tuple(actual) == expected, ("profile", key, j))
                    checks["profiles"] += 1
                    checks["covered"] += len(keep)
                    checks["cells"] += n
    check(not wanted, "missing source cells")
    print("Recounted", dict(checks), flush=True)


def conflicts(path):
    pairs = []
    wanted = set()
    for r in read(path / "meeting.tsv.gz"):
        p = r["layer"], r["policy"]
        a = r["node"], r["block"], r["action"]
        b = r["other_node"], r["other_block"], r["other_action"]
        check(
            a < b and a[1] == b[1] == r["meeting_block"],
            ("different-block explanation required", r),
        )
        pairs.append((*p, a, b, r["cause"], r["meeting_node"]))
        wanted.update(((*p, *a), (*p, *b)))
    return pairs, wanted


def collect(study, models, u, requested, directory):
    scores = study / "g40/scores"
    counts = study / "g40/counts"
    verified(scores, "blocks.tsv.gz", "profiles.tsv.gz")
    verified(counts, "markers.tsv.gz", "ledger.tsv.gz")
    markers = defaultdict(list)
    for r in read(counts / "markers.tsv.gz"):
        names = markers[r["panel"]]
        check(int(r["position"]) == len(names), "marker order")
        names.append(r["locus"])
    ledger = {
        (r["node"], r["panel"], r["question"]): (
            int(r["units"]),
            int(r["loci"]),
            r["sha256"],
        )
        for r in read(counts / "ledger.tsv.gz")
    }
    sources = {r["record"]: r for r in read(study / "voucher2/incidence.tsv.gz")}
    which = {x: b for b, v in u.blocks.items() for x in v}
    registered = {s: {} for s in STUDIES.values()}
    for x in which:
        for raw in u.records[x]:
            s = sources[raw]["study"]
            check(x not in registered[s], ("multivalent unit", x))
            registered[s][x] = raw
    expected = defaultdict(set)
    for layer, (whole, _) in models.items():
        for k, b in whole.frame.variables():
            expected[k].update(u.blocks[b])
    positions = {}
    for (node, panel, q), (width, n, _) in ledger.items():
        ids = tuple(sorted(expected[node] & registered[STUDIES[panel]].keys()))
        check(
            n == len(markers[panel]) and len(ids) == width and q in ("O", "I"),
            ("profile dimensions", node, panel),
        )
        check(positions.setdefault((node, panel), ids) == ids, "arms differ")
    check(
        len(ledger) == 6 * len(expected) and len(positions) == 3 * len(expected),
        "panel coverage",
    )
    seen = Counter()
    origins = defaultdict(list)
    votes = defaultdict(set)
    wanted = defaultdict(dict)
    for r in read(scores / "profiles.tsv.gz"):
        node, panel, q, x, raw = (
            r[k] for k in ("node", "panel", "question", "unit", "record")
        )
        key = node, panel, q
        j = seen[key]
        seen[key] += 1
        width, n, digest = ledger[key]
        check(
            positions[node, panel][j] == x
            and registered[STUDIES[panel]][x] == raw
            and sources[raw]["tip"] == r["tip"],
            ("material mismatch", r),
        )
        total, v, n0, h0, n1, h1 = (
            int(r["n"]),
            r["vote"],
            int(r["n0"]),
            r["half0"],
            int(r["n1"]),
            r["half1"],
        )
        check(
            total == n0 + n1 and 0 <= n0 <= (n + 1) // 2 and 0 <= n1 <= n // 2,
            ("coverage", r),
        )
        for size, value in ((total, v), (n0, h0), (n1, h1)):
            check(
                value
                in (
                    {"missing"}
                    if not size
                    else {"single"}
                    if size == 1
                    else {"A", "B", "C", "mixed"}
                ),
                ("score", r),
            )
        if v not in {"B", "C"}:
            continue
        action = "in" if q == "I" else "out"
        b = which[x]
        for scope in ("all", "split") if h0 == h1 == v else ("all",):
            votes[node, b].add(scope + "_" + action)
            for layer in LAYERS:
                loc = layer, scope, node, b, action
                if loc not in requested:
                    continue
                grade = (total, v, n0, h0, n1, h1)
                origins[loc].append(
                    (
                        panel,
                        q,
                        x,
                        raw,
                        sources[raw]["sample"],
                        r["tip"],
                        *grade,
                        j,
                        width,
                        n,
                        digest,
                    )
                )
                wanted[key][j] = grade
    check(all(seen[k] == w for k, (w, _, _) in ledger.items()), "missing grades")
    check(origins.keys() == requested, "missing conflict origin")
    used = set()
    for row in read(scores / "blocks.tsv.gz"):
        layer, node, b = row["layer"], row["node"], row["block"]
        check(
            b in models[layer][0].frame.choices[node] and (layer, node, b) not in used,
            "block identity",
        )
        used.add((layer, node, b))
        for name in ("split_in", "split_out", "all_in", "all_out"):
            check(
                row[name] == str(int(name in votes[node, b])),
                ("block rule", layer, node, b, name),
            )
    check(
        len(used)
        == sum(sum(map(len, m.frame.choices.values())) for m, _ in models.values()),
        "block coverage",
    )
    if directory:
        verify_cells(directory, markers, wanted, ledger)
    return origins


def run(study, output, directory):
    destination(output)
    files = Tables(HERE / "origins", output)
    u = Universe(study)
    models = {layer: baseline(u, layer) for layer in LAYERS}
    pairs, wanted = conflicts(study / "g40/constraints/results")
    origins = collect(study, models, u, wanted, directory)
    sources = [
        (*loc, *r) for loc, rows in sorted(origins.items()) for r in sorted(rows)
    ]
    files.table(
        "sources.tsv.gz",
        "layer policy node block action panel question unit record sample tip n vote n0 half0 n1 half1 column width loci sha256",
        sources,
    )
    output_rows = []
    for layer, scope, a, b, cause, meet in pairs:
        frame = models[layer][0].frame

        def ancestry(x, meet=meet, a=a, b=b, frame=frame):
            out = []
            while x and x != meet:
                check(a[1] in frame.choices[x], ("path left optional range", x))
                out.append(x)
                x = frame.parent[x]
            check((x or "") == meet, ("unreachable ancestor", a, b))
            return out

        x, y = ancestry(a[0]), ancestry(b[0])
        if cause == "siblings":
            check(
                a[2] == b[2] == "in" and x and y and x[-1] != y[-1],
                ("sibling mismatch", a, b),
            )
            kind = "disjoint_in"
        else:
            check(
                cause == "exclude"
                and {a[2], b[2]} == {"in", "out"}
                and (a if a[2] == "out" else b)[0] == meet,
                ("direction", a, b),
            )
            kind = "local" if a[0] == b[0] else "ancestor_out"
        first = origins[layer, scope, *a]
        second = origins[layer, scope, *b]
        same = [len({r[j] for r in first} & {r[j] for r in second}) for j in (2, 3)]
        output_rows.append(
            (
                layer,
                scope,
                kind,
                *a,
                *b,
                meet,
                ",".join(x),
                ",".join(y),
                len(first),
                len(second),
                *same,
            )
        )
    files.table(
        "pairs.tsv.gz",
        "layer policy kind node block action other_node other_block other_action meeting path other_path sources other_sources shared_units shared_records",
        output_rows,
    )
    summary = []
    for layer in LAYERS:
        for scope in ("split", "all"):
            rows = [r for r in output_rows if r[:2] == (layer, scope)]
            direct = [r for r in sources if r[:2] == (layer, scope)]
            counts = Counter(r[2] for r in rows)
            summary.append(
                (
                    layer,
                    scope,
                    len(rows),
                    counts["local"],
                    counts["ancestor_out"],
                    counts["disjoint_in"],
                    len({r[:5] for r in direct}),
                    len({r[3] for r in direct}),
                    len(direct),
                    len({r[7] for r in direct}),
                    len({r[8] for r in direct}),
                    sum(bool(r[-2]) for r in rows),
                    sum(bool(r[-1]) for r in rows),
                )
            )
    files.table(
        "summary.tsv",
        "layer policy pairs local ancestor_out disjoint_in requests blocks profiles units records pairs_sharing_unit pairs_sharing_record",
        summary,
    )
    files.table("manifest.tsv", "file rows sha256", files.manifest.copy())


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--study", type=Path, default=HERE.parents[1])
    p.add_argument("--out", type=Path)
    p.add_argument("--cells", type=Path)
    args = p.parse_args()
    run(args.study, args.out, args.cells)
