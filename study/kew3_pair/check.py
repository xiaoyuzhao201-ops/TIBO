"""Kew 3.0 and 4.0: unordered terminal identifiers and whole-run incidence only."""

import argparse
import csv
import gzip
import hashlib
import io
import json
import re
from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path

HERE = Path(__file__).resolve().parent
RUN = r"[DES]RR[0-9]+"
TOKEN = re.compile(r"(?<![a-zA-Z0-9])" + RUN + r"(?![a-zA-Z0-9])")
WHOLE = re.compile(RUN + "(?:_" + RUN + ")*")
TERMINAL = re.compile(rb"(?:\(|,)\s*([^(),:;]+)")


def need(test, explanation):
    if not test:
        raise ValueError(explanation)


def tsv(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8-sig", newline="") as stream:
        yield from csv.DictReader(stream, delimiter="\t")


def check(name, rows, rebuild):
    data = "".join("\t".join(str(x) for x in r) + "\n" for r in rows).encode()
    target = HERE / name
    if name.endswith(".gz"):
        if rebuild:
            with (
                target.open("wb") as f,
                gzip.GzipFile(
                    filename="", fileobj=f, mode="wb", mtime=0, compresslevel=9
                ) as stream,
            ):
                stream.write(data)
        else:
            need(gzip.decompress(target.read_bytes()) == data, name)
    elif rebuild:
        target.write_bytes(data)
    else:
        need(target.read_bytes() == data, name)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def serial(values):
    return ",".join(map(str, sorted(values)))


def identifier_rows(raw):
    rows = list(
        csv.DictReader(io.StringIO(raw.decode("utf-8-sig"), newline=""), delimiter="\t")
    )
    need(
        all(len(r) == 5 and None not in r and r["Sequence_ID"] for r in rows),
        "manifest",
    )
    return [
        (
            r["Sequence_ID"].strip(),
            r["Repository_name"],
            r["Sequence_type"],
            int(r["Sequence_ID"].strip() != r["Sequence_ID"]),
        )
        for r in rows
    ]


def terminal_labels(raw):
    # Fixed unquoted Newick. No branch, neighbour, root or ordering information is used.
    need(
        raw.strip().endswith(b";")
        and raw.count(b";") == 1
        and all(c not in raw for c in (b"[", b"]", b"'", b'"')),
        "unsupported Newick",
    )
    labels = {t.strip().decode() for t in TERMINAL.findall(raw)}
    need(
        len(labels) == raw.count(b",") + 1 and "" not in labels,
        "missing or repeated terminal",
    )
    return labels


def parse_original(folder, v, files, export=None):
    path = folder / "sequence_manifest.txt"
    tree = folder / f"tree/species/treeoflife.{v}.0.tree"
    if not tree.is_file():
        tree = folder / tree.name
    raw = path.read_bytes()
    leaves = tree.read_bytes()
    need(
        digest(raw) == files[v, "manifest"] and digest(leaves) == files[v, "tree"],
        f"Kew {v}.0 version",
    )
    rows = identifier_rows(raw)
    labels = terminal_labels(leaves)
    need(len(rows) == len(labels) == {3: 10709, 4: 20485}[v], "record count")
    ids = defaultdict(list)
    for idx, (x, *_) in enumerate(rows, 1):
        ids[x].append(idx)
    # A match must be unique from label to row and also from row to label.
    matches = defaultdict(list)
    missing = []
    for name in labels:
        candidates = [
            i
            for j, c in enumerate(name)
            if c == "_"
            for i in ids.get(name[j + 1 :], ())
        ]
        if not candidates:
            missing.append(name)
        for i in candidates:
            matches[i].append((name, len(candidates)))
    result = {}
    for i, (x, source, kind, trim) in enumerate(rows, 1):
        if len(matches[i]) == 1 and matches[i][0][1] == 1:
            status = "unique"
        elif not matches[i]:
            status = "missing"
        else:
            status = "ambiguous"
        result[i] = Entry(x, source, kind, trim, status)
    if v == 3:
        need(
            len(missing) == 1
            and missing[0].endswith("_" + "80047" * 8)
            and [r.ident for r in result.values() if r.match != "unique"] == ["80047"],
            "unresolved Kew 3.0",
        )
        print("3.0 unassigned label SHA-256", digest(missing[0].encode()))
    else:
        need(
            not missing
            and [r.ident for r in result.values() if r.match != "unique"]
            == ["GCF_001625215.2"] * 2,
            "ambiguous Kew 4.0",
        )
    if export:
        valid = {matches[i][0][0]: i for i, r in result.items() if r.match == "unique"}
        with export.open("x", encoding="utf-8", newline="") as f:
            print("label", "k3_row", sep="\t", file=f)
            for label in sorted(labels):
                print(label, valid.get(label, ""), sep="\t", file=f)
    return result


@dataclass(frozen=True)
class Entry:
    ident: str
    source: str
    kind: str
    trim: int
    match: str

    @property
    def runs(self):
        # Scan every cell, including mixed cells and compound identifiers.
        return tuple(TOKEN.findall(self.ident))

    @property
    def full(self):
        return bool(
            WHOLE.fullmatch(self.ident)
            and self.source == "INSDC"
            and self.kind == "Read"
        )


def cached():
    ds = {3: {}, 4: {}}
    for r in tsv(HERE / "audit.tsv.gz"):
        v = int(r["release"])
        i = int(r["row"])
        need(i == len(ds[v]) + 1, "one-based row")
        ds[v][i] = Entry(
            r["identifier"],
            r["repository"],
            r["type"],
            int(r["trimmed"]),
            r["terminal"],
        )
    for v, rows in ds.items():
        need(len(rows) == {3: 10709, 4: 20485}[v], "number of rows")
    return ds


class Index:
    def __init__(self, rows):
        self.rows = rows
        self.tokens = defaultdict(list)
        self.by_id = defaultdict(list)
        self.sets = defaultdict(list)
        for i, r in rows.items():
            self.by_id[r.ident].append(i)
            for t in r.runs:
                self.tokens[t].append(i)
            if r.full:
                self.sets[frozenset(r.runs)].append(i)

    def classify(self, idx, other):
        r = self.rows[idx]
        if not r.runs:
            return (
                "nonrun_shared" if r.ident in other.by_id else "nonrun_other"
            ), other.by_id.get(r.ident, [])
        overlap = {j for t in r.runs for j in other.tokens.get(t, [])}
        if not r.full:
            return "mixed_or_unknown", overlap
        same = other.sets.get(frozenset(r.runs), [])
        if not same:
            return ("partial" if overlap else "absent"), overlap
        if len(same) != 1 or len(self.sets[frozenset(r.runs)]) != 1:
            return "set_repeated", overlap
        if any(len(self.tokens[t]) != 1 or len(other.tokens[t]) != 1 for t in r.runs):
            return "token_reused", overlap
        peer = other.rows[same[0]]
        if r.match != "unique" or peer.match != "unique":
            return "terminal_unresolved", overlap
        return ("single" if len(r.runs) == 1 else "bundle"), same


def project_index(root):
    study = root / "study"
    catalog = json.loads(
        gzip.decompress((root / "site/data/catalog.json.gz").read_bytes())
    )["rows"]
    entries = {r[0]: (r[1], r[10]) for r in catalog if r[3] == "kew4"}
    need(len(entries) == 20475, "catalog size")
    records = {
        r["record"]: r["sample"]
        for r in tsv(study / "registry/inputs/records.tsv.gz")
        if r["study"] == "kew4"
    }
    need(records == {k: v[0] for k, v in entries.items()}, "registry ID")
    leafsets = []
    for arm in ["g23", "g27/g23"]:
        file = study / arm / "inputs/scaffold.tsv.gz"
        leafsets.append(
            Counter(
                (r["id"], r["sample"], int(r["left"])) for r in tsv(file) if r["sample"]
            )
        )
    leafsets.append(
        Counter(
            (r["record"], r["sample"], int(r["tip"]))
            for r in tsv(study / "voucher2/incidence.tsv.gz")
            if r["study"] == "kew4"
        )
    )
    x = leafsets[0]
    need(
        x == leafsets[1] == leafsets[2] and sum(x.values()) == len(x) == 20475,
        "G10 left",
    )
    need(
        {n for _, _, n in x} == set(range(1, 20476))
        and {k: s for k, s, _ in x} == records,
        "G10 sample",
    )
    bridge = defaultdict(list)
    for k, s, n in x:
        ident = entries[k][1]
        if ident:
            raw = ident.replace(", ", "_")
            key = tuple(sorted(raw.split("_"))) if WHOLE.fullmatch(raw) else (ident,)
            bridge[key].append((n, s, k))
        else:
            bridge[()].append((n, s, k))
    return bridge


def map4(row, bridge):
    key = tuple(sorted(row.runs)) if row.full else (row.ident,)
    matches = bridge.get(key, [])
    if row.match != "unique":
        return "ambiguous_terminal", None
    if not matches:
        return ("masked" if row.source == "Figshare" else "outside"), None
    if len(matches) > 1:
        return "ambiguous_catalog", None
    return "mapped", matches[0]


def check_legacy(root, rows, bridge):
    data = root / "data/kew4/kew4_samples.tsv.gz"
    samples = list(tsv(data))
    need(len(samples) == 20475, "historical 4.0 size")
    covered = set()
    for r in samples:
        idx = int(r["manifest_row"]) - 1
        item = rows[idx]
        need(item.ident == r["accession"] and idx not in covered, "4.0 manifest row")
        covered.add(idx)
        _, mapped = map4(item, bridge)
        if mapped:
            need(mapped[1] == r["sample"], "4.0 sample lookup")
    need(
        set(rows) - covered
        == {i for i, r in rows.items() if map4(r, bridge)[0] == "outside"},
        "4.0 excluded rows",
    )
    print("Historical sample links OK")


CODES = [
    "single",
    "bundle",
    "partial",
    "absent",
    "set_repeated",
    "token_reused",
    "terminal_unresolved",
    "mixed_or_unknown",
    "nonrun_shared",
    "nonrun_other",
]


def compare(ds, bridge, rebuild):
    idx = {v: Index(rows) for v, rows in ds.items()}
    audit = [
        [
            "release",
            "row",
            "identifier",
            "repository",
            "type",
            "trimmed",
            "terminal",
            "tokens",
            "reused",
            "id_multiple",
            "status",
            "peer_rows",
            "project",
            "left",
        ]
    ]
    pairs = [["k3_row", "k4_row", "left", "sample", "record", "runs"]]
    totals = [["metric", "k3", "k4"]]
    stats = {3: Counter(), 4: Counter()}
    linked = {3: {}, 4: {}}
    for v in (3, 4):
        a, b = idx[v], idx[7 - v]
        count = stats[v]
        count.update(
            {
                "rows": len(a.rows),
                "distinct_tokens": len(a.tokens),
                "shared_tokens": len(a.tokens.keys() & b.tokens.keys()),
                "repeated_tokens": sum(len(h) > 1 for h in a.tokens.values()),
                "all_token_uses": sum(map(len, a.tokens.values())),
            }
        )
        for i, row in a.rows.items():
            state, peers = a.classify(i, b)
            reused = any(len(a.tokens[t]) > 1 for t in row.runs)
            id_multiple = len(a.by_id[row.ident]) > 1
            count[state] += 1
            count["trimmed"] += row.trim
            count["terminal_" + row.match] += 1
            count["multiple_id_rows"] += id_multiple
            count["full_multiple_runs"] += row.full and len(row.runs) > 1
            count["full_single_run"] += row.full and len(row.runs) == 1
            count["no_run_read_rows"] += row.kind == "Read" and not row.runs
            if row.kind == "Read" and not row.runs:
                count["read_without_run_" + row.source] += 1
            if state == "partial" and v == 4:
                count["partial_4_size_" + str(len(row.runs))] += 1
            if state == "nonrun_shared":
                count["nonrun_shared_" + row.kind] += 1
            joined, left = "", ""
            if v == 4:
                joined, link = map4(row, bridge)
                count["catalog_" + joined] += 1
                if link:
                    left = link[0]
            if state in {"single", "bundle"}:
                other = next(iter(peers))
                linked[v][i] = other
                if v == 3:
                    joined, link = map4(b.rows[other], bridge)
                    need(joined == "mapped", "eligible pair has no unique G10 ID")
                    left, sample, record = link
                    pairs.append([i, other, left, sample, record, serial(row.runs)])
            audit.append(
                [
                    v,
                    i,
                    row.ident,
                    row.source,
                    row.kind,
                    row.trim,
                    row.match,
                    len(row.runs),
                    int(reused),
                    int(id_multiple),
                    state,
                    serial(peers),
                    joined,
                    left,
                ]
            )
    need(
        linked[3] == {q: p for p, q in linked[4].items()}
        and len(linked[4]) == len(linked[3]),
        "symmetric pairs",
    )
    for col in range(6):
        need(len({r[col] for r in pairs[1:]}) == len(pairs) - 1, "duplicate pair key")
    need(len(pairs) == 7240, "number of pairs")
    for v in (3, 4):
        need(sum(stats[v][k] for k in CODES) == len(ds[v]), "status coverage")
        need(
            stats[v]["shared_tokens"] == 7961 and stats[v]["partial"] == 722,
            "shared incidence",
        )
    need(stats[4]["catalog_masked"] == len(bridge[()]) == 39, "blank catalog keys")
    need(
        stats[4]["catalog_mapped"] == 20434 and stats[4]["catalog_outside"] == 10,
        "G10 join",
    )
    metrics = ["rows"] + CODES
    for k in metrics + sorted((stats[3].keys() | stats[4].keys()) - set(metrics)):
        totals.append(
            [
                k,
                stats[3][k] if not k.startswith(("catalog_", "partial_4_")) else "",
                stats[4][k],
            ]
        )
    for name, table in [
        ("pairs.tsv.gz", pairs),
        ("audit.tsv.gz", audit),
        ("counts.tsv", totals),
    ]:
        check(name, table, rebuild)
    print("Unique whole-run pairs:", len(pairs) - 1, "all mapped to G10")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path("."))
    parser.add_argument("--kew3", type=Path)
    parser.add_argument("--kew4", type=Path)
    parser.add_argument("--local", action="store_true")
    parser.add_argument("--rebuild", action="store_true")
    parser.add_argument(
        "--labels",
        type=Path,
        help="New local TSV for unordered Kew 3.0 terminal labels",
    )
    args = parser.parse_args()
    need(bool(args.kew3) == bool(args.kew4), "specify both Kew directories")
    if args.kew3:
        files = {
            (int(r["release"]), r["type"]): r["sha256"]
            for r in tsv(HERE / "sources.tsv")
        }
        ds = {
            3: parse_original(args.kew3, 3, files, args.labels),
            4: parse_original(args.kew4, 4, files),
        }
    else:
        need(not args.rebuild and not args.labels, "originals required")
        ds = cached()
    bridge = project_index(args.root)
    if args.local:
        check_legacy(args.root, ds[4], bridge)
    compare(ds, bridge, args.rebuild)


if __name__ == "__main__":
    main()
