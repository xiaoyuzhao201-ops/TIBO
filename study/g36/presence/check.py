"""Check historical Kew terminal identity and unrooted four-region coverage.
No topology is reconstructed. Only an unordered multiset of terminal strings is used.
"""

import argparse
import csv
import gzip
import io
import re
from collections import Counter, defaultdict
from hashlib import sha256
from itertools import permutations
from math import prod
from pathlib import Path

RUN = re.compile(r"(?<![A-Za-z0-9])[ESD]RR[0-9]+(?![A-Za-z0-9])")
ANY = re.compile(r"[ESD]RR[0-9]+")
LEAF = re.compile(r"[(,]\s*([^():,;]+)")
HASH3 = "1a207b6d7f31dc7cc1f45d74517997fe1373c43f1b06f6a0943167e75fdf0f59"
HASH4 = "0424675cd244a020f8c5c0662f35b05aa1c905875db2d11fb57c78334f5fb706"
VERSIONS = ("1.1", "2.1")
BANDS = ("134", "234", "1234")
REASONS = (
    "nonrun",
    "affix",
    "multi",
    "registry_absent",
    "registry_reused",
    "tree_reused",
    "summary_absent",
    "summary_mismatch",
    "not_paired",
)
HERE = Path(__file__).resolve().parent


def need(ok, why):
    if not ok:
        raise ValueError(why)


def sha(data):
    return sha256(data).hexdigest()


def read(path):
    if path.suffix == ".gz":
        with gzip.open(path, "rb") as stream:
            return stream.read()
    return path.read_bytes()


def records(path):
    return list(
        csv.DictReader(io.StringIO(read(path).decode("utf-8-sig")), delimiter="\t")
    )


def listing(values):
    return ",".join(map(str, sorted(values)))


def decode(values):
    return {int(x) for x in values.split(",") if x}


def report(path, header, rows, write):
    text = io.StringIO()
    w = csv.writer(text, delimiter="\t", lineterminator="\n")
    w.writerow(header.split())
    w.writerows(rows)
    data = text.getvalue().encode()
    if write:
        if path.suffix == ".gz":
            with (
                path.open("wb") as f,
                gzip.GzipFile(filename="", fileobj=f, mode="wb", mtime=0) as z,
            ):
                z.write(data)
        else:
            path.write_bytes(data)
    else:
        need(data == read(path), path)


def tips(text):
    # Discard all internal labels. Multiplicity, including identical labels, matters.
    need(
        text.count(";") == 1 and not any(ch in text for ch in "'[]\""),
        "unsupported label encoding",
    )
    items = Counter(x.strip() for x in LEAF.findall(text))
    need(sum(items.values()) == 1 + text.count(",") and "" not in items, "tip count")
    return items


def mask(items):
    # Bit zero is unused. Bit i is the original G10 decimal left identifier i.
    v = 0
    for i in items:
        v |= 1 << i
    return v


def inventory(old, v, accepted, roster):
    source = records(old / f"k{v}-sequence_manifest.txt")
    occupied = Counter(k for row in source for k in RUN.findall(row["Sequence_ID"]))
    direct = {}
    for n, r in enumerate(source, 1):
        code = r["Sequence_ID"].strip()
        if (
            (r["Repository_name"], r["Sequence_type"]) == ("INSDC", "Read")
            and ANY.fullmatch(code)
            and occupied[code] == 1
        ):
            direct[code] = n
    trees = tips((old / f"k{v}.tree").read_text(encoding="utf-8-sig"))
    total = Counter()
    for k, n in trees.items():
        for t in RUN.findall(k):
            total[t] += n
    unique = {}
    for label, count in trees.items():
        run = label.rpartition("_")[2]
        if (
            run in direct
            and count == 1
            and total[run] == 1
            and RUN.findall(label) == [run]
            and label.endswith("_" + run)
        ):
            unique[run] = label
    approv = {}
    for r in accepted:
        if r["version"] != v:
            continue
        code = r["runs"]
        ident = int(r["left"])
        need(
            code in unique
            and direct[code] == int(r["row"])
            and sha(unique[code].encode()) == r["leaf_sha256"],
            (v, code, "registration"),
        )
        need(
            ident in roster and roster[ident]["runs"] == code and code not in approv,
            (v, code, "G10 pair"),
        )
        approv[code] = ident
    need(len(approv) == len(set(approv.values())) == (1565 if v == "1.1" else 6099), v)
    expected = {r["runs"]: i for i, r in roster.items() if r["runs"] in unique}
    need(approv == expected, "reconstructed manifest differs")
    return occupied, direct, unique, approv, trees


def old_panels(args, roster, out):
    old_hashes = {
        r["file"]: r["sha256"] for r in records(args.root / "study/hold34/sources.tsv")
    }
    for v in VERSIONS:
        for name in (f"k{v}.tree", f"k{v}-sequence_manifest.txt"):
            need(sha(read(args.old / name)) == old_hashes[name], name)
    acc = records(args.accepted)
    files = records(args.manifest)
    entries = {(r["release"], r["gene"]): r for r in files}
    need(len(entries) == len(files) == 698 and len(acc) == 7664, "archive")
    panels = {}
    grouping = defaultdict(list)
    changes = defaultdict(list)
    empty = []
    extras = []
    trees = []
    summary = []
    absent = []
    for v in VERSIONS:
        usage, direct, full, accepted, reference = inventory(args.old, v, acc, roster)
        names = sorted(g for version, g in entries if version == v)
        need(len(names) == (347 if v == "1.1" else 351), "locus count")
        reasons = Counter()
        seen = Counter()
        observed = Counter()
        kept_full = set()
        cache = {}
        for gene in names:
            meta = entries[v, gene]
            f = args.early / f"{v}-{gene}.tree"
            data = f.read_bytes()
            need(len(data) == int(meta["bytes"]) and sha(data) == meta["sha256"], f)
            tips_here = tips(data.decode("utf-8-sig"))
            collisions = Counter()
            for label, n in tips_here.items():
                if label not in cache:
                    key = label.rpartition("_")[2]
                    tokens = RUN.findall(label)
                    exact = (
                        len(tokens) == 1
                        and key == tokens[0]
                        and label.endswith("_" + key)
                        and ANY.findall(label) == tokens
                    )
                    cache[label] = (tokens, key, exact, sha(label.encode()))
                for t in cache[label][0]:
                    collisions[t] += n
            counts = Counter()
            retained = set()
            for label, n in tips_here.items():
                tokens, code, exact, hashed = cache[label]
                if not tokens:
                    reason = "affix" if ANY.search(label) else "nonrun"
                elif len(tokens) > 1:
                    reason = "multi"
                elif not exact:
                    reason = "affix"
                elif code not in usage:
                    reason = "registry_absent"
                elif usage[code] != 1:
                    reason = "registry_reused"
                elif collisions[code] != 1:
                    reason = "tree_reused"
                elif code not in full:
                    reason = "summary_absent" if code in direct else "summary_mismatch"
                else:
                    if full[code] != label:
                        counts["rename_any"] += n
                        counts["rename_pair"] += n * int(code in accepted)
                        changes[
                            v,
                            code,
                            accepted.get(code, "-"),
                            sha(full[code].encode()),
                            hashed,
                        ].append(int(gene))
                    if code in accepted:
                        retained.add(accepted[code])
                        reason = "kept"
                    else:
                        reason = "not_paired"
                counts[reason] += n
                if reason != "kept":
                    grouping[v, reason, ",".join(tokens) or "-", hashed, n].append(
                        int(gene)
                    )
            for run in collisions.keys() & accepted.keys():
                observed[run] += 1
            need(
                len(retained) == counts["kept"]
                and sum(counts[k] for k in REASONS) + len(retained)
                == sum(tips_here.values()),
                str(f),
            )
            if not retained:
                # Explain a real tree with an empty projection using registration types.
                kinds = {
                    r["Sequence_ID"].strip(): r["Sequence_type"]
                    for r in records(args.old / f"k{v}-sequence_manifest.txt")
                }
                freq = Counter()
                for label, n in tips_here.items():
                    options = [
                        kinds[label[i + 1 :]]
                        for i, c in enumerate(label)
                        if c == "_" and label[i + 1 :] in kinds
                    ]
                    need(len(options) == 1, (v, gene, "unresolved non-run label"))
                    freq[options[0]] += n
                empty.extend((v, gene, kind, num) for kind, num in sorted(freq.items()))
            kept_full.update(retained)
            seen.update(retained)
            reasons.update(counts)
            panels[v, gene] = mask(retained)
            trees.append(
                [
                    v,
                    gene,
                    sum(tips_here.values()),
                    len(retained),
                    sha(listing(retained).encode()),
                    counts["rename_any"],
                    counts["rename_pair"],
                    *[counts[k] for k in REASONS],
                ]
            )
        for code, i in sorted(accepted.items(), key=lambda x: x[1]):
            absent.append(
                [
                    v,
                    i,
                    code,
                    seen[i],
                    len(names) - observed[code],
                    observed[code] - seen[i],
                ]
            )
        summary.append(
            [
                v,
                len(names),
                len(accepted),
                len(kept_full),
                reasons["kept"],
                reasons["rename_any"],
                reasons["rename_pair"],
                *[reasons[k] for k in REASONS],
            ]
        )
        # Compare spelling only after all eligibility decisions are complete.
        # Never use a putative stem to attach a run or rescue a leaf.
        stems = defaultdict(list)
        for label in reference:
            base, delim, code = label.rpartition("_")
            if delim:
                stems[base].append(code)
        for label in sorted(cache.keys() - reference.keys()):
            tokens, _, _, hashed = cache[label]
            need(
                not tokens
                and (
                    label.isdigit()
                    or label
                    in (
                        "Asterales_Rousseaceae_Roussea_simplex",
                        "Brassicales_Tiganophytaceae_Tiganophyton_karense",
                    )
                ),
                (v, "unrecognized label change"),
            )
            markers = grouping[v, "nonrun", "-", hashed, 1]
            need(markers, "exception not accounted for")
            extras.append(
                [
                    v,
                    label,
                    ",".join(sorted(stems.get(label, []))) or "-",
                    len(markers),
                    hashed,
                ]
            )
        print("early", summary[-1], flush=True)
    out("unmatched.tsv", "version label same_prefix_suffix loci label_sha256", extras)
    out("empty.tsv", "version gene kind labels", empty)
    heads = " ".join(REASONS)
    out(
        "trees.tsv.gz",
        "version gene tips kept left_sha256 rename_any rename_pair " + heads,
        trees,
    )
    out(
        "summary.tsv",
        "version loci eligible seen kept rename_any rename_pair " + heads,
        summary,
    )
    out(
        "refused.tsv.gz",
        "version reason runs label_sha256 copies loci genes",
        [[*k, len(v), listing(v)] for k, v in sorted(grouping.items())],
    )
    out(
        "renamed.tsv.gz",
        "version run left summary_sha256 label_sha256 loci genes",
        [[*k, len(v), listing(v)] for k, v in sorted(changes.items())],
    )
    out("absence.tsv.gz", "version left run kept missing rejected", absent)
    return panels


def modern_panels(args, roster):
    data = {}
    for version, src, expected in [
        ("3.0", args.root / "study/kew3/numeric/topologies.tsv.gz", HASH3),
        ("4.0", args.trees / "loci/topologies.tsv.gz", HASH4),
    ]:
        need(sha(read(src)) == expected, src)
        mapping = {
            int(row["k3_row"]) if version == "3.0" else i: i
            for i, row in roster.items()
        }
        panel = {}
        for row in records(src):
            gene = row["locus"]
            if gene == "species":
                continue
            occurrences = tips(row["tree"])
            need(gene not in panel and all(n == 1 for n in occurrences.values()), gene)
            keys = {int(t) for t in occurrences}
            panel[gene] = mask(mapping[k] for k in keys & mapping.keys())
        need(len(panel) == 353, "modern markers")
        data[version] = panel
    need(data["3.0"].keys() == data["4.0"].keys(), "marker sets")
    return {g: b & data["4.0"][g] for g, b in data["3.0"].items()}


def areas(study, roster):
    rows = records(study / "g34/inputs/matched.tsv.gz")
    counts = {
        (r["test"], r["gene"]): tuple(int(r[k]) for k in ("x", "z", "y", "d", "n"))
        for r in rows
    }
    need(len(rows) == len(counts) == 17650, "G34")
    wanted = {q for q, g in counts}
    zones = {}
    for r in records(study / "g33/inputs/matrix.tsv.gz"):
        if r["test"] not in wanted:
            continue
        x, z, y, d = (decode(r[k]) for k in "xzyd")
        if r["mode"] == "exclude":
            d = roster.keys() - x - z - y - d
        need(
            len(x | z | y | d) == sum(map(len, (x, z, y, d)))
            and (x | z | y | d) <= roster.keys(),
            r["test"],
        )
        zones[r["test"]] = tuple(map(mask, (x, z, y, d)))
    need(zones.keys() == wanted and len(zones) == 50, "questions")
    return zones, counts


def distinct_products(zones, scope, reorder):
    """Disjoint products assigned to the first question that can see each choice."""
    earlier = []
    result = []
    for q in sorted(zones):
        box = tuple(a & scope for a in zones[q])
        if not all(box):
            continue
        pieces = [box]
        # The four areas are disjoint, so a set has one order within each query.
        for prior in earlier:
            if not pieces:
                break
            if not all(a & b for a, b in zip(prior, box)):
                continue
            reduced = []
            for old in pieces:
                overlap = tuple(a & b for a, b in zip(prior, old))
                if all(overlap):
                    # The first coordinate outside this overlap determines the piece.
                    for n in range(4):
                        rest = old[n] ^ overlap[n]
                        if rest:
                            reduced.append(overlap[:n] + (rest,) + old[n + 1 :])
                else:
                    reduced.append(old)
            pieces = reduced
        result.extend(pieces)
        earlier.extend(permutations(box) if reorder else [box])
    return result


def panel_tables(study, roster, current, historic, out):
    zones, old = areas(study, roster)
    allrows = []
    sumrows = []
    rosters = []
    overall = []
    unique_counts = []
    for (q, g), ref in old.items():
        tally = tuple((x & current[g]).bit_count() for x in zones[q])
        need((*tally, prod(tally)) == ref, (q, g, "G34 visibility"))
    for band in BANDS:
        required = [v for v in VERSIONS if v[0] in band]
        panels = {}
        for gene in sorted(current):
            if not all((v, gene) in historic for v in required):
                continue
            present = current[gene]
            for v in required:
                present &= historic[v, gene]
            panels[gene] = present
            rosters.append(
                (
                    band,
                    gene,
                    present.bit_count(),
                    sha(listing(i for i in roster if (present >> i) & 1).encode()),
                )
            )
        total = 0
        measured = 0
        used = 0
        for q in sorted(zones):
            missing = Counter()
            rows = []
            for gene in sorted(current):
                if gene not in panels:
                    allrows.append((band, q, gene, "no_tree", "-", "-", "-", "-", "-"))
                    missing["no_tree"] += 1
                    continue
                counts = tuple((side & panels[gene]).bit_count() for side in zones[q])
                absent = "".join(k for k, c in zip("XZYD", counts) if not c)
                missing.update(absent)
                value = prod(counts)
                allrows.append((band, q, gene, absent or "complete", *counts, value))
                if value:
                    rows.append(value)
            sumrows.append(
                (
                    band,
                    q,
                    len(panels),
                    missing["no_tree"],
                    len(rows),
                    sum(rows),
                    *[missing[k] for k in "XZYD"],
                )
            )
            used += bool(rows)
            total += sum(rows)
            measured += len(rows)
        overall.append((band, len(panels), used, measured, total))
        domain = 0
        for s in panels.values():
            domain |= s
        direct = distinct_products(zones, domain, False)
        undirected = distinct_products(zones, domain, True)
        role_total = sets_total = 0
        for gene, scope in panels.items():
            a = sum(prod((z & scope).bit_count() for z in sides) for sides in direct)
            b = sum(
                prod((z & scope).bit_count() for z in sides) for sides in undirected
            )
            need(b <= a, (band, gene))
            role_total += a
            sets_total += b
        need(sets_total <= role_total <= total, band)
        unique_counts.append((band, total, role_total, sets_total))
        print("distinct", unique_counts[-1], flush=True)
        print("visible", overall[-1], flush=True)
    out("sets.tsv.gz", "band gene leaves left_sha256", rosters)
    out("visible.tsv.gz", "band test gene state x z y d quartets", allrows)
    out(
        "totals.tsv",
        "band test trees no_tree complete quartets missing_x missing_z missing_y missing_d",
        sumrows,
    )
    out("distinct.tsv", "band all_choices with_roles without_roles", unique_counts)
    out("joint.tsv", "band trees tests complete quartets", overall)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--root", type=Path, default=Path("."))
    cli.add_argument("--accepted", type=Path, required=True)
    cli.add_argument(
        "--early",
        type=Path,
        required=True,
        help="Archive with 1.1-NNNN.tree and 2.1-NNNN.tree",
    )
    cli.add_argument(
        "--manifest",
        type=Path,
        required=True,
        help="release, gene, bytes, sha256 table",
    )
    cli.add_argument(
        "--old",
        type=Path,
        required=True,
        help="Two historical summaries and original registration files",
    )
    cli.add_argument(
        "--trees",
        type=Path,
        required=True,
        help="TIBO numeric data directory for Kew 4.0",
    )
    cli.add_argument("--out", type=Path, default=HERE)
    cli.add_argument("--write", action="store_true")
    a = cli.parse_args()
    csv.field_size_limit(2**22)
    study = a.root / "study"
    roster = {int(r["left"]): r for r in records(study / "kew3_pair/pairs.tsv.gz")}
    need(len(roster) == 7239 == len({r["runs"] for r in roster.values()}), "roster")
    if a.write:
        a.out.mkdir(parents=True, exist_ok=True)

    def out(name, cols, values):
        report(a.out / name, cols, values, a.write)

    historical = old_panels(a, roster, out)
    recent = modern_panels(a, roster)
    panel_tables(study, roster, recent, historical, out)


if __name__ == "__main__":
    main()
