"""Offline audit of reported intergenic single-site changes in Weng et al. 2019.

Only published table fields, VCF coordinate/allele columns and metadata are used.
No reference bases, reads, per-sample calls or experimental information are needed.
See docs/research/85-pedigrees.md for scope, attribution and limitations.
"""
import argparse
from collections import Counter
import csv
import hashlib
import io
import json
from pathlib import Path
import re
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parents[1]
DIGESTS = {
    "weng.S1.zip": "cb2a229257b26013348e9447a19fe2220a6e920b11c30f05430a7ac524ac9ca4",
    "weng.S2.zip": "f85ba7145040945df5d02aa109f504fbbc8644fbec406b91700a46eb0ec113c6",
    "weng.supp.pdf": "b1e24da381e9787aa4c87545e1176257ff0e1dd321cd78583c798788983cb79c",
    "weng-publication.xml": "c33570fae384be663d4fe3837c9a82bb93640af3865bc40a9955e41748137fa7",
}
# Checked against Table S6, PDF page 10. These describe two positions of one
# reported pair, not two proven independent origins or one proven mechanism.
DOUBLE = {815, 816}
COLUMNS = ("id", "s1_row", "ma_line", "chrom", "pos", "ref", "alt", "s2_line",
           "contig_length", "start", "end", "validation", "group", "disposition",
           "shared_rows", "overlap_row", "overlap", "source_flag")


def require(condition, msg):
    if not condition:
        raise ValueError(msg)


def check_sources(folder):
    for name, expected in DIGESTS.items():
        h = hashlib.sha256()
        with (folder / name).open("rb") as file:
            for block in iter(lambda: file.read(1024 * 1024), b""):
                h.update(block)
        require(h.hexdigest() == expected, f"Version mismatch: {name}")


def table(archive, name):
    with archive.open(f"Mutation_list/{name}.csv") as file:
        reader = csv.DictReader(io.TextIOWrapper(file, encoding="utf-8-sig", newline=""))
        rows = {}
        for row in reader:
            if not row["CHROM"]:
                require(not any(v.strip() for v in row.values()), f"Unplaced row: {name}")
                continue
            rows[reader.line_num] = row
        return rows


def site(row):
    return row["CHROM"], int(row["POS"])


def alleles(row):
    return row["REF"], row["ALT"]


def coordinate_check(archive, targets):
    """Read only format, contig sizes, basename and first five columns for target sites."""
    refs, sizes, matches = {}, {}, {}
    with archive.open("all.v3.6.raw_107line.ann.ud0.vcf") as file:
        for number, line in enumerate(file, 1):
            if line.startswith(b"##fileformat="):
                refs["format"] = line.decode().strip().split("=", 1)[1]
            elif line.startswith(b"##reference="):
                refs["reference"] = line.decode().strip().rsplit("/", 1)[1]
            elif line.startswith(b"##contig="):
                key, size = re.fullmatch(rb"##contig=<ID=(\d+),length=(\d+)>", line.strip()).groups()
                sizes[key.decode()] = int(size)
            elif not line.startswith(b"#"):
                chrom, pos, _ = line.split(b"\t", 2)
                key = chrom.decode(), int(pos)
                if key not in targets:
                    continue
                require(key not in matches, f"Non-unique S2 position: {key}")
                pair = tuple(x.decode() for x in line.split(b"\t", 5)[3:5])
                require(pair == targets[key] and 1 <= key[1] <= sizes[key[0]],
                        f"Coordinate or state mismatch: {key}")
                matches[key] = number
    require(refs == {"format": "VCFv4.2", "reference": "TAIR9_masked.fa"}, "Wrong frame")
    require(matches.keys() == targets.keys(), "Missing published position")
    return sizes, matches


def summary_rows(name, rows):
    counts = Counter((r.get("Type", r.get("TYPE")), r["PCR_validation"] or "unmarked")
                     for r in rows.values())
    return [(name, kind, status, n) for (kind, status), n in sorted(counts.items())]


def audit(folder):
    check_sources(folder)
    with ZipFile(folder / "weng.S1.zip") as archive:
        unique = table(archive, "Unique_mutations")
        shared = table(archive, "Shared_mutations")
        fixed = table(archive, "Fixed_diff_Founder_Col-0")
        overlaps = table(archive, "Mutation_1001G_Overlaps")
    require((len(unique), len(shared), len(fixed), len(overlaps)) == (2023, 186, 1084, 484),
            "Unexpected table sizes")
    pool = {n: r for n, r in unique.items() if r["Type"] == "SNM"
            and r["Genomic_region"] == "intergenic_region"}
    eligible = {n: r for n, r in pool.items() if r["PCR_validation"] == "validated"}
    require(len(eligible) == 21 and len(pool) == 472, "Unexpected selection")
    targets = {site(r): alleles(r) for r in eligible.values()}
    require(len(targets) == 21 and all(len(a) == len(b) == 1 and a != b
                                      for a, b in targets.values()), "Unexpected allele widths")
    require(len(set(map(site, unique.values()))) == len(unique), "Duplicate Unique site")
    for records in (shared, fixed):
        require(targets.keys().isdisjoint(map(site, records.values())), "Not unique to this line")
    with ZipFile(folder / "weng.S2.zip") as archive:
        sizes, matches = coordinate_check(archive, targets)

    # Source table ambiguity is retained, never silently filled by the new records.
    explicit = {}
    for n, row in shared.items():
        labels = [row[f"MA_Line{i}"] for i in range(1, 5)]
        explicit[n] = {label for label in labels if label.isdigit()}
    require([n for n, labels in explicit.items() if not labels] == [186, 187], "Unnamed groups")
    focus = sorted({r["MA_Line"] for r in eligible.values()}, key=int)
    line_rows, shared_counts = [], {}
    for line in focus:
        named = [n for n, labels in explicit.items() if line in labels]
        shared_counts[line] = len(named)
        pairs = Counter(partner for n in named for partner in explicit[n] if partner != line)
        line_rows.append((line, sum(r["MA_Line"] == line for r in eligible.values()),
                          len(named), sum(bool(shared[n]["Ancestral_variant"]) for n in named),
                          ",".join(map(str, named)), ",".join(f"{k}:{pairs[k]}" for k in sorted(pairs, key=int))))

    with (ROOT / "data/pedigree.json").open(encoding="utf-8") as src:
        old = json.load(src)
    old_n = old["source_table"]["row_including_header"]
    old_row = eligible[old_n]
    require(all(str(old["source_table"][k]) == old_row[k]
                for k in ("MA_Line", "Type", "CHROM", "POS", "REF", "ALT", "Genomic_region", "PCR_validation"))
            and old["coordinate_evidence"]["line_including_headers"] == matches[site(old_row)],
            "Baseline has changed")
    rows = []
    for n, row in eligible.items():
        chrom, pos = key = site(row)
        line = row["MA_Line"]
        nearby = {j for j, other in unique.items() if other["CHROM"] == chrom
                  and other["MA_Line"] == line and abs(int(other["POS"]) - pos) <= 50}
        require(nearby == (DOUBLE if n in DOUBLE else {n}), "Recheck Table S6")
        disposition = "existing" if n == old_n else "linked_pair" if n in DOUBLE else "candidate"
        group = "S6.MA47.double" if n in DOUBLE else ""
        hit = [(j, o) for j, o in overlaps.items() if site(o) == key]
        overlap_row, status, flag = "", "not_listed", ""
        if hit:
            require(len(hit) == 1, f"Ambiguous overlap at {key}")
            overlap_row, o = hit[0]
            require(o["MA_Line"] == line and alleles(o) == alleles(row)
                    and o["REF_1001G"] == row["REF"] and len(o["ALT_1001G"]) == 1,
                    "Non-comparable overlap")
            flag = o["MA_1001G_Overlaps"]
            status = "same_change" if o["ALT_1001G"] == row["ALT"] else "different_alt"
            require(flag == ("same_change" if status == "same_change" else ""), "Review overlap")
        identifier = old["record"] if n == old_n else f"weng.v1.unique.{n}"
        rows.append((identifier, n, line, chrom, pos, *alleles(row), matches[key], sizes[chrom],
                     pos-1, pos, row["PCR_validation"], group, disposition, shared_counts[line],
                     overlap_row, status, flag))
    counts = (summary_rows("Unique", unique) + summary_rows("Shared", shared)
              + summary_rows("Unique_intergenic_SNM", pool))
    return {
        "85-pedigrees.tsv": (COLUMNS, rows),
        "85-lines.tsv": (("ma_line", "selected", "explicit_shared_rows", "ancestral_flag_rows",
                          "shared_row_numbers", "partners_and_joint_row_counts"), line_rows),
        "85-counts.tsv": (("scope", "type", "validation", "rows"), counts),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=ROOT / ".work")
    parser.add_argument("--output", type=Path, default=ROOT / ".work/pedigrees")
    parser.add_argument("--check", action="store_true", help="Compare to the committed audit tables in docs/research")
    args = parser.parse_args()
    for name, (header, data) in audit(args.input).items():
        buf = io.StringIO()
        writer = csv.writer(buf, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(data)
        content = buf.getvalue().encode("utf-8")
        if args.check:
            require(content == (ROOT / "docs/research" / name).read_bytes(), f"Drift: {name}")
        else:
            args.output.mkdir(parents=True, exist_ok=True)
            (args.output / name).write_bytes(content)
        print(f"{name} {len(data)} rows {hashlib.sha256(content).hexdigest()}")


if __name__ == "__main__":
    main()
