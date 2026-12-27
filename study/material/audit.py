"""Audit the sampling scope of 31 G23 challenges. Standard library, offline.

Run from the TIBO root. By default verify the public derivative tables. For a
source replay, --data needs the full local TIBO metadata and numeric gene trees.
--sources independently checks the named source tables, not sequence data.
"""

import argparse
import csv
import gzip
import io
import json
import re
from collections import Counter, defaultdict
from hashlib import sha256
from pathlib import Path
from xml.etree import ElementTree as ET
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent
G23 = Path("study/g23")
G11 = Path("study/g11")
FOCAL = ("i10-n14108", "i10-n17127", "i10-n01605")
FOUR = ("810", "811", "817", "818")  # K4 numeric leaf indices, in A B C D order.
PANELS = ("loci", "z24-loci", "z24-raw")
OPTS = ("AB", "AC", "AD", "star")
MISSING = {"", "-"}
csv.field_size_limit(3_000_000)


def check(ok, message):
    if not ok:
        raise ValueError(message)


def read(path):
    with (gzip.open if path.suffix == ".gz" else open)(path, "rt", encoding="utf-8", newline="") as f:
        yield from csv.DictReader(f, delimiter="\t")


def index(path, key):
    out = {}
    for row in read(path):
        k = row[key]
        check(k not in out, f"duplicate {key} in {path}")
        out[k] = row
    return out


def table(records):
    records = list(records)
    f = io.StringIO()
    writer = csv.DictWriter(f, list(records[0]), delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerows(records)
    return f.getvalue().encode()


def scope():
    co = index(G11 / "comparison.tsv", "previous")
    focus = {
        r["node"]
        for r in read(G23 / "results/decisions.tsv.gz")
        if r["challenged"] == r["crossed"] == "1"
    }
    check(
        focus == {n for n, r in co.items() if r["prior_genetic"] == "1" and r["g23"] == "supports"}
        and len(focus) == 31,
        "scope changed",
    )
    tree = index(G23 / "inputs/scaffold.tsv.gz", "node")
    leaves = {}
    desc = defaultdict(set)
    for r in tree.values():
        if not r["sample"]:
            continue
        left = r["left"]
        check(left not in leaves, "duplicate G10 tip")
        leaves[left] = r["sample"]
        while r["parent"]:
            r = tree[r["parent"]]
            if r["node"] in focus:
                desc[r["node"]].add(left)
    paired = {}
    literal = {}
    for r in read(G23 / "inputs/matching.tsv.gz"):
        if r["peer"] != "nuclear" or r["policy"] not in {"same_unit", "literal_runs"}:
            continue
        store = paired if r["policy"] == "same_unit" else literal
        check(r["left"] not in store, "duplicate projection")
        store[r["left"]] = (r["peer_sample"], r["right"])
    check(literal.items() <= paired.items(), "run pairs outside strict set")
    # Test that each *actual* G23 primary comparison sees exactly the projected
    # candidate members. The adversary and external leaves are not descendants.
    tests = index(G23 / "inputs/matrix.tsv.gz", "test")
    count = Counter()
    for r in read(G23 / "results/comparisons.tsv.gz"):
        n = r["node"]
        if n not in focus or r["primary"] != "1":
            continue
        check(
            r["peer"] == "nuclear" and r["policy"] in {"same_unit", "literal_runs"}, "unexpected panel"
        )
        t = tests[r["test"]]
        available = paired if r["policy"] == "same_unit" else literal
        check(
            (set(t["x"].split(",")) | set(t["z"].split(","))) == desc[n] & available.keys(),
            f"projection changed {n}",
        )
        count[n, r["policy"]] += 1
    check(set(desc) == focus and sum(count.values()) == 231, "missing primary comparisons")
    return co, leaves, desc, paired, literal, count


def run_type(a, b):
    if not b:
        return "unpaired"
    if re.fullmatch(r"[DES]RR\d+(?:_[DES]RR\d+)*", a) and re.fullmatch(r"[DES]RR\d+", b):
        if a == b:
            return "same_run"
        return "shared_run" if b in a.split("_") else "other_run"
    if re.fullmatch(r"GC[AF]_[0-9]+\.\d+", a) and re.fullmatch(r"GC[AF]_[0-9]+\.\d+", b):
        return "assembly"
    return "other_id"


def extract(data, leaves, all_tips, paired):
    kew = index(data / "kew4/kew4_samples.tsv.gz", "sample")
    z24 = index(data / "genetic/nuclear_samples.tsv.gz", "sample")
    names = defaultdict(list)
    for r in z24.values():
        names[r["scientific_name"]].append(r["row"])
    vouchers = defaultdict(list)
    for r in read(data / "registrations/registry-eval/vouchers.tsv.gz"):
        if r["study"] == "kew4":
            vouchers[r["sample"]].append(r)
    for l in sorted(all_tips, key=int):
        k = kew[leaves[l]]
        z = z24[paired[l][0]] if l in paired else {}
        v = vouchers[k["sample"]]

        def status(field, v=v):
            return ",".join(sorted({r[field] for r in v})) or "outside"

        different = [r for r in v if "different" in (r["material"], r["voucher_id"])]
        # A sensitivity flag, never a change to any archive ID.
        decimal_only = bool(different) and all(
            r["source_site"] == r["archive_site"] == "MEXU"
            and re.fullmatch(r"[0-9]+", r["archive_id"])
            and r["archive_id"] == r["archive_material"]
            and r["source_id"] == r["archive_id"] + ".0"
            for r in different
        )
        yield {
            "left": l,
            "kew": k["sample"],
            "k_row": k["manifest_row"],
            "k_accession": k["accession"],
            "k_name": k["scientific_name"],
            "k_specimen": int(k["specimen_id"] not in MISSING),
            "k_voucher": int(k["voucher"] not in MISSING),
            "z": z.get("sample", ""),
            "z_row": z.get("row", ""),
            "z_accession": z.get("accession", ""),
            "z_name": z.get("scientific_name", ""),
            "z_voucher": int(z["voucher"] not in MISSING) if z else "",
            "same_name_only": "" if z else ",".join(sorted(names[k["scientific_name"]], key=int)),
            "site": status("herbarium_check"),
            "material": status("material"),
            "voucher_id": status("voucher_id"),
            "decimal_only": int(decimal_only),
        }


def summarize(co, leaves, desc, paired, literal, counts, records):
    for l, r in records.items():
        check(leaves[l] == r["kew"] and r["z"] == paired.get(l, ("", ""))[0], "record ID")
        check(
            (l in literal) == (run_type(r["k_accession"], r["z_accession"]) == "same_run"),
            f"literal run discrepancy {l}",
        )
    for n in sorted(desc) + ["union"]:
        tips = set(records) if n == "union" else desc[n]
        rows = [records[l] for l in tips]
        types = Counter(run_type(r["k_accession"], r["z_accession"]) for r in rows)
        check(sum(types.values()) - types["unpaired"] == len(tips & paired.keys()), "paired count")
        check(types["same_run"] == len(tips & literal.keys()), "literal count")

        def number(policy, n=n):
            return sum(counts[m, policy] for m in desc) if n == "union" else counts[n, policy]

        yield {
            "node": n,
            "tips": len(tips),
            "same_unit": len(tips & paired.keys()),
            "same_run": types["same_run"],
            "shared_run": types["shared_run"],
            "other_run": types["other_run"],
            "assembly": types["assembly"],
            "other_id": types["other_id"],
            "unpaired": types["unpaired"],
            "different_names": sum(bool(r["z"]) and r["z_name"] != r["k_name"] for r in rows),
            "name_only": sum(bool(r["same_name_only"]) for r in rows),
            "k_specimen": sum(int(r["k_specimen"]) for r in rows),
            "k_voucher": sum(int(r["k_voucher"]) for r in rows),
            "checked": sum(r["site"] != "outside" for r in rows),
            "site_different": sum("different" in r["site"] for r in rows),
            "id_different": sum(
                "different" in r["material"] or "different" in r["voucher_id"] for r in rows
            ),
            "decimal_only": sum(int(r["decimal_only"]) for r in rows),
            "unit_tests": number("same_unit"),
            "literal_tests": number("literal_runs"),
            "halves": co[n]["g23_halves"] if n in co else "",
            "g11_review": co[n]["locus_review"] if n in co else "",
        }


def split_four(tree, labels):
    # A 2+2 split of the induced quartet is any edge with 2 focal tips below
    # it. Child counts may exceed 2. Never resolve a multifurcation.
    stack, options = [], set()
    for word in re.findall(r"[()]|\d+", tree):
        if word == "(":
            stack.append(0)
        elif word == ")":
            mask = stack.pop()
            if mask in (3, 5, 6, 9, 10, 12):
                options.add({3: "AB", 5: "AC", 9: "AD"}[mask if mask & 1 else mask ^ 15])
            if stack:
                stack[-1] |= mask
        elif word in labels:
            stack[-1] |= labels[word]
    check(mask == 15 and not stack and len(options) <= 1, "malformed quartet")
    return next(iter(options), "star")


def distance_split(tree, labels):
    """Independent four-point test via depths in a bracket traversal."""
    tips = sorted(labels, key=labels.get)
    marks = re.compile(r"\b(?:" + "|".join(tips) + r")\b")
    positions = {m.group(): m.start() for m in marks.finditer(tree)}
    if len(positions) < 4:
        return "missing"
    depths = [0]
    for char in tree:
        depths.append(depths[-1] + (char == "(") - (char == ")"))

    def dist(i, j):
        a, b = sorted((positions[tips[i]], positions[tips[j]]))
        return depths[a] + depths[b] + 2 - 2 * min(depths[a : b + 1])

    sums = [dist(0, i) + dist(*sorted({1, 2, 3} - {i})) for i in range(1, 4)]
    check(sums.count(max(sums)) >= 2, "quartet distance sums")
    return "star" if len(set(sums)) == 1 else OPTS[sums.index(min(sums))]


def observations(data, paired, focal):
    fixed = set(focal) | set(FOUR)
    cells = {}
    for p in PANELS:
        number = {l: l if p == "loci" else paired[l][1] for l in fixed}
        check(len(set(number.values())) == len(fixed), "duplicate leaf index")
        labels = {number[l]: 1 << i for i, l in enumerate(FOUR)}
        ids = set()
        for r in read(data / p / "topologies.tsv.gz"):
            gene = r["locus"]
            check(gene not in ids, "duplicate locus")
            ids.add(gene)
            tree = r["tree"]
            check(re.fullmatch(r"[\d(),;]+", tree), "expected numeric tree without annotations")
            seen = set(re.findall(r"\d+", tree))
            row = cells.setdefault(gene, {"locus": gene})
            row[p] = ",".join(sorted((l for l in fixed if number[l] in seen), key=int))
            row[p + "_split"] = split_four(tree, labels) if labels.keys() <= seen else "missing"
            check(row[p + "_split"] == distance_split(tree, labels), f"distance {gene} {p}")
        check(ids == cells.keys() and len(ids) == 353, "panel IDs")
    return [cells[k] for k in sorted(cells, key=int)]


def assess(cells, desc):
    check(len(cells) == 353 and len({r["locus"] for r in cells}) == 353, "locus count")
    visible = {(p, r["locus"]): set(filter(None, r[p].split(","))) for p in PANELS for r in cells}
    compare = {}
    for p in PANELS:
        for r in cells:
            q = r[p + "_split"]
            check(
                q in OPTS + ("missing",) and (q != "missing") == (set(FOUR) <= visible[p, r["locus"]]),
                "split status",
            )
        compare[p] = [r["locus"] for r in cells if r[p + "_split"] != "missing"]
    joint = set(compare["loci"]) & set(compare["z24-loci"])
    pairs = {}
    for n in FOCAL:
        check(len(desc[n]) == 2, n)
        pairs[n] = {}
        for pset in [(p,) for p in PANELS] + [PANELS[:2]]:

            def total(tips, pset=pset):
                return sum(all(tips <= visible[p, r["locus"]] for p in pset) for r in cells)

            pairs[n]["+".join(pset)] = {
                **{l: total({l}) for l in sorted(desc[n])},
                "both": total(desc[n]),
            }

    def tally(p, selected):
        count = Counter(r[p + "_split"] for r in cells if r["locus"] in selected)
        return {k: count[k] for k in OPTS + ("missing",)}

    return {
        "occurrence": pairs,
        "quartet": {
            p: {"available": tally(p, compare[p]), "common_main": tally(p, joint)} for p in PANELS
        },
        "common_main": len(joint),
    }


def sheet(raw, columns):
    """Read selected fields in the pinned workbooks' first sheets."""
    with ZipFile(io.BytesIO(raw)) as work:
        strings = ["".join(e.itertext()) for e in ET.fromstring(work.read("xl/sharedStrings.xml"))]
        for _, row in ET.iterparse(work.open("xl/worksheets/sheet1.xml")):
            if not row.tag.endswith("}row"):
                continue
            fields = {}
            for cell in row.findall("{*}c"):
                key = cell.get("r").rstrip("0123456789")
                val = cell.findtext("{*}v")
                if val and key in columns:
                    fields[key] = (strings[int(val)] if cell.get("t") == "s" else val).strip()
            yield row.get("r"), fields
            row.clear()


def verify_sources(paths, records):
    """Check original supplemental metadata and the Malvales tree; no redistribution."""

    def source(name, digest):
        raw = next((f.read_bytes() for p in paths if (f := p / name).is_file()), None)
        check(raw is not None and sha256(raw).hexdigest() == digest, name)
        return raw

    def manifest(name, digest):
        return list(csv.DictReader(io.StringIO(source(name, digest).decode()), delimiter="\t"))

    seq = manifest(
        "sequence_manifest.txt", "972b0fa4c4bd1ee3206167565ec697a3e765971a53014bd4208e2b249eaa7eb5"
    )
    spec = manifest(
        "specimen_manifest.txt", "9836d93eb194cbbfefc413d70e524b666b647cfcf08a65a93a94287184feb4e9"
    )
    by_name = defaultdict(list)
    for s in spec:
        by_name[s["Species_name"]].append(s)
    zzip = source(
        "Figures_tables_files.zip", "42786688fa88032e7f30a2e57bf100d83752509b82b0144ba58af044695f3adf"
    )
    with ZipFile(io.BytesIO(zzip)) as z:
        z24 = dict(
            sheet(
                z.read("Figures_tables_files/Supplementary_Tables.xlsx"),
                {"A", "J", "P", "U", "X", "AA", "AB"},
            )
        )
    lookup = defaultdict(list)
    for number, row in z24.items():
        if int(number) > 3:
            lookup[row["J"]].append(number)
    for r in records.values():
        k = seq[int(r["k_row"]) - 2]
        check(
            k["Sequence_ID"] == r["k_accession"] and k["Species_name"] == r["k_name"], f"K4 {r['left']}"
        )
        (v,) = by_name[k["Species_name"]]
        check(
            (v["Specimen_ID"] not in MISSING) == bool(int(r["k_specimen"]))
            and (v["Voucher_information"] not in MISSING) == bool(int(r["k_voucher"])),
            f"K4 specimen {r['left']}",
        )
        if r["z"]:
            a = z24[r["z_row"]]
            check(
                (a["A"], a["J"], a["U"]) == (r["z"], r["z_name"], r["z_accession"])
                and (a.get("P", "") not in MISSING) == bool(int(r["z_voucher"])),
                r["z"],
            )
        else:
            check(r["same_name_only"] == ",".join(lookup[r["k_name"]]), "unpaired names")
    for n, acc, occupancy in [
        ("8871", "SRR11190988", "307"),
        ("8872", "SRR919298", "79"),
        ("8887", "SRR8298305", "259"),
        ("8886", "SRR8298304", "224"),
        ("4950", "ERR4180156", "129"),
        ("5109", "ERR2040459", "339"),
        ("3954", "ERR7621724", "332"),
        ("3953", "SRR4195881", "342"),
    ]:
        check((z24[n]["U"], z24[n]["X"], z24[n]["AA"]) == (acc, occupancy, "-"), f"Z24 {n}")
    one = dict(
        sheet(
            source(
                "41586_2019_1693_MOESM3_ESM.xlsx",
                "f884322ba5861aa4c51a6e58e40ccb92ef38dd32c03be8f0f29c18adce177335",
            ),
            {"B", "E"},
        )
    )
    check(one["1091"] == {"B": "ATFX", "E": "ERS1829521"}, "OneKP 1091")
    dong = dict(
        sheet(
            source(
                "elife-45199-supp11-v4.xlsx",
                "79e617e02e2292e22e2f070b6a0d7cfe39eb583e91f0ab7d8ad2a4e7b8996a94",
            ),
            {"C", "E", "I"},
        )
    )
    check(
        dong["10"]["I"] == "SAMN10534250"
        and "FMNH" in dong["10"]["E"]
        and dong["11"]["I"] == "SAMN10534251"
        and "*" in dong["11"]["E"],
        "Dong 10/11",
    )
    malvales = dict(
        sheet(
            source(
                "AppendixS1_R1_5nov2024.xlsx",
                "7853a1ab101234dd32c785122797f77d1fcab141b7eb3391946b8b6be325c202",
            ),
            {"I", "K", "M"},
        )
    )
    for n, accession, raw, kept in [("14", "ERR4180156", "304", "263"), ("304", "ATFX", "351", "307")]:
        a = malvales[n]
        check(f".{accession}." in a["M"] and (a["I"], a["K"]) == (raw, kept), "Malvales S1")
    tree = source(
        "ASTRAL_species_tree.tre", "29ab325644ef11757052b558c4c9a53abf15aa24553081a51145e1057a80b5cf"
    )
    check(b"(Cytinus_sanguineus,Muntingia_calabura)'[q1=0.5283670205926777;" in tree, "Malvales S6")


def check_topologies(data, paired, leaves):
    for path, key, names, sisters in [
        (
            data / "genetic/nuclear.tsv.gz",
            "id",
            {l: paired[l][0] for l in FOUR},
            {"z24-8486388d4a5c04c5": {"810", "817"}, "z24-34c8db2a8b3d721e": {"811", "818"}},
        ),
        (
            data / "kew4/kew4.tsv.gz",
            "id",
            leaves,
            {"k4-n01624": {"810", "811"}, "k4-n01637": {"817", "818"}},
        ),
        (G11 / "tree.tsv.gz", "node", leaves, {"i11-n33992": {"810", "811"}}),
    ]:
        nodes = index(path, key)
        for node, tips in sisters.items():
            children = [r["sample"] for r in nodes.values() if r["parent"] == node]
            check(len(children) == 2 and set(children) == {names[l] for l in tips}, node)
        if path == data / "genetic/nuclear.tsv.gz":
            for n, q, pp in [
                ("z24-8486388d4a5c04c5", 0.463432, 0.981567),
                ("z24-34c8db2a8b3d721e", 0.522257, 0.995927),
            ]:
                check(
                    round(float(nodes[n]["q1"]), 6) == q and round(float(nodes[n]["pp1"]), 6) == pp,
                    "source supports",
                )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, help="TIBO's local data directory")
    parser.add_argument("--sources", nargs="+", type=Path, help="directories of pinned source files")
    args = parser.parse_args()
    co, leaves, desc, paired, literal, counts = scope()
    tips = set.union(*desc.values())
    for name, digest in [
        ("trace.tsv", "818be5c8a0699116d412b93da7317b4296059c404c66eac8e9792720adea99d3"),
        ("visibility.tsv", "1757b0641c679f2e25d3f82308fccb3dfbec889f5bb3820ed6fd5a9f0b2466d4"),
    ]:
        check(sha256((HERE / name).read_bytes()).hexdigest() == digest, name)
    trace = index(HERE / "trace.tsv", "left")
    check(set(trace) == tips, "trace membership")
    groups = list(summarize(co, leaves, desc, paired, literal, counts, trace))
    check(table(groups) == (HERE / "groups.tsv").read_bytes(), "summary")
    coverage = list(read(HERE / "visibility.tsv"))
    if args.data:
        check_topologies(args.data, paired, leaves)
        check(table(extract(args.data, leaves, tips, paired)) == table(trace.values()), "trace replay")
        obs = observations(args.data, paired, set.union(*(desc[n] for n in FOCAL)))
        check(table(obs) == table(coverage), "visibility replay")
    if args.sources:
        verify_sources(args.sources, trace)
    stats = assess(coverage, desc)
    stats["union"] = groups[-1]
    stats["g23_halves_and_g11"] = sum(
        r["halves"] == "supports" and r["g11_review"] == "1" for r in groups[:-1]
    )
    stats["no_literal_comparison"] = [r["node"] for r in groups[:-1] if not r["literal_tests"]]
    for field in ("same_unit", "same_run"):
        full = [r for r in groups[:-1] if r[field] == r["tips"]]
        stats["complete_" + field] = {
            "n": len(full),
            "also_both_checks": [
                r["node"] for r in full if r["halves"] == "supports" and r["g11_review"] == "1"
            ],
        }
    stats["paired_votes"] = dict(
        sorted(
            Counter(
                r["loci_split"] + "/" + r["z24-loci_split"]
                for r in coverage
                if "missing" not in (r["loci_split"], r["z24-loci_split"])
            ).items()
        )
    )
    stats["local_replay"] = bool(args.data)
    stats["source_check"] = bool(args.sources)
    print(json.dumps(stats, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
