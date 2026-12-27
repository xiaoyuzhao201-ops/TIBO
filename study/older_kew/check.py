"""Unordered source labels and registration coverage for non-grass G34 questions."""

import argparse
import csv
import gzip
import io
import re
import tarfile
from collections import Counter, defaultdict
from hashlib import sha256
from pathlib import Path
from xml.etree import ElementTree as ET
from zipfile import ZipFile

D = Path(__file__).resolve().parent
TARGET = "g33-e951c44c1b2590d269b8"
GENES = ["5271", "5791", "6003", "6780", "7028", "7336"]
EXTRA = "5434"
VERSIONS = ("1.1", "2.1", "3.0", "4.0")
GRASS = {"i10-n05590", "i10-n05598", "i10-n07643"}
TOK = re.compile(r"(?<![a-zA-Z0-9])[ESD]RR[0-9]+(?![a-zA-Z0-9])")


def need(ok, msg):
    if not ok:
        raise ValueError(msg)


def raw(path):
    if path.suffix == ".gz":
        with gzip.open(path, "rb") as f:
            return f.read()
    return path.read_bytes()


def tsv(path):
    return list(csv.DictReader(io.StringIO(raw(path).decode()), delimiter="\t"))


def emit(name, columns, records, write):
    out = io.StringIO()
    t = csv.writer(out, delimiter="\t", lineterminator="\n")
    t.writerow(columns.split())
    t.writerows(records)
    dest = D / name
    if write:
        dest.write_text(out.getvalue(), encoding="utf-8")
    else:
        need(dest.read_bytes() == out.getvalue().encode(), name)


def numbers(s):
    return {int(i) for i in s.split(",") if i}


def serial(values):
    return ",".join(map(str, sorted(values)))


def labels(source):
    text = re.sub(r"\[[^]]*\]", "", source)
    hits = Counter(
        t.strip().strip("'") for t in re.findall(r"(?<=[(,])\s*([^():,;]+)", text)
    )
    need(
        sum(hits.values()) == text.count(",") + 1 and text.count(";") == 1,
        "label count",
    )
    return hits


def inputs(study):
    roster = tsv(study / "kew3_pair/pairs.tsv.gz")
    lut = {r["runs"]: int(r["left"]) for r in roster}
    full = set(lut.values())
    need(len(lut) == len(full) == len(roster) == 7239, "pair count")
    tests = {
        r["test"]: int(r["M_opposed"])
        for r in tsv(study / "g34/results/queries.tsv")
        if r["part"] == "all"
    }
    nodes = defaultdict(set)
    for r in tsv(study / "g33/inputs/cases.tsv.gz"):
        for k in ("base", "a", "b", "common"):
            if r[k]:
                nodes[r[k]].add(r["node"])
    need(len(tests) == 50 and all(len(nodes[t]) == 1 for t in tests), "G34")
    tests = {t: v for t, v in tests.items() if not nodes[t] & GRASS}
    need(len(tests) == 47 and sum(tests.values()) == 25, "non-grass")
    axis = {}
    for row in tsv(study / "g33/inputs/matrix.tsv.gz"):
        x, z, y, d = (numbers(row[k]) for k in "xzyd")
        if row["mode"] == "exclude":
            d = full - x - z - y - d
        axis[row["test"]] = (x, z, y, d)
    need(len(axis) == 2837 and [len(v) for v in axis[TARGET]] == [15, 1, 1, 1], TARGET)
    return roster, lut, axis, nodes, tests


def rubio(src, lut):
    # Read species and ENA accession in Supplementary Table 1. Do not select by names.
    with ZipFile(src / "rub_s1.xlsx") as z:
        strings = [
            "".join(e.text or "" for e in item.iter() if e.tag.endswith("}t"))
            for item in ET.fromstring(z.read("xl/sharedStrings.xml"))
        ]
        doc = ET.fromstring(z.read("xl/worksheets/sheet1.xml"))

    def field(cell):
        x = cell.findtext("{*}v", "")
        return strings[int(x)] if cell.get("t") == "s" else x

    rows = {
        int(row.get("r")): {
            c.get("r")[0]: field(c)
            for c in row.findall("{*}c")
            if re.fullmatch(r"[AM]\d+", c.get("r"))
        }
        for row in doc.findall("{*}sheetData/{*}row")
    }
    need(rows[3]["M"] == "ENA accession", "S1 header")
    by = {s["M"]: n for n, s in rows.items() if n > 3 and "M" in s}
    project = tsv(src / "PRJEB53647.tsv")
    runs = {r["run_accession"] for r in project}
    need(
        len(runs) == len(project) == 101
        and len(by) == 132
        and runs < by.keys()
        and not runs & lut.keys(),
        "Rubiaceae project",
    )
    need(
        by["ERR5084289"] == 126
        and by["ERR9883494"] == 31
        and lut["ERR5084289"] == 19924
        and "ERR9883494" not in lut,
        "two Mycetia",
    )
    keep = {lut[k] for k in by.keys() & lut.keys()}
    return keep, sorted(
        (n, r, lut.get(r, "-"), int(r in runs))
        for r, n in by.items()
        if r in lut or n == 31
    )


def gentian(src, lut):
    panels = []
    for fn in ("3_Exons_AstralTree.tar.gz", "5_Exons_MLTree.tar.gz"):
        with tarfile.open(src / fn) as tar:
            (member,) = [
                m
                for m in tar
                if m.name.endswith((".tre", ".contree"))
                and not Path(m.name).name.startswith(".")
            ]
            tips = labels(tar.extractfile(member).read().decode())
            need(len(tips) == 138 == sum(tips.values()), fn)
            panels.append(set(tips))
    need(panels[0] == panels[1], "Gentianales labels")
    by = defaultdict(list)
    for r in tsv(src / "PRJEB35285.tsv"):
        tag = re.fullmatch(r"PAFTOL_Sample_(\d+)", r["sample_alias"])
        if tag:
            by["PAFTOL_" + tag[1]].append(r["run_accession"])
    need(Counter(len(by[t]) for t in panels[0]) == {0: 62, 1: 70, 2: 6}, "alias count")
    exact = sorted(
        (key, by[key][0], lut[by[key][0]])
        for key in panels[0]
        if len(by[key]) == 1 and by[key][0] in lut
    )
    need(len(exact) == len({s[2] for s in exact}) == 48, "Gentianales")
    return {s[2] for s in exact}, exact


def onagraceae(src, lut, study):
    with (src / "over_fig_s1.csv").open(encoding="latin-1", newline="") as handle:
        author = list(csv.DictReader(handle))
    ena = tsv(src / "PRJNA544074.tsv")
    by = {r["sample_accession"]: r["run_accession"] for r in ena}
    sam = Counter(s["BioSample"] for s in author)
    individual = {s for s, n in sam.items() if n == 1 and re.fullmatch("SAMN[0-9]+", s)}
    need(
        len(ena) == len(by) == len(set(by.values())) == 189
        and not lut.keys() & set(by.values()),
        "Onagraceae runs",
    )
    need(
        len(author) == 168
        and sam[""] == 24
        and sam["SRP321205"] == 6
        and len(individual) == 138
        and len(individual & by.keys()) == 136,
        "Onagraceae S1",
    )
    focal = {
        str(s["left"]): s["biosample"] for s in tsv(study / "hold34/onagraceae.tsv")
    }
    need(not set(focal.values()) & (set(by) | set(sam)), "BioSample overlap")
    listed = []
    for row, tokens in (
        (57, ("2006-1708",)),
        (61, ("K001275303", "2519")),
        (62, ("K001275303", "2519")),
        (66, ("NH0132060-0", "2245")),
        (67, ("NH0132060-0", "2245")),
    ):
        r = author[row - 2]
        cite = r["Voucher Citation"]
        listed.append(
            (
                row,
                r["BioSample"],
                by[r["BioSample"]],
                r["Species Name"],
                int(bool(cite)),
                ",".join(t for t in tokens if t in cite) or "-",
            )
        )
    return listed


def runlabels(path, allowed):
    tails = Counter(t.rsplit("_", 1)[-1] for t in labels(path.read_text()).elements())
    return {allowed[t] for t, n in tails.items() if n == 1 and t in allowed}


def extract(src, k4, study, roster, lut, axis, write):
    for r in tsv(D / "sources.tsv"):
        need(
            sha256((src / r["file"]).read_bytes()).hexdigest() == r["sha256"], r["file"]
        )
    author, trace = rubio(src, lut)
    gent, keyed = gentian(src, lut)
    emit("rubio.tsv", "row run left own_project", trace, write)
    emit("gentian.tsv", "alias run left", keyed, write)
    emit(
        "onagraceae.tsv",
        "row biosample run name voucher_present identifier_found",
        onagraceae(src, lut, study),
        write,
    )
    panel = {"RubioS1": author, "Gentian": gent}
    present = {}
    records = []
    focal = set(lut.values())
    rows = []
    for v in VERSIONS:
        manifest = tsv(src / f"k{v}-gmanifest.txt")
        need(len({r["Gene_ID"] for r in manifest}) == len(manifest) == 353, v)
        for r in manifest:
            if r["Gene_ID"] in GENES + [EXTRA]:
                records.append(
                    (v, r["Gene_ID"], r["Exemplar_gene"], r["Record_ID"], r["In_tree"])
                )
        if v not in VERSIONS[:2]:
            continue
        files = set(
            re.findall(r'href="(\d+)\.tree"', (src / f"k{v}-gene.html").read_text())
        )
        listed = {r["Gene_ID"] for r in manifest if r["In_tree"] == "Y"}
        need(
            set(GENES) <= files <= listed
            and len(files) == (347 if v == "1.1" else 351),
            v,
        )
        missing = sorted({r["Gene_ID"] for r in manifest} - files)
        rows.append((v, len(listed), len(files), ",".join(missing)))
        reg = tsv(src / f"k{v}-sequence_manifest.txt")
        count = Counter(t for r in reg for t in TOK.findall(r["Sequence_ID"]))
        allowed = {
            t: lut[t]
            for r in reg
            if (t := r["Sequence_ID"].strip()) in lut
            and count[t] == 1
            and r["Sequence_type"] == "Read"
            and r["Repository_name"] == "INSDC"
        }
        panel[v] = runlabels(src / f"k{v}.tree", allowed)
        for g in GENES + ([EXTRA] if v == "2.1" else []):
            present[v, g] = (
                runlabels(src / f"k{v}-{g}.tree", allowed) & panel[v] & focal
            )
    emit("markers.tsv", "release gene exemplar record in_tree", records, write)
    emit("files.tsv", "release listed_Y files absent", rows, write)
    for v, source, expected in (
        (
            "3.0",
            study / "kew3/numeric/topologies.tsv.gz",
            "1a207b6d7f31dc7cc1f45d74517997fe1373c43f1b06f6a0943167e75fdf0f59",
        ),
        (
            "4.0",
            k4 / "loci/topologies.tsv.gz",
            "0424675cd244a020f8c5c0662f35b05aa1c905875db2d11fb57c78334f5fb706",
        ),
    ):
        need(sha256(raw(source)).hexdigest() == expected, source)
        transform = {
            int(r["k3_row"] if v == "3.0" else r["left"]): int(r["left"])
            for r in roster
        }
        for r in tsv(source):
            g = r["locus"]
            if g not in GENES + [EXTRA]:
                continue
            ids = {int(t) for t in labels(r["tree"])}
            present[v, g] = {transform[i] for i in ids & transform.keys()} & focal
    emit(
        "observed.tsv",
        "release gene left",
        [
            (v, g, serial(present[v, g] & set.union(*axis[TARGET])))
            for v in VERSIONS
            for g in GENES + ([EXTRA] if v != "1.1" else [])
        ],
        write,
    )
    order = sorted(lut.values())
    emit(
        "masks.tsv",
        "release gene roster_bits",
        [
            (
                v,
                g,
                hex(sum(1 << k for k, i in enumerate(order) if i in present[v, g]))[2:],
            )
            for v in VERSIONS
            for g in GENES + ([EXTRA] if v != "1.1" else [])
        ],
        write,
    )
    return panel, present


def summarize(panel, present, axis, nodes, tests, write, study, lut):
    need(
        [len(panel[k]) for k in ("1.1", "2.1", "RubioS1", "Gentian")]
        == [1565, 6099, 22, 48],
        "registrations",
    )
    need(
        panel["RubioS1"] <= panel["1.1"] and panel["RubioS1"] - panel["2.1"] == {19924},
        "Rubiaceae registration",
    )
    hits = defaultdict(set)
    cells = []
    for q in sorted(tests):
        for name in ("1.1", "2.1", "RubioS1", "Gentian"):
            tally = [len(s & panel[name]) for s in axis[q]]
            missing = "".join(k for k, n in zip("XZYD", tally) if not n)
            if not missing:
                hits[name].add(q)
            cells.append(
                [q, next(iter(nodes[q])), tests[q], name, *tally, missing or "-"]
            )
    emit("coverage.tsv", "test node M_opposed source x z y d absent", cells, write)
    union = hits["1.1"] | hits["2.1"]
    inventory = []
    for node in sorted(set().union(*(nodes[q] for q in tests))):
        family = {t for t in tests if node in nodes[t]}
        all_scopes = {q for q in axis if node in nodes[q]}
        opp = sum(tests[q] for q in family)
        n11, n21, nrub = (len(family & hits[k]) for k in ("1.1", "2.1", "RubioS1"))
        total = len(union & family)
        covered = [
            sum(all(zone & panel[k] for zone in axis[t]) for t in all_scopes)
            for k in ("1.1", "2.1", "RubioS1", "Gentian")
        ]
        inventory.append(
            [node, len(family), opp, total, n11, n21, nrub, len(all_scopes), *covered]
        )
    inventory.sort(key=lambda r: (-r[2], -r[3], r[0]))
    emit(
        "priority.tsv",
        "node questions M_opposed either k11 k21 rubio g33_scopes g33_k11 g33_k21 g33_rubio g33_gentian",
        inventory,
        write,
    )
    need(len(union) == 42 and sum(tests[q] for q in union) == 25, "union")
    pilot = []
    for q in sorted(tests):
        for old in VERSIONS[:2]:
            seen = []
            for gene in GENES:
                common = (
                    present[old, gene] & present["3.0", gene] & present["4.0", gene]
                )
                if all(zone & common for zone in axis[q]):
                    seen.append(gene)
            pilot.append([q, old, len(seen), ",".join(seen) or "-"])
    emit("pilot.tsv", "test older_release loci available", pilot, write)
    reached = {q for q, v, n, s in pilot if n}
    missing = union - reached
    existing = defaultdict(set)
    for r in tsv(study / "g34/inputs/matched.tsv.gz"):
        if r["test"] in missing and int(r["n"]):
            existing[r["test"]].add(r["gene"])
    need(
        len(missing) == 4
        and set.intersection(*(existing[q] for q in missing)) == {EXTRA},
        "additional locus",
    )
    inverse = {i: k for k, i in lut.items()}
    certificates = []
    for q in sorted(union):
        if q in missing:
            g, v = EXTRA, "2.1"
        else:
            g, v = min(
                (gs.split(",")[0], old) for test, old, n, gs in pilot if test == q and n
            )
        overlap = present[v, g] & present["3.0", g] & present["4.0", g]
        areas = [z & overlap for z in axis[q]]
        need(all(areas), q)
        example = list(map(min, areas))
        certificates.append(
            [
                q,
                next(iter(nodes[q])),
                tests[q],
                v,
                g,
                *map(len, areas),
                *example,
                *(inverse[i] for i in example),
            ]
        )
    emit(
        "witnesses.tsv",
        "test node M_opposed release gene n_x n_z n_y n_d x z y d x_run z_run y_run d_run",
        certificates,
        write,
    )
    quartets = []
    for name, versions in (
        ("34", VERSIONS[2:]),
        ("134", ("1.1", "3.0", "4.0")),
        ("234", VERSIONS[1:]),
        ("1234", VERSIONS),
    ):
        total = 0
        for g in GENES:
            visible = set.intersection(*(present[v, g] for v in versions))
            sizes = [len(s & visible) for s in axis[TARGET]]
            count = sizes[0] if all(sizes) else 0
            total += count
            lost = set.union(*axis[TARGET]) - visible
            quartets.append((name, g, *sizes, count, serial(lost) or "-"))
        print(name, total)
    emit("joint.tsv", "releases gene x z y d quartets missing_left", quartets, write)
    print(
        "Non-grass G34 scopes visible in at least one older release",
        len(union),
        len(tests),
    )


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--root", type=Path, default=Path("."))
    cli.add_argument("--archive", type=Path)
    cli.add_argument("--trees", type=Path)
    cli.add_argument("--write", action="store_true")
    a = cli.parse_args()
    need(
        bool(a.archive) == bool(a.trees) and (a.archive or not a.write),
        "supply archived inputs and numeric data",
    )
    csv.field_size_limit(1 << 22)
    study = a.root / "study"
    roster, lut, axis, nodes, tests = inputs(study)
    panel = {
        s["source"][3:]: numbers(s["left"])
        for s in tsv(study / "hold34/matches.tsv.gz")
        if s["source"] in ("kew1.1", "kew2.1")
    }
    if a.archive:
        verified, present = extract(
            a.archive, a.trees, study, roster, lut, axis, a.write
        )
        for v, group in panel.items():
            need(group == verified[v], v)
        panel = verified
    else:
        for code, file in (("RubioS1", "rubio.tsv"), ("Gentian", "gentian.tsv")):
            tables = tsv(D / file)
            need(
                all(
                    lut.get(r["run"]) == (int(r["left"]) if r["left"] != "-" else None)
                    for r in tables
                ),
                file,
            )
            panel[code] = {int(r["left"]) for r in tables if r["left"] != "-"}
        present = {
            (r["release"], r["gene"]): numbers(r["left"])
            for r in tsv(D / "observed.tsv")
        }
        order = sorted(lut.values())
        full = {
            (r["release"], r["gene"]): {
                i for j, i in enumerate(order) if (int(r["roster_bits"], 16) >> j) & 1
            }
            for r in tsv(D / "masks.tsv")
        }
        need(
            len(full) == len(present) == 27
            and all(
                present[key] == s & set.union(*axis[TARGET]) for key, s in full.items()
            ),
            "focal masks",
        )
        present = full
    summarize(panel, present, axis, nodes, tests, a.write, study, lut)


if __name__ == "__main__":
    main()
