"""Audit recorded Maundia links in the repository, and optional original metadata."""

import argparse
import csv
import gzip
import io
import json
import re
import sys
from collections import Counter
from hashlib import sha256
from pathlib import Path
from xml.etree import ElementTree as ET
from zipfile import ZipFile

sys.path.insert(0, str(Path(__file__).resolve().parent))
from loci import (
    BASE,
    HOME,
    NEW,
    OLD,
    SPECIES,
    check_loci,
    leaves,
    read_gene_manifest,
    readtsv,
    require,
    write_or_verify,
)

RECORDS = {
    "tbm009128": ("nuclear", "s31015", 8777, 9238),
    "tbm014176": ("chen", "c22-maunchen", 66, 57),
    "tbm014955": ("kew4", "k4-s00043", 11708, 43),
}
UNIT = "tbu" + sha256("\0".join(sorted(RECORDS)).encode()).hexdigest()[:20]
K = "K001275069"


def tsv(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8-sig", newline="") as f:
        yield from csv.DictReader(f, delimiter="\t")


def one(values, context):
    rows = list(values)
    require(len(rows) == 1, (context, len(rows)))
    return rows[0]


def audit_repository(root, local, rebuild):
    catalog = json.loads(
        gzip.decompress((root / "site/data/catalog.json.gz").read_bytes())
    )["rows"]
    target = {s[0] for s in catalog if s[4] == SPECIES or NEW in str(s[10])}
    require(
        target == RECORDS.keys() and not any(OLD in str(s[10]) for s in catalog),
        "catalog",
    )
    study = root / "study"
    data = root / "data"
    incidence = study / "voucher2/incidence.tsv.gz"
    loc = study / "marine_inputs/locators.tsv"
    records = study / "registry/inputs/records.tsv.gz"
    for path, key, tag in [
        (records, "expanded", UNIT),
        (records, "previous", UNIT),
        (incidence, "expanded", "x86"),
        (incidence, "literal", "r87"),
    ]:
        require(
            sorted(x["record"] for x in tsv(path) if x[key] == tag) == sorted(target),
            key,
        )
    materials = [
        [
            "source",
            "record",
            "sample",
            "unit",
            "table_row",
            "tip",
            "kind",
            "identifier",
            "biosample",
            "voucher_status",
            "trait_donor",
        ]
    ]
    for rec, (source, sample, row_no, tip_no) in RECORDS.items():
        c = one((s for s in catalog if s[0] == rec), rec)
        require(c[1:5] == [sample, UNIT, source, SPECIES] and c[10] == NEW, rec)
        ref = one((s for s in tsv(incidence) if s["record"] == rec), rec)
        require(
            (ref["sample"], ref["study"], ref["tip"]) == (sample, source, str(tip_no)),
            rec,
        )
        locrow = one((s for s in tsv(loc) if s["record"] == rec), rec)
        mode = "author_sample" if source == "chen" else "shared_run"
        require(
            (locrow["row"], locrow["match"], locrow["donor"])
            == (str(row_no), mode, "tbm014176"),
            rec,
        )
        materials.append(
            [
                source,
                rec,
                sample,
                UNIT,
                row_no,
                tip_no,
                "run",
                c[10],
                "SAMN26138334",
                "no_voucher" if source == "chen" else "not_listed",
                locrow["donor"],
            ]
        )
        if not local:
            continue
        habitat = "zuntini" if source == "nuclear" else source
        h = one(
            (s for s in tsv(data / f"habitat/{habitat}.tsv") if s["sample"] == sample),
            rec,
        )
        require(
            h["match"] == mode
            and h["chen_sample"] == "c22-maunchen"
            and h["shared_run"] == ("" if source == "chen" else NEW)
            and h["author_form"] == h["fig2_form"]
            and bool(h["author_form"]),
            rec,
        )
        prefix = "kew4" if source == "kew4" else "genetic"
        f = data / prefix / f"{source}_samples.tsv.gz"
        orig = one((s for s in tsv(f) if s["scientific_name"] == SPECIES), rec)
        require(
            orig["sample"] == sample
            and int(orig.get("row", orig.get("manifest_row"))) == row_no,
            rec,
        )
        if source == "chen":
            require(
                orig["sample_code"] == "maunchen"
                and orig["data_source"] == "$" + NEW
                and orig["figure_position"] == "57"
                and "no voucher" in orig["voucher"],
                rec,
            )
        else:
            require(orig["accession"] == NEW and orig["voucher"] in {"", "-"}, rec)
    require(
        not any(s["record"] in target for s in tsv(study / "voucher2/changes.tsv")),
        "scope change",
    )
    materials.extend(
        [
            ["kew3", "", "", "", 6176, "", "run", OLD, "SAMEA6863580", K, ""],
            [
                "ppa2",
                "",
                "p21-s0215",
                "",
                4591,
                "",
                "code",
                "FC216_3",
                "",
                "Yi14538",
                "",
            ],
            ["li23", "", "li23-s32", "", 30, 32, "cngb", "N_001484967", "", "dash", ""],
        ]
    )
    write_or_verify("materials.tsv", materials, rebuild)
    if local:
        p = one(
            (
                s
                for s in tsv(data / "genetic/plastid_samples.tsv.gz")
                if s["scientific_name"] == SPECIES
            ),
            "PPA II",
        )
        require(
            (p["sample"], p["code"], p["table_row"])
            == ("p21-s0215", "FC216_3", "4591"),
            "PPA II",
        )
        p = one(
            (
                s
                for s in tsv(data / "li23/materials.tsv")
                if s["scientific_name"] == SPECIES
            ),
            "Li23",
        )
        require(
            [
                p[x]
                for x in ("sample", "accession", "s1_row", "figure_position", "voucher")
            ]
            == ["li23-s32", "N_001484967", "30", "32", "-"],
            "Li23",
        )
        p = one(
            (
                s
                for s in tsv(data / "registrations/additional.tsv.gz")
                if s["run_accession"] == NEW
            ),
            "ENA",
        )
        require(
            (p["sample_accession"], p["specimen_voucher"])
            == ("SAMN26138334", "no voucher"),
            "ENA",
        )
        print("historical .20 extracts OK")
    members = one(
        (s for s in tsv(study / "g28/results/units.tsv.gz") if s["unit"] == UNIT), UNIT
    )
    require(
        members["anchor"] == "tbm014955"
        and members["records"].split(",") == sorted(target),
        "G28",
    )
    for layer in ["working", "strict"]:
        for part, want in [("g27/g25", "tbm014955"), ("g28", UNIT)]:
            tips = [
                s["sample"]
                for s in tsv(study / f"{part}/results/{layer}.tsv.gz")
                if s["sample"] in target | {UNIT}
            ]
            require(tips == [want], part)
    row = one(
        (
            x
            for x in tsv(study / "g29/results/influences.tsv.gz")
            if (x["view"], x["unit"], x["model"])
            == ("g27_working", "tbm014955", "hard")
        ),
        "G29",
    )
    require(row["score"] == "4" and row["optima"] == "0,2,2|0,3,1|0,4,0", "G29")
    print("catalog, source extracts, registry, G27/G28, G29 locator", UNIT, "OK")


def sheet(book):
    with ZipFile(book) as z:
        strings = [
            "".join(c.itertext()) for c in ET.fromstring(z.read("xl/sharedStrings.xml"))
        ]
        for row in ET.fromstring(z.read("xl/worksheets/sheet1.xml")).findall(
            ".//{*}row"
        ):
            d = {}
            for c in row.findall("{*}c"):
                v = c.findtext("{*}v")
                if v is not None:
                    d[c.get("r").rstrip("0123456789")] = (
                        strings[int(v)] if c.get("t") == "s" else v
                    )
            yield int(row.attrib["r"]), d


def check_papers(originals):
    with ZipFile(originals / "Figures_tables_files.zip") as z:
        raw = z.read("Figures_tables_files/Supplementary_Tables.xlsx")
    with ZipFile(io.BytesIO(raw)) as z:
        require(
            OLD.encode() not in z.read("xl/sharedStrings.xml"), "Z24 shared strings"
        )
    i, z = one(
        (
            (i, x)
            for i, x in sheet(io.BytesIO(raw))
            if x.get("U") == NEW or x.get("J") == SPECIES
        ),
        "Z24",
    )
    require(
        i == 8777
        and [z.get(k) for k in "AJU"] == ["s31015", SPECIES, NEW]
        and not z.get("P")
        and not z.get("Q"),
        "Z24",
    )
    i, p = one(
        ((i, x) for i, x in sheet(originals / "li1_ESM.xlsx") if x.get("E") == SPECIES),
        "PPA II",
    )
    require(
        i == 4591 and [p.get(k) for k in "GHI"] == ["FC216_3", "PPA I", "Yi14538"],
        "PPA II",
    )
    c = dict(sheet(originals / "chen.xlsx"))
    i, b = one(
        (
            (i, x)
            for i, x in c.items()
            if x.get("D") == "maunchen" or x.get("H") == "$" + NEW
        ),
        "Chen",
    )
    require(
        i == 66
        and b["B"].startswith(SPECIES + " ")
        and "no voucher" in b["E"]
        and b["H"] == "$" + NEW
        and b["D"] == "maunchen"
        and "New South Wales" in b["F"]
        and any("$Generated in this study" in v for v in c[108].values()),
        "Chen",
    )
    print("Z24, Chen, PPA II metadata OK")


def archive_checks(folder, rebuild):
    with ZipFile(folder / "li23.docx") as z:
        doc = ET.fromstring(z.read("word/document.xml"))
    rows = [
        ["".join(cell.itertext()) for cell in row.findall("{*}tc")]
        for row in doc.findall(".//{*}tr")
    ][1:]
    require(
        len(rows) == 41
        and rows[29][1:3] == [SPECIES, "N_001484967"]
        and rows[29][4] == "-"
        and "New South Wales" in rows[29][3],
        "Li23",
    )
    require(
        "CNP0003742" in "".join(ET.parse(folder / "li23.xml").getroot().itertext()),
        "Li23 project",
    )
    require(
        "Supplementary Fig. S2"
        in "".join(ET.parse(folder / "baker.xml").getroot().itertext()),
        "Baker",
    )
    for acc, project, sample, second, alias in [
        (OLD, "PRJEB38536", "SAMEA6863580", "ERS4591157", "PAFTOL_Sample_002748"),
        (NEW, "PRJNA809041", "SAMN26138334", "SRS12104959", "maunchen"),
    ]:
        report = one(tsv(folder / f"{acc}.tsv"), acc)
        require(
            [
                report[k]
                for k in [
                    "run_accession",
                    "study_accession",
                    "sample_accession",
                    "secondary_sample_accession",
                    "scientific_name",
                ]
            ]
            == [acc, project, sample, second, SPECIES],
            acc,
        )
        root = ET.parse(folder / f"{sample}.xml")
        node = root.find(".//SAMPLE")
        require(
            node.get("accession") == sample
            and node.get("alias") == alias
            and node.findtext(".//TAXON_ID") == "871927"
            and node.findtext(".//SCIENTIFIC_NAME") == SPECIES,
            sample,
        )
        info = {
            p.findtext("TAG"): p.findtext("VALUE")
            for p in node.iter("SAMPLE_ATTRIBUTE")
        }
        if acc == OLD:
            require(
                info["collectorNo"] == "20053"
                and info["bio_material"] == K
                and info["collection_date"] == "2003"
                and info["isolation_source"].endswith(":" + K),
                sample,
            )
        else:
            require(
                info["collection_date"] == "2016-04"
                and info["specimen_voucher"] == "no voucher",
                sample,
            )
    require(
        sorted(x["run_accession"] for x in tsv(folder / "taxon.read_run"))
        == [OLD, NEW],
        "tax_eq(871927) snapshot",
    )
    agreed = set()
    for gid, barcode in [
        (1830963345, K),
        (2418518248, "BRI AQ0174094"),
        (2828504413, "CANB 264769.1"),
    ]:
        g = {
            k.split("/")[-1]: v
            for k, v in json.loads((folder / f"v{gid}.json").read_bytes()).items()
        }
        require(
            g["catalogNumber"] == barcode
            and g["recordNumber"] == "20053"
            and g["scientificName"] == SPECIES,
            gid,
        )
        # Compare only a non-empty normalized key, without storing names.
        agreed.add(re.sub("[^a-z]", "", g["recordedBy"].lower()))
        if barcode == K:
            require(g["institutionCode"] == "K" and not g.get("eventDate"), gid)
        if gid == 2418518248:
            require(g["eventDate"] == "1956-11-16", gid)
    require(len(agreed) == 1 and "" not in agreed, "recordedBy comparison")
    genes = read_gene_manifest(folder / "k3-manifest")
    require(
        genes
        == read_gene_manifest(folder / "k4-manifest")
        == set(re.findall(r'href="(\d+)\.tree"', (folder / "k3-index").read_text())),
        "Gene_ID",
    )
    table = [
        [
            "release",
            "sequence_rows",
            "species_tips",
            "target_run",
            "sequence_line",
            "specimen_row",
            "specimen_id",
            "full_label_count",
            "deleted_line",
            "reason",
        ]
    ]
    for v in ["0.1", "1.0", "1.1", "2.0", "2.1", "3.0", "4.0"]:
        path = folder / f"k{v}.tree"
        runs = readtsv(folder / f"k{v}-sequence_manifest.txt")
        spec = "species" if v == "0.1" else "specimen"
        sheets = readtsv(folder / f"k{v}-{spec}_manifest.txt")
        ids = [s.get("Sequence_ID", s.get("Accession")).strip() for s in runs]
        found = [(i, x) for i, x in enumerate(ids, 2) if x in (OLD, NEW)]
        require(
            {x for i, x in found}
            == ({OLD, NEW} if v == "3.0" else {NEW} if v == "4.0" else {OLD}),
            v,
        )
        require(
            [i for i, s in enumerate(runs, 2) if s["Species_name"] == SPECIES]
            == [i for i, x in found],
            v,
        )
        require(
            len(found)
            == len({x for i, x in found})
            == sum(s["Species_name"] == SPECIES for s in sheets),
            v,
        )
        if v != "0.1":
            labels = leaves(path.read_bytes())
            require(
                Counter({BASE + x: 1 for i, x in found})
                == Counter(
                    {
                        s: n
                        for s, n in labels.items()
                        if re.search("Maundia|ERR4180185|SRR18139173", s)
                    }
                ),
                v,
            )
            removed = [
                (i, s)
                for i, s in enumerate(tsv(folder / f"k{v}-deleted_sequences.txt"), 2)
                if s["Sequence_ID"] in {OLD, NEW}
            ]
            require(len(removed) == int(v == "4.0"), v)
            if v == "3.0":
                require(
                    set(labels.values()) == {1}
                    and len(labels) == len(ids) == len(set(ids)) == 10709,
                    v,
                )
                suffix = set(ids)
                found_ids = Counter()
                exceptions = []
                for label in labels:
                    options = [
                        label[j + 1 :]
                        for j, c in enumerate(label)
                        if c == "_" and label[j + 1 :] in suffix
                    ]
                    if len(options) == 1:
                        found_ids.update(options)
                    else:
                        exceptions.append(label)
                require(
                    len(found_ids) == 10708
                    and set(found_ids.values()) == {1}
                    and suffix - set(found_ids) == {"80047"}
                    and exceptions
                    == ["Asterales_Asteraceae_Cremnothamnus_thomsonii_" + "80047" * 8],
                    v,
                )
        n = sum(labels.values()) if v != "0.1" else ""
        for seqline, accession in found:
            # Match the barcode from ENA to the specimen table, never assume a row join.
            barcode = K if accession == OLD else "-"
            specline = one(
                (
                    i
                    for i, s in enumerate(sheets, 2)
                    if s["Species_name"] == SPECIES and s["Specimen_ID"] == barcode
                ),
                v,
            )
            table.append(
                [
                    v,
                    len(ids),
                    n,
                    accession,
                    seqline,
                    specline,
                    barcode,
                    labels[BASE + accession] if v != "0.1" else "",
                    "",
                    "",
                ]
            )
        if v == "4.0":
            i, r = removed[0]
            require(
                [
                    r[k]
                    for k in [
                        "Sequence_ID",
                        "Release_first_included",
                        "Release_deleted",
                        "Deletion_reason",
                    ]
                ]
                == [OLD, "0.1", "4.0", "Other"],
                v,
            )
            table.append(
                [
                    v,
                    len(ids),
                    n,
                    OLD,
                    "",
                    "",
                    "",
                    labels[BASE + OLD],
                    i,
                    r["Deletion_reason"],
                ]
            )
    write_or_verify("kew.tsv", table, rebuild)
    print("Kew release metadata, ENA, GBIF, Li23 OK")


def originals_inputs(name, folder):
    for row in readtsv(HOME / "sources.tsv"):
        if row["set"] != name:
            continue
        f = folder / row["path"]
        require(sha256(f.read_bytes()).hexdigest() == row["sha256"], str(f.name))


def recorded():
    rows = readtsv(HOME / "loci.tsv")
    ids = {r["gene"] for r in rows}
    tally = Counter((int(r[OLD]), int(r[NEW])) for r in rows)
    require(
        len(rows) == len(ids) == 353
        and tally == {(0, 0): 19, (1, 0): 2, (0, 1): 266, (1, 1): 66},
        "loci.tsv",
    )
    require(
        sorted(r["gene"] for r in rows if r[OLD] == "1" and r[NEW] == "0")
        == ["6660", "7583"],
        "old only",
    )
    require(
        sum(int(r["leaves"]) for r in rows) == 2912295
        and all(
            r["unique"] == r["leaves"] and r["outside_species_tree"] == "0"
            for r in rows
        ),
        "labels",
    )
    print("cached counts (ERR4180185, SRR18139173)", dict(sorted(tally.items())))


def main():
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument("--local", action="store_true")
    args.add_argument("--root", type=Path, default=Path("."))
    args.add_argument("--papers", type=Path)
    args.add_argument("--archive", type=Path)
    args.add_argument("--kew3", type=Path)
    args.add_argument("--rebuild", action="store_true")
    a = args.parse_args()
    audit_repository(a.root, a.local, a.rebuild)
    if a.papers:
        originals_inputs("papers", a.papers)
        check_papers(a.papers)
    if a.archive:
        originals_inputs("archive", a.archive)
        archive_checks(a.archive, a.rebuild)
    if a.kew3:
        check_loci(a.kew3, a.rebuild)
    recorded()


if __name__ == "__main__":
    main()
