"""G80. Verify material links offline; never update the marine state from a name."""

import argparse
import csv
import gzip
import json
import sys
from hashlib import sha256
from pathlib import Path
from xml.etree import ElementTree as ET
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT))
from study.marine_inputs.inputs import check, sheet
from tibo.systematics import rows, tsv


def archive():
    labels = {r["record"]: r for r in rows(ROOT / "study/marine_inputs/locators.tsv")}
    material = {r["record"]: r for r in rows(ROOT / "study/g58/results/materials.tsv.gz")}
    z, c = material["tbm000134"], material["tbm014217"]
    check(
        (z["unit"], z["tip"], z["sample"], z["source"])
        == ("tbu826cec639b765995bbb1", "9252", "s01033", "ERR4180097"),
        "Z24",
    )
    check(c["unit"] != z["unit"] and c["sample"] == "c22-zmarina324" and not c["source"], "Chen")
    check(
        (labels["tbm000134"]["row"], labels["tbm014217"]["row"]) == ("8793", "47"), "sheet locators"
    )
    for name in ("tbm000134", "tbm014968"):
        check(
            (labels[name]["match"], labels[name]["donor"]) == ("same_name", "tbm014217"),
            "coding route",
        )
    with gzip.open(ROOT / "site/data/catalog.json.gz") as f:
        cat = {r[0]: r for r in json.load(f)["rows"]}
    check(cat["tbm014968"][10] == "GCA_001185155.1", "Kew4")
    check(
        len({cat[k][2] for k in ("tbm014968", "tbm000134", "tbm014217")}) == 3, "material collapse"
    )
    return [
        {
            "record": k,
            "unit": cat[k][2],
            "sample": cat[k][1],
            "source": cat[k][10] or "",
            "row": labels[k]["row"],
            "match": labels[k]["match"],
            "donor": labels[k]["donor"],
        }
        for k in ("tbm000134", "tbm014217", "tbm014968")
    ]


def attributes(s):
    return {r.findtext("TAG"): r.findtext("VALUE") for r in s.findall(".//SAMPLE_ATTRIBUTE")}


def validate(files):
    raw = files.__getitem__
    z = sheet(raw("z24.xlsx"), "AJPQRSTU")
    check([k for k, r in z.items() if r.get("U") == "ERR4180097"] == ["8793"], "unique run")
    check(
        [k for k, r in z.items() if r.get("R") == "Kew DNA Bank (4968)"] == ["8793"], "unique bank"
    )
    check(
        tuple(z["8793"][j] for j in "AJPQRSU")
        == (
            "s01033",
            "Zostera marina",
            "Savolainen, V. 98/3",
            "K",
            "Kew DNA Bank (4968)",
            "France",
            "ERR4180097",
        ),
        "Z24 origin",
    )
    c = sheet(raw("chen.xlsx"), "BCDEFGH")["47"]
    check(
        (c["C"], c["D"], c["E"], c["F"]) == ("Marine", "zmarina324", "NA", "NA")
        and "Phytozome" in c["H"]
        and "v2.2" in c["H"],
        "donor",
    )
    lines = []
    for ver in ("1.1", "2.1", "3.0", "4.0"):

        def item(kind, ver=ver):
            r = raw(f"k{ver}-{kind}_manifest.txt").decode().splitlines()
            matches = [
                (j, d)
                for j, d in enumerate(csv.DictReader(r, delimiter="\t"), 2)
                if d["Species_name"] == "Zostera marina"
            ]
            check(len(matches) == 1, "ambiguous Kew candidate")
            return matches[0]

        a, x = item("sequence")
        b, y = item("specimen")
        expected = "ERR4180097" if ver != "4.0" else "GCA_001185155.1"
        check(x["Sequence_ID"] == expected, "sequence")
        check(
            y["Specimen_ID"] == "-" and y["Collection_ID"] == ("-" if ver == "4.0" else "K"),
            "collection",
        )
        check(
            y["Voucher_information"]
            == {"1.1": "VS98/3", "4.0": "-"}.get(ver, "Savolainen, V. 98/3"),
            "voucher",
        )
        lines.append(
            {
                "version": ver,
                "sequence_row": a,
                "specimen_row": b,
                "source": expected,
                "voucher": y["Voucher_information"],
            }
        )
    check(tsv(lines) == (HERE / "registers.tsv").read_text(), "Kew rows")
    run = ET.fromstring(raw("ERR4180097.xml")).find("RUN")
    experiment = ET.fromstring(raw("ERX4143521.xml")).find("EXPERIMENT")
    check(
        run.get("accession") == "ERR4180097"
        and run.find("EXPERIMENT_REF").get("accession")
        == experiment.get("accession")
        == "ERX4143521",
        "experiment",
    )
    descriptor = experiment.find(".//SAMPLE_DESCRIPTOR")
    check(
        descriptor.get("accession") == "ERS4591070"
        and descriptor.findtext("IDENTIFIERS/EXTERNAL_ID") == "SAMEA6863493",
        "sample",
    )
    for k in ("ERS4591070", "SAMEA6863493"):
        specimen = ET.fromstring(raw(k + ".xml")).find("SAMPLE")
        fields = attributes(specimen)
        check(
            specimen.get("accession") == "SAMEA6863493"
            and specimen.findtext("IDENTIFIERS/SECONDARY_ID") == "ERS4591070",
            "ENA alias",
        )
        check(
            fields["specimen_voucher"] == "Savolainen, V. - VS98/3 (K )"
            and fields["collected_by"] == "Savolainen, V.",
            "voucher",
        )
        check(
            not {k.lower() for k in fields}
            & {
                "habitat",
                "life_form",
                "environment",
                "isolation_source",
                "salinity",
                "geo_loc_name",
                "lat_lon",
            },
            "review updated fields",
        )
    assembly = ET.fromstring(raw("assembly.xml")).find("ASSEMBLY")
    sample = ET.fromstring(raw("SAMN00991190.raw")).find("SAMPLE")
    check(
        assembly.get("accession") == "GCA_001185155.1"
        and assembly.findtext("SAMPLE_REF/IDENTIFIERS/PRIMARY_ID")
        == sample.get("accession")
        == "SAMN00991190",
        "assembly source",
    )
    check(
        attributes(sample)["geo_loc_name"] == "Finland"
        and attributes(sample)["collected_by"] not in ("", "Savolainen, V."),
        "other provenance",
    )
    occ = json.loads(raw("4527476640.raw"))
    check(
        occ["basisOfRecord"] == "MATERIAL_CITATION"
        and occ["occurrenceID"] == "s01033"
        and occ["recordNumber"] == "98/3"
        and occ["country"] == "France"
        and occ["associatedSequences"].endswith("/ERR4180097"),
        "GBIF citation",
    )
    check(json.loads(raw(occ["datasetKey"] + ".raw"))["doi"] == "10.15468/4njn8b", "dataset")
    other = json.loads(raw("2428981450.raw"))
    check(
        other["basisOfRecord"] == "PRESERVED_SPECIMEN"
        and other["catalogNumber"] == "34448"
        and not any(other.get(f) for f in ("recordNumber", "associatedSequences", "recordedBy")),
        "other record",
    )
    for citation in (occ, other):
        check(
            citation["institutionCode"] == "K"
            and not citation.get("habitat")
            and citation["license"].endswith("/by/4.0/legalcode"),
            "GBIF record fields",
        )
    check(other["datasetKey"] == "1d31211e-350e-492a-a597-34d24bbc1769", "Kew economic botany")
    for j, keys in enumerate(([4527476640], [2428981450, 4527476640], [4527476640], []), 1):
        data = json.loads(raw(f"gbif{j}.json"))
        check(
            data["endOfRecords"] and sorted(r["key"] for r in data["results"]) == sorted(keys),
            "GBIF coverage",
        )
    check(
        b"Zostera marina" in raw("seagrass.html")
        and b"primary type of seagrass" in raw("seagrass.html"),
        "NOAA species context",
    )


def originals(path, strict=False):
    data = {}
    for s in rows(HERE / "sources.tsv"):
        name = s["file"]
        if name == "z24.xlsx":
            with ZipFile(path / "Figures_tables_files.zip") as z:
                body = z.read(s["member"])
        elif name == "chen.xlsx" and not (path / name).is_file():
            with ZipFile(path / "chen.zip") as z:
                body = z.read(s["member"])
        else:
            body = (path / name).read_bytes()
        if sha256(body).hexdigest() != s["sha256"]:
            check(not strict and s["kind"] == "live", "unexpected change " + name)
            print("Changed response; testing selected fields only:", name)
        data[name] = body
    validate(data)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--originals", type=Path)
    p.add_argument("--strict", action="store_true")
    args = p.parse_args()
    check(tsv(archive()) == (HERE / "records.tsv").read_text(), "archived links")
    if args.originals:
        originals(args.originals, args.strict)
    print("G80 original fields verified" if args.originals else "G80 archived links only")
