"""G89. Join record references offline and optionally inspect ENA and release metadata."""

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
from study.g80.verify import attributes
from study.marine_inputs.inputs import check, sheet
from tibo.joint_withdrawal import inputs
from tibo.marine_joint_local import reload_domains
from tibo.systematics import rows


def archive():
    d = dict(reload_domains())
    with gzip.open(ROOT / "site/data/catalog.json.gz") as f:
        cat = {r[0]: r for r in json.load(f)["rows"]}
    expected = {r["record"]: r for r in rows(ROOT / "study/marine_inputs/locators.tsv")}
    identities = {r["record"]: r for r in rows(HERE / "results/links.tsv")}
    block = "b71926ba5ab2ff614e9e9"
    for r in identities.values():
        k = r["record"]
        check((r["unit"], r["source"]) == (cat[k][2], cat[k][10]), "catalog")
        check(
            (r["match"], r["donor"]) == (expected[k]["match"], expected[k]["donor"]),
            "coding provenance",
        )
        for tag in ("d4", "d5"):
            if r["role"] == "anchor":
                check(
                    d[tag].anchors[r["unit"]] == "i10-n00092"
                    and r["sample"] != identities[r["donor"]]["sample"],
                    "anchor",
                )
            else:
                check(r["unit"] in d[tag].blocks[block], "donor")
    check(len(identities) == 6 and len({r["sample"] for r in identities.values()}) == 4, "cohort")
    for name in ("effects", "votes", "states"):
        items = [
            r
            for r in inputs(69, name + ".tsv.gz", "witness")
            if r["layer"] == "strict" and r["node"] == "i10-n00092"
        ]
        check(len(items) == {"effects": 2, "votes": 6, "states": 8}[name], "G69 coverage")
        if name == "votes":
            for r in items:
                check(
                    r["unit"] == identities[r["record"]]["unit"]
                    and r["vote"] == "C"
                    and r["after"] == "missing"
                    and r["block"] == block,
                    "G69 votes",
                )
        if name == "effects":
            for r in items:
                check(
                    r["block"] == block
                    and set(r["units"].split(",")) == set(d["d4"].blocks[block]),
                    "G69 effects",
                )
        if name == "states":
            for r in items:
                check(
                    (r["min_units"], r["max_units"]) == ("32" if r["step"] == "5" else "34", "34"),
                    "bounds",
                )
    return identities


def validate(path, originals, strict):
    raw = {}
    for r in rows(HERE / "results/sources.tsv"):
        body = (path / r["file"]).read_bytes()
        if sha256(body).hexdigest() != r["sha256"]:
            check(not strict, "ENA digest")
            print("Changed response", r["file"])
        raw[r["file"][:-4]] = ET.fromstring(body)
    for r in rows(HERE / "results/links.tsv"):
        src = r["source"]
        if r["experiment"]:
            check(
                raw[src].find(".//EXPERIMENT_REF").get("accession") == r["experiment"], "experiment"
            )
            check(
                raw[r["experiment"]].find(".//SAMPLE_DESCRIPTOR").get("accession") == r["alias"],
                "descriptor",
            )
        elif src.startswith("GCA"):
            check(
                raw[src].findtext(".//SAMPLE_REF/IDENTIFIERS/PRIMARY_ID") == r["alias"], "assembly"
            )
        else:
            check(src == r["alias"], "OneKP")
        obj = raw[r["alias"]].find("SAMPLE")
        check(obj.get("accession") == r["sample"], "sample")
    attrs = {
        k: attributes(raw[k].find("SAMPLE"))
        for k in ("ERS1829767", "SRS1348069", "SRS19095894", "SAMN38298078")
    }
    check(
        "WB2/WB30" in attrs["ERS1829767"]["source_mat_id"]
        and attrs["ERS1829767"]["ENA-FIRST-PUBLIC"].startswith("2017"),
        "2017 material",
    )
    check(attrs["SRS19095894"]["collection_date"] == "2020-03", "later collection")
    check(
        attrs["SRS1348069"]["geo_loc_name"].startswith("France")
        and attrs["SAMN38298078"]["geo_loc_name"].startswith("Italy"),
        "locations",
    )
    check(
        attrs["SAMN38298078"]["cultivar"] == "Po_2" and attrs["SAMN38298078"]["biome"] == "missing",
        "assembly fields",
    )
    if originals:

        def body(k):
            row = next(r for r in rows(HERE.parent / "g80/sources.tsv") if r["file"] == k)
            if k == "chen.xlsx":
                with ZipFile(originals / "chen.zip") as z:
                    b = z.read(row["member"])
            else:
                b = (originals / k).read_bytes()
            check(sha256(b).hexdigest() == row["sha256"], "release digest")
            return b

        c = sheet(body("chen.xlsx"), "BDH")
        check((c["65"]["H"], c["64"]["H"]) == ("ERR2040705", "SRR3289754"), "Chen")
        for kind in ("sequence", "specimen"):
            items = {
                j: r
                for j, r in enumerate(
                    csv.DictReader(
                        body("k4.0-" + kind + "_manifest.txt").decode().splitlines(), delimiter="\t"
                    ),
                    2,
                )
                if r["Species_name"].startswith("Posidonia ")
            }
            check(list(items) == [15410, 15411], "Kew row")
            if kind == "sequence":
                check(
                    [r["Sequence_ID"] for r in items.values()]
                    == ["SRR26314229", "GCA_037176725.1"],
                    "Kew IDs",
                )
            else:
                check(
                    all(
                        r["Specimen_ID"] == r["Voucher_information"] == "-" for r in items.values()
                    ),
                    "Kew vouchers",
                )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--ena", type=Path)
    p.add_argument("--g80", type=Path)
    p.add_argument("--strict", action="store_true")
    args = p.parse_args()
    if args.g80 and not args.ena:
        p.error("--g80 requires --ena")
    archive()
    if args.ena:
        validate(args.ena, args.g80, args.strict)
    print("verified G89", bool(args.ena), bool(args.g80))
