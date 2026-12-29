"""G104. Check BYQM metadata, volume controls and the pre-existing G59 comparison."""

import argparse
import csv
import json
import sys
from decimal import Decimal
from hashlib import sha256
from pathlib import Path
from xml.etree import ElementTree as ET

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT))
from study.marine_inputs.inputs import check, sheet
from tibo.systematics import rows


def audit():
    for filename, digest in json.loads((HERE / "results/manifest.json").read_text()).items():
        check(sha256((HERE / "results" / filename).read_bytes()).hexdigest() == digest, "digest")
    identity = next(
        r for r in rows(HERE.parent / "g89/results/links.tsv") if r["record"] == "tbm014287"
    )
    check(
        identity["source"] == "ERS1829767" and identity["sample"] == "SAMEA104170749", "G89 sample"
    )
    mapping = {
        r["k3"]: r["g10"]
        for r in rows(HERE.parent / "g95/results/references.tsv")
        if r["arm"] == "R"
    }
    old = {
        (r["locus"], r["r"]): r
        for r in rows(HERE.parent / "g59/counts/ledger.tsv.gz")
        if r["position"] != "-1" and r["c"] == "41"
    }
    count = measured = 0
    for r in rows(HERE.parent / "g101/results/calls.tsv"):
        if r["e"] == "8086":
            x = old.pop((r["locus"], mapping[r["R"]]))
            check(
                (x["x2"].strip("-."), x["x3"].strip("-.")) == (r["old"], r["new"]),
                "historical calls",
            )
            count += 1
            measured += int(bool(r["old"] and r["new"]))
    check((count, measured) == (1412, 135) and not old, "G59 coverage")
    if __name__ == "__main__":
        print("G89 and G59 overlap verified")


def originals(path, strict=True):
    data = {}
    for r in rows(HERE / "results/sources.tsv"):
        raw = (path / r["file"]).read_bytes()
        if sha256(raw).hexdigest() != r["sha256"]:
            check(not strict and r["kind"] == "live", "changed " + r["file"])
            print("Updated response", r["file"])
        data[r["file"]] = raw
    sample = ET.fromstring(data["ERS1829767.xml"]).find("SAMPLE")
    run = ET.fromstring(data["ERR2040705.xml"]).find("RUN")
    check(
        sample.get("alias") == "BYQM"
        and sample.findtext("IDENTIFIERS/SECONDARY_ID") == "ERS1829767",
        "alias",
    )
    check(
        {v.get("filename").split("/")[-1].split(".")[0] for v in run.findall(".//FILE")}
        == {"BYQM-read_1", "BYQM-read_2"},
        "metadata filenames",
    )
    for version in ("2.1", "3.0"):
        items = csv.DictReader(
            data["k" + version + "-sequence_manifest.txt"].decode().splitlines(), delimiter="\t"
        )
        selected = [v for v in items if v["Sequence_ID"] == "BYQM"]
        check(
            len(selected) == 1
            and selected[0]["Sequence_type"] == "Transcript"
            and selected[0]["Repository_name"] == "oneKP",
            "Kew version",
        )
    tables = {
        k[:-4]: list(csv.DictReader(v.decode().splitlines(), delimiter="\t"))
        for k, v in data.items()
        if k.endswith(".tsv")
    }
    for k, group in tables.items():
        summary = next(r for r in rows(HERE / "results/reports.tsv") if r["query"] == k)
        matches = [
            r
            for r in group
            if r["sample_alias"] == "BYQM"
            or r["secondary_sample_accession"] == "ERS1829767"
            or r["sample_accession"] == "SAMEA104170749"
        ]
        check(
            (len(group), len(matches)) == (int(summary["records"]), int(summary["hits"])),
            "search coverage",
        )
        check(all(r == tables["alias"][0] for r in matches), "ambiguous match")
    check(
        {tuple(r.values()) for r in tables["PRJEB4921"]}
        == {tuple(r.values()) for r in tables["PRJEB4922"]},
        "project nesting",
    )
    check(
        len({r["run_accession"] for group in tables.values() for r in group}) == 1359,
        "duplicate count",
    )
    source = tables["PRJEB21674"]
    index = {(r["sample_alias"], r["secondary_sample_accession"]): r for r in source}
    check(
        len(index) == len({r["sample_alias"] for r in source}) == len(source) == 1179,
        "sample indexing",
    )
    x = sheet(data["onekp.xlsx"], "BCDEF")
    check(
        x["498"]["B"] == "BYQM" and x["498"]["F"] == "27682" and x["498"]["E"] == "ERS1829767",
        "BYQM",
    )
    pairs = []
    for j, v in x.items():
        key = v.get("B"), v.get("E")
        if key in index:
            delta = round(Decimal(v["D"]) * 10**9) - int(index[key]["base_count"])
            pairs.append((j, delta))
    check(
        len(pairs) == 948 and [(j, d) for j, d in pairs if d] == [("1148", 180)],
        "project calibration",
    )
    check(
        sum(r["base_count"] == "2243833740" for r in source) == 1
        and len({r["base_count"] for r in source}) < 1179,
        "volume not unique in general",
    )
    for r in rows(HERE / "results/samples.tsv"):
        v = x[r["row"]]
        lookup = v["B"], v.get("E")
        check(r["alias"] == v["B"] and r["sample"] == (v.get("E") or ""), "supplement")
        if r["run"]:
            check(
                r["run"] == index[lookup]["run_accession"] and (r["row"], 0) in pairs, "panel link"
            )
        else:
            check(not v.get("E") and lookup not in index, "unknown")
    print("G104 project controls and BYQM metadata verified")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--originals", type=Path)
    p.add_argument("--allow-updates", action="store_true")
    args = p.parse_args()
    audit()
    if args.originals:
        originals(args.originals, not args.allow_updates)
