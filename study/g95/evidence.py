"""Verify G95 ENA accession chain without transmitting raw records."""

import argparse
import gzip
import json
import sys
from hashlib import sha256
from pathlib import Path
from xml.etree import ElementTree as ET

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
from study.g80.verify import attributes
from tibo.systematics import ensure, rows


def verify(path=None, strict=True):
    base = HERE / "evidence"
    samples = list(rows(base / "materials.tsv"))
    ensure(len(samples) == 7 and len({r["sample"] for r in samples}) == 7, "accessions")
    with gzip.open(HERE.parents[1] / "site/data/catalog.json.gz") as f:
        cat = json.load(f)["rows"]
    ensure(
        all(not any(k in (r[10] or "") for k in ("ERR4179985", "ERR4180185")) for r in cat),
        "possible prior linkage",
    )
    ref = {r["k3"]: r for r in rows(HERE / "results/references.tsv")}
    for r in samples:
        if r["k3"]:
            ensure(r["run"] == ref[r["k3"]]["source"], "run")
        else:
            ensure(any(v[10] == r["run"] and v[3] == "chen" for v in cat), "Chen control")
    if path is None:
        return
    raw = {}
    for r in rows(base / "sources.tsv"):
        data = (path / r["file"]).read_bytes()
        if sha256(data).hexdigest() != r["sha256"]:
            ensure(not strict, "updated ENA " + r["file"])
            print("Changed response", r["file"])
        raw[r["file"][:-4]] = ET.fromstring(data)
    for r in samples:
        run = raw[r["run"]].find("RUN")
        exp = raw[r["experiment"]].find("EXPERIMENT")
        desc = raw[r["alias"]].find("SAMPLE")
        ensure(
            run.get("accession") == r["run"]
            and run.find("EXPERIMENT_REF").get("accession")
            == exp.get("accession")
            == r["experiment"],
            "run experiment",
        )
        ensure(
            exp.find(".//SAMPLE_DESCRIPTOR").get("accession") == r["alias"]
            and desc.get("accession") == r["sample"],
            "sample",
        )
        fields = attributes(desc)
        if r["date"]:
            ensure(fields["collection_date"] == r["date"], "date")
        if r["voucher"]:
            ensure(r["voucher"] in fields["specimen_voucher"], "voucher")
        else:
            ensure(not fields.get("specimen_voucher"), "review new voucher")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--ena", type=Path)
    p.add_argument("--allow-updates", action="store_true")
    args = p.parse_args()
    verify(args.ena, not args.allow_updates)
    print("G95 evidence verified" if args.ena else "G95 archived links verified")
