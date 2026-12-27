"""Trace Kew 4.0 material 17018 and its two neighbourhoods using metadata only.

No sequences, read files or experimental records are fetched. Network use is
opt-in. The default action compares the local cache with the published audit.
"""
import argparse
from collections import Counter
import csv
import gzip
import hashlib
import io
import json
from pathlib import Path
import subprocess
from urllib.parse import urlencode
from xml.etree import ElementTree
from zipfile import ZipFile

if __package__:
    from .extract_names import select
else:
    from extract_names import select

ROOT = Path(__file__).resolve().parents[1]
K4 = ROOT / "data/kew4"
DOC = ROOT / "docs/research"
TARGETS = {1218, 1576, *range(17018, 17059)}
FIELDS = "run_accession,study_accession,sample_accession,secondary_sample_accession,experiment_accession,scientific_name,tax_id,sample_alias,sample_title"
ENA = "https://www.ebi.ac.uk/ena/portal/api/"
OCCURRENCES = {"verbatim.json": "4519396185", "us.json": "1319362547", "u.json": "2517177474"}
WCVP = "d32ea2b3a85e489b14e83bcc9eae7274532e1d113753f7be290d4b2dfde573fa"


def check(test, why):
    if not test:
        raise ValueError(why)


def cached(folder, name, url, fetch):
    path = folder / name
    if fetch and not path.exists():
        folder.mkdir(parents=True, exist_ok=True)
        data = subprocess.check_output(["curl", "-q", "-fsSL", "--max-time", "60", url])
        with path.open("xb") as out:
            out.write(data)
    return path.read_bytes()


def rows(blob):
    return list(csv.DictReader(io.StringIO(blob.decode("utf-8-sig")), delimiter="\t"))


def local(path):
    with gzip.open(path, "rb") as f:
        return rows(f.read())


def names(path):
    check(hashlib.sha256(path.read_bytes()).hexdigest() == WCVP, "Expected WCVP v16")
    # Include both names of the ambiguous ENA homonym, without choosing an author.
    keys = {"Pagothyra maculata", "Paradrymonia maculata", "Episcia maculata",
            "Huntleya meleagris", "Nohawilliamsia pirarensis",
            "Alloplectus cristatus", "Crantzia cristata",
            "Chrysothemis melittifolia", "Nautilocalyx melittifolius",
            "Alloplectus calochlamys", "Cobananthus calochlamys"}
    columns = ("plant_name_id", "ipni_id", "taxon_name", "taxon_authors", "taxon_status",
               "accepted_plant_name_id", "basionym_plant_name_id", "first_published", "family")
    with ZipFile(path) as archive:
        records = list(select(archive, keys, "taxon_name"))
        missing = {r["accepted_plant_name_id"] for r in records} - {r["plant_name_id"] for r in records}
        records += list(select(archive, missing, "plant_name_id"))
    check({r["taxon_name"] for r in records} >= keys, "Missing WCVP name")
    check({r["accepted_plant_name_id"] for r in records if r["taxon_name"].endswith(" maculata")}
          == {"2997538"}, "Changed name links")
    return [{k: r[k] for k in columns} for r in sorted(records, key=lambda r: int(r["plant_name_id"]))]


def specimens(folder, fetch):
    data = []
    for filename, key in OCCURRENCES.items():
        url = "https://api.gbif.org/v1/occurrence/" + key + "/verbatim"
        raw = json.loads(cached(folder, filename, url, fetch))
        attrs = {k.rsplit("/", 1)[-1]: v for k, v in raw.items() if k.startswith("http")}
        check(str(raw["key"]) == key and attrs["recordNumber"].endswith("2839")
              and attrs["eventDate"].startswith("1992-09-25"), "Review gathering")
        fields = ("catalogNumber", "recordedBy", "recordNumber", "eventDate", "country",
                  "locality", "scientificName", "identifiedBy", "dateIdentified", "occurrenceID")
        data.append(dict(gbif=key, dataset=raw["datasetKey"], **{k: attrs.get(k, "") for k in fields}))
    return data


def verify_kew_tree():
    records = local(K4 / "kew4.tsv.gz")
    nodes = {r["id"]: r for r in records}
    children = {}
    for r in records:
        children.setdefault(r["parent"], []).append(r["id"])

    def leaves(key):
        if nodes[key]["sample"]:
            return {nodes[key]["sample"]}
        return set.union(*(leaves(c) for c in children[key]))

    tip, = [r for r in records if r["sample"] == "k4-s17018"]
    parent = nodes[tip["parent"]]
    upper = nodes[parent["parent"]]
    check((parent["id"], upper["id"]) == ("k4-n34039", "k4-n34038"), "Kew attachment changed")
    for node, end in [(parent, 17028), (upper, 17058)]:
        check(leaves(node["id"]) == {f"k4-s{i}" for i in range(17018, end + 1)},
              "Kew descendant set changed")
        print(node["id"], "q1", node["q1"], "q2", node["q2"], "pp1", node["pp1"])


def audit(folder, fetch):
    manifests = []
    for src in json.loads((K4 / "manifest.json").read_text())["source_files"][:2]:
        data = cached(folder, src["url"].split("/")[-1], src["url"], fetch)
        check(hashlib.sha256(data).hexdigest() == src["sha256"], "Kew source changed")
        manifests.append(rows(data))
    runs, vouchers = manifests
    materials = [r for r in local(K4 / "kew4_samples.tsv.gz") if int(r["sample"][4:]) in TARGETS]
    wanted = {r["accession"] for r in materials}
    check(len(materials) == len(wanted) == 43, "Selection mismatch")
    for records, field, needle in [(runs, "Sequence_ID", "ERR16919006"),
                                   (vouchers, "Specimen_ID", "K001275942")]:
        check([n for n, r in enumerate(records, 2) if r[field] == needle] == [13831], needle)

    query = " OR ".join('run_accession="' + r["accession"] + '"' for r in materials)
    url = ENA + "search?" + urlencode(dict(result="read_run", query=query, fields=FIELDS, format="tsv"))
    report = rows(cached(folder, "ena.tsv", url, fetch))
    ena = {r["run_accession"]: r for r in report}
    check(len(report) == len(ena) and ena.keys() == wanted, "Run mismatch")
    codes = [r["sample_accession"] for r in report]
    sample_url = "https://www.ebi.ac.uk/ena/browser/api/xml/" + ",".join(codes)
    xml = ElementTree.fromstring(cached(folder, "samples.xml", sample_url, fetch))
    samples = {el.get("accession"): el for el in xml.findall(".//SAMPLE")}
    check(len(samples) == 43 and samples.keys() == set(codes), "Sample mismatch")
    for file, endpoint, selector in [
        ("focal.tsv", "filereport", {"accession": "SAMEA122034647"}),
        ("taxon.tsv", "search", {"query": "tax_eq(1285117)"}),
    ]:
        api = ENA + endpoint + "?" + urlencode(dict(result="read_run", **selector, fields=FIELDS, format="tsv"))
        found = rows(cached(folder, file, api, fetch))
        check(found == [ena["ERR16919006"]], "Re-audit public run coverage")
    z24 = local(ROOT / "data/genetic/nuclear_samples.tsv.gz")
    data = []
    for m in materials:
        row = int(m["manifest_row"])
        kr = runs[row-2]
        check(kr["Sequence_ID"] == m["accession"] and kr["Species_name"] == m["scientific_name"],
              "Kew row mismatch")
        possible = [(n, v) for n, v in enumerate(vouchers, 2) if v["Species_name"] == kr["Species_name"]]
        check(len(possible) == 1, f"Ambiguous specimen: {m['sample']}")
        specimen_row, kv = possible[0]
        check(kv["Specimen_ID"] == m["specimen_id"] and kv["Collection_ID"] == m["herbarium"]
              and kv["Voucher_information"] == m["voucher"], "Voucher mismatch")
        run = ena[m["accession"]]
        sample = samples[run["sample_accession"]]
        attrs = {a.findtext("TAG"): a.findtext("VALUE") for a in sample.findall(".//SAMPLE_ATTRIBUTE")}
        check(sample.findtext("IDENTIFIERS/SECONDARY_ID") == run["secondary_sample_accession"],
              "Secondary sample mismatch")
        material = attrs.get("bio_material", "")
        if m["specimen_id"] != "-":
            check(material == m["specimen_id"].removesuffix(".0"), "Review material identifier")
        if m["sample"] == "k4-s17018":
            check(attrs["isolation_source"] == "K:Herbarium:K001275942", "Review focal specimen")
        data.append(dict(
            sample=m["sample"], kew_name=m["scientific_name"], family=m["family"],
            run_row=row, specimen_row=specimen_row, collection=kv["Collection_ID"],
            specimen=kv["Specimen_ID"], voucher=kv["Voucher_information"],
            **{k: run[k] for k in FIELDS.split(",") if k != "sample_title"},
            enavoucher=attrs.get("specimen_voucher", ""), bio_material=material,
            geo=attrs.get("geo_loc_name", attrs.get("geographic location (country and/or sea)", "")),
            date=attrs.get("collection_date", attrs.get("collection date", "")),
            z24_run_match=",".join(r["sample"] for r in z24 if r["accession"] == m["accession"])))
    return data


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cache", type=Path, default=ROOT / ".work/17018")
    p.add_argument("--fetch", action="store_true", help="fetch missing public metadata only")
    p.add_argument("--wcvp", type=Path, help="pinned v16 archive for optional synonym check")
    p.add_argument("--write", action="store_true", help="create new tables, never replace")
    args = p.parse_args()
    verify_kew_tree()
    outputs = {"materials": audit(args.cache, args.fetch), "gathering": specimens(args.cache, args.fetch)}
    if args.wcvp:
        outputs["names"] = names(args.wcvp)
    for label, data in outputs.items():
        target = DOC / f"89-specimen-audit-{label}.tsv"
        buf = io.StringIO()
        writer = csv.DictWriter(buf, fieldnames=list(data[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(data)
        blob = buf.getvalue().encode("utf-8")
        if args.write:
            with target.open("xb") as stream:
                stream.write(blob)
        else:
            check(target.read_bytes() == blob, f"Metadata drift: {target}")
        print(label, len(data), hashlib.sha256(blob).hexdigest())
    subset = outputs["materials"][3:]
    print("40-leaf group:", Counter(r["study_accession"] for r in subset))
    print("Geo:", Counter(r["geo"] for r in subset))


if __name__ == "__main__":
    main()
