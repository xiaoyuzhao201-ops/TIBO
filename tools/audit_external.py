"""Trace two external material IDs through published metadata and already-numbered trees.
Optional network queries fetch ENA sample metadata and one published species tree only.
"""
import argparse
from collections import Counter
import csv
import gzip
from hashlib import sha256
import io
import json
from pathlib import Path
import re
import subprocess
from urllib.parse import urlencode
from xml.etree import ElementTree as ET
from zipfile import ZipFile

if __package__:
    from .extract_onekp import NEWICK, NEXUS, TABLE, checked
else:
    from extract_onekp import NEWICK, NEXUS, TABLE, checked

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
DOC = ROOT / "docs/research"
REDUCED = "d3de488739d49c67164f52de643ad562a180fa4ec766cc1a8d901bf541907626"
REDUCED_URL = ("https://data.cyverse.org/dav-anon/iplant/projects/commons_repo/curated/"
               "oneKP_capstone_2019/alignments_and_trees/speciestrees/trees/"
               "astral-trees-remove-rogoue-mlbs-raxmlboot.FAA-upp-masked.fasta."
               "mask10sites.mask33taxa.fasttreelocalpp.tree-FAA/estimated_species_tree.tree")
FOCUS = (2, 3, *range(18, 28), *range(20476, 20486))
BITS = {str(n): 1 << i for i, n in enumerate(FOCUS)}
AUSTRO = set(range(18, 28))
SEQUOIA = AUSTRO | {20481}
FITS = {"fit1": "1a203d6897bfd30d0963afa2ed31fea092538e4ad2165da735d0d2cbda28419d",
        "half0": "59daaa20ef6f4e02bde8ec2e800e59df26dc0cc19b1a0640b78db621c758df20"}


def require(test, reason):
    if not test:
        raise ValueError(reason)


def table(raw):
    return list(csv.DictReader(io.StringIO(raw.decode("utf-8-sig")), delimiter="\t"))


def obtain(work, name, url, fetch):
    path = work / name
    if fetch and not path.exists():
        work.mkdir(parents=True, exist_ok=True)
        blob = subprocess.check_output(["curl", "-q", "-fsSL", "--max-time", "45", url])
        with path.open("xb") as f:
            f.write(blob)
    return path.read_bytes()


def metadata(folder, work, fetch):
    manifest = json.loads((DATA / "kew4/manifest.json").read_text())
    seq, voucher, published = [checked((folder / "kew" / r["url"].split("/")[-1]).read_bytes(),
                                     r["sha256"]) for r in manifest["source_files"][:3]]
    labels = {int(r["tip"]): r["label"] for r in table((DATA / "loci/outgroups.tsv").read_bytes())}
    labels.update({int(r["sample"][4:]): r["label"] for r in table(gzip.decompress(
        (DATA / "kew4/kew4_samples.tsv.gz").read_bytes())) if int(r["sample"][4:]) in (2, 3, 18)})
    for x, y in ((20477, 20479), (20482, 20481), (2, 3)):
        require(f"({labels[x]},{labels[y]})".encode() in published, "Kew pair drift")
    records = {r["Sequence_ID"]: (i, r) for i, r in enumerate(table(seq), 2)}
    vouchers = table(voucher)
    nexus = checked((folder / "fig.tre").read_bytes(), NEXUS).decode()
    main = checked((folder / "main.tree").read_bytes(), NEWICK).decode()
    reduced = checked(obtain(work, "reduced.tree", REDUCED_URL, fetch), REDUCED).decode()
    for text, n in [(main, 1178), (reduced, 1170)]:
        require(text.count(",") + 1 == n, "OneKP tree size")
        plain = re.sub(r":[0-9.eE+-]+", "", text)
        for pair in ["(TOXE,GTHK)", "(QFAE,HBGV)"]:
            require(pair in plain, "OneKP pair drift")
        require("FZJL" in plain, "Missing FZJL")

    codes = {20479: "GTHK", 20481: "HBGV", 18: "FZJL"}
    details = {}
    with ZipFile(io.BytesIO(checked((folder / "table.xlsx").read_bytes(), TABLE))) as z:
        shared = ["".join(s.itertext()) for s in ET.fromstring(z.read("xl/sharedStrings.xml"))]
        sheet = ET.fromstring(z.read("xl/worksheets/sheet1.xml"))
        for row in sheet.findall(".//{*}row"):
            cells = {}
            for c in row.findall("{*}c"):
                value = c.findtext("{*}v")
                if value:
                    cells[c.get("r").rstrip("0123456789")] = shared[int(value)] if c.get("t") == "s" else value
            if cells.get("B") in codes.values():
                details[cells["B"]] = (row.get("r"), cells["C"], cells["E"], cells["H"])
    query = ('secondary_sample_accession="ERS368271" OR secondary_sample_accession="ERS1829885" '
             'OR run_accession="ERR16916968" OR run_accession="ERR4179984" OR run_accession="ERR2040119"')
    fields = ("run_accession,study_accession,sample_accession,secondary_sample_accession,"
              "experiment_accession,scientific_name,tax_id,sample_alias,sample_title")
    url = "https://www.ebi.ac.uk/ena/portal/api/search?" + urlencode(
        dict(result="read_run", query=query, fields=fields, format="tsv"))
    report = table(obtain(work, "ena.tsv", url, fetch))
    ids = ",".join(r["sample_accession"] for r in report)
    samples = ET.fromstring(obtain(work, "samples.xml",
        "https://www.ebi.ac.uk/ena/browser/api/xml/" + ids, fetch))
    attrs = {s.get("accession"): {v.findtext("TAG"): v.findtext("VALUE")
             for v in s.findall(".//SAMPLE_ATTRIBUTE")} for s in samples.findall(".//SAMPLE")}
    require(len(report) == 5 and len(attrs) == 4, "ENA release changed")
    result = []
    for tip, key in [(2, "ERR16916968_ERR4179984"), (18, "ERR2040119"), (20479, "GTHK"), (20481, "HBGV")]:
        number, record = records[key]
        name = record["Species_name"]
        require(labels[tip].endswith("_" + key) and vouchers[number-2]["Species_name"] == name, key)
        code = codes.get(tip, "")
        issue = ""
        row, species, ers, busco = details.get(code, ("", "", "", ""))
        if code:
            label = next(s for s in nexus.splitlines() if s.strip().startswith(code + "["))
            issue = re.search('Possible_issues="([^"]*)"', label)[1]
            require(name == species and f'Species="{name}"' in label, "OneKP mismatch")
        matches = [r for r in report if (code and r["sample_alias"] == code) or r["run_accession"] in key.split("_")]
        require(len(matches) == (2 if tip == 2 else 1) and
                len({r["sample_accession"] for r in matches}) == 1, "ENA ambiguity")
        for item in sorted(matches, key=lambda x: x["run_accession"]):
            a = attrs[item["sample_accession"]]
            require(name == item["scientific_name"] == a["scientific_name"], name)
            if code:
                require(ers == item["secondary_sample_accession"] and code == item["sample_alias"], code)
            result.append(dict(tip=tip, species=name, kew_row=number, kew_id=key,
                kew_type=record["Sequence_type"], kew_collection=vouchers[number-2]["Collection_ID"],
                kew_specimen=vouchers[number-2]["Specimen_ID"], onekp=code, table_row=row,
                busco_percent=busco, possible_issues=issue, **{k:item[k] for k in fields.split(",")[:5]},
                alias=item["sample_alias"], source_mat_id=a.get("source_mat_id", "")))
    return result


def splits(text):
    """Exact edge sides made entirely of focal leaves, including complementary sides.
    Input contains only numeric tip IDs (optional x prefix), parentheses, commas and a semicolon.
    """
    stack, sides = [], []
    require(not re.search(r"[^x0-9(),;\s]", text), "Unexpected branch annotation")
    for token in re.findall(r"\d+|[()]", text):
        if token == "(":
            stack.append(None)
        elif token == ")":
            count = mask = 0
            while stack[-1] is not None:
                size, subset = stack.pop()
                count += size
                mask |= subset
            stack[-1] = (count, mask)
            sides.append((count, mask))
        else:
            stack.append((1, BITS.get(token, 0)))
    (size, mask), = stack
    found = set()
    for count, bits in sides:
        if count == bits.bit_count():
            found.add(bits)
        other = mask ^ bits
        if other and size-count == other.bit_count():
            found.add(other)
    return {x for x in FOCUS if mask & BITS[str(x)]}, found


def mask(tips):
    return sum(BITS[str(x)] for x in tips)


def verify_fit(path, name):
    tree = checked(path.read_bytes(), FITS[name]).decode()
    present, edges = splits(tree)
    require(len(present) == len(FOCUS), "Missing fitted tips")
    if name == "fit1":
        require({mask(AUSTRO), mask(SEQUOIA)} <= edges, name)
    else:
        require(mask({2, 20479}) in edges, name)


def census(fits):
    raw = (DATA / "loci/topologies.tsv.gz").read_bytes()
    lines = gzip.decompress(raw).splitlines(keepends=True)[1:]
    require(len(lines) == 353, "Wrong tree count")
    for name in FITS:
        verify_fit(fits / name / "solution.nwk", name)
    require(sha256(raw).hexdigest() == json.loads((fits / "fit1/summary.json").read_text())["genes_sha256"],
            "Full panel changed")
    half = b"".join(lines[::2])
    require(sha256(half).hexdigest() == json.loads((fits / "half0/inputs.json").read_text())["genes"],
            "Half panel changed")
    count = Counter()
    checks = []
    for i, line in enumerate(lines):
        gene, tree = line.decode().strip().split("\t")
        seen, edges = splits(tree)
        count.update(seen)
        row = dict(locus=gene, half=i%2, austro_present=len(AUSTRO & seen),
                   **{f"x{x}":int(x in seen) for x in (2, 3, 18, 20477, 20479, 20481, 20482)})
        for k, pair in [("gnetum_trithuria", {20479, 2}), ("gnetum_ephedra", {20479, 20477}),
                        ("trithuria_pair", {2, 3}), ("sequoia_thuja", {20481, 20482}),
                        ("sequoia_austrobaileya", {20481, 18})]:
            row[k] = int(mask(pair) in edges) if pair <= seen else ""
        row["sequoia_austro_group"] = (int(mask(SEQUOIA) in edges and mask(AUSTRO) in edges)
                                       if SEQUOIA <= seen else "")
        subset = AUSTRO & seen
        row["sequoia_observed_group"] = (int(mask(subset | {20481}) in edges
                                           and (len(subset) == 1 or mask(subset) in edges))
                                           if 20481 in seen and subset else "")
        checks.append(row)
    require(all(count[x] for x in FOCUS), "No focal observations")
    return checks


def onekp():
    tips = {r["label"]:int(r["tip"]) for r in table((DATA / "onekp-loci/outgroups.tsv").read_bytes())}
    tips.update({r["label"]: i for i,r in enumerate(table(gzip.decompress(
        (DATA / "genetic/onekp_samples.tsv.gz").read_bytes())), 1)})
    counts = Counter()
    for r in table(gzip.decompress((DATA / "onekp-loci/topologies.tsv.gz").read_bytes())):
        counts.update(set(map(int, re.findall(r"\d+", r["tree"]))))
    return {k:(tips[k],counts[tips[k]]) for k in ("HBGV","GTHK","FZJL")}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source", type=Path, default=ROOT / ".work/pristine")
    p.add_argument("--fits", type=Path, default=ROOT / ".work/robust")
    p.add_argument("--cache", type=Path, default=ROOT / ".work/ext-audit")
    p.add_argument("--fetch", action="store_true")
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    meta = metadata(args.source, args.cache, args.fetch)
    cov = census(args.fits)
    print("OneKP labels and counts", onekp())
    for label, records in [("identity", meta), ("coverage", cov)]:
        buf = io.StringIO()
        out = csv.DictWriter(buf, fieldnames=list(records[0]), delimiter="\t", lineterminator="\n")
        out.writeheader()
        out.writerows(records)
        path = DOC / ("94-exterior-" + label + ".tsv")
        blob = buf.getvalue().encode()
        if args.write:
            with path.open("xb") as out:
                out.write(blob)
        else:
            require(blob == path.read_bytes(), f"Drift in {path}")
        print(path.name, sha256(blob).hexdigest())
    for group in (cov, cov[::2], cov[1::2]):
        print(len(group), {k:(sum(r[k] == 1 for r in group),sum(r[k] != "" for r in group))
                           for k in list(cov[0])[3:]})


if __name__ == "__main__":
    main()
