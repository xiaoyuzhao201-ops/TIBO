import argparse
import hashlib
import io
import json
import re
from collections import Counter, defaultdict
from pathlib import Path
from xml.etree import ElementTree as ET
from zipfile import ZipFile

from check import ALSO, FOCAL, HERE, V, rows, save, study_data, tips


def sheet(path, cols):
    with ZipFile(path) as z:
        strings = (
            [
                "".join(n.text or "" for n in x.findall(".//{*}t"))
                for x in ET.fromstring(z.read("xl/sharedStrings.xml"))
            ]
            if "xl/sharedStrings.xml" in z.namelist()
            else []
        )
        rows = {}
        with z.open("xl/worksheets/sheet1.xml") as content:
            for _, row in ET.iterparse(content, events=("end",)):
                if not row.tag.endswith("}row"):
                    continue
                data = {}
                for c in row.findall("{*}c"):
                    key = re.sub("[0-9]+", "", c.attrib["r"])
                    if cols and key not in cols:
                        continue
                    val = c.findtext("{*}v", "")
                    if c.get("t") == "s":
                        val = strings[int(val)]
                    if c.get("t") == "inlineStr":
                        val = "".join(n.text or "" for n in c.findall(".//{*}t"))
                    if val:
                        data[key] = val
                rows[int(row.get("r"))] = data
                row.clear()
    return rows


def tokens(s):
    return re.findall(r"(?<![A-Za-z0-9])[DES]RR[0-9]+(?![A-Za-z0-9])", s)


def ids(s):
    return ",".join(re.findall(r"\b\w*\d\w*\b", s)) or "."


def metadata(raw, keys, out):
    evidence = {}
    details = {}
    result = []
    for k in keys:
        (r,) = rows(raw / (k + ".tsv"))
        b = r["sample_accession"]
        s = ET.parse(raw / (b + ".xml")).find(".//SAMPLE")
        assert r["run_accession"] == k and b == s.attrib["accession"]
        assert r["scientific_name"] == s.findtext("SAMPLE_NAME/SCIENTIFIC_NAME")
        a = {n.findtext("TAG"): n.findtext("VALUE") for n in s.findall(".//SAMPLE_ATTRIBUTE")}
        evidence[k] = a["specimen_voucher"]
        details[k] = a
        result.append(
            [
                k,
                b,
                r["secondary_sample_accession"],
                r["study_accession"],
                r["scientific_name"],
                s.findtext("SAMPLE_NAME/TAXON_ID"),
                ids(evidence[k]),
                int(evidence[k].startswith("FUS")),
                a.get("collectorNo", "."),
                a.get("collection_date", ".")[:4],
                ",".join(j for j in keys if j != k and j in evidence and evidence[j] == evidence[k])
                or ".",
            ]
        )
    assert len({r[1] for r in result}) == len(keys)
    assert all(
        details["ERR4180037"][k] == details["ERR5010320"][k]
        for k in ("specimen_voucher", "collectorNo", "collection_date")
    )
    save(
        "ena.tsv",
        "run biosample secondary project registered_name taxon_id voucher_number starts_FUS collector_number year earlier_same_voucher",
        result,
        out,
    )
    return evidence


def manifests(raw, keys, out):
    s = []
    manifest = []
    sheets = []
    names = set()
    for v in V:
        seq = list(rows(raw / f"k{v}-sequence_manifest.txt"))
        spec = list(rows(raw / f"k{v}-specimen_manifest.txt"))
        assert len(seq) == len(spec)
        seen = Counter(k for r in seq for k in tokens(r["Sequence_ID"]))
        byname = Counter(r["Species_name"] for r in seq)
        targetnames = set()
        for i, r in enumerate(seq, 1):
            k = r["Sequence_ID"]
            if k not in keys:
                continue
            assert seen[k] == 1
            name = r["Species_name"]
            names.add(name)
            targetnames.add(name)
            manifest.append([v, k, i, name, byname[name]])
        for i, r in enumerate(spec, 1):
            if r["Species_name"] not in targetnames:
                continue
            assert r["Specimen_ID"] == "-"
            s.append(
                [
                    v,
                    i,
                    r["Species_name"],
                    r["Collection_ID"],
                    ids(r["Voucher_information"]),
                    r["Specimen_ID"],
                ]
            )
        assert Counter(
            r["Species_name"] for r in seq if r["Species_name"] in targetnames
        ) == Counter(r["Species_name"] for r in spec if r["Species_name"] in targetnames)
        sheets.append(
            [
                v,
                len(seq),
                sum(a["Species_name"] == b["Species_name"] for a, b in zip(seq, spec)),
            ]
        )
    save(
        "run_index.tsv",
        "version run row published_name same_name_rows",
        manifest,
        out,
    )
    save(
        "specimen_index.tsv",
        "version row published_name collection voucher_number specimen_id",
        s,
        out,
    )
    save("ordering.tsv", "version rows same_name_at_same_index", sheets, out)
    return names


def publications(raw, body, audit, keys, names, evidence, out):
    with ZipFile(raw / "Figures_tables_files.zip") as pkg:
        z = sheet(
            io.BytesIO(pkg.read("Figures_tables_files/Supplementary_Tables.xlsx")),
            "AJPUQ",
        )
    c = sheet(raw / "chen.xlsx", "BEH")
    o = sheet(raw / "41586_2019_1693_MOESM3_ESM.xlsx", "BCE")
    c = {i: r for i, r in c.items() if i > 2 and r.get("B")}
    o = {i: r for i, r in o.items() if i > 1 and r.get("B")}
    assert len(c) == 101 and len(o) == 1178
    index = defaultdict(list)
    for i, x in z.items():
        for k in tokens(x.get("U", "")):
            index[k].append(i)
    codes = defaultdict(list)
    for i, x in o.items():
        codes[x["B"]].append(i)
    ret = []
    for i in sorted(body | set(FOCAL)):
        k = audit[i]["identifier"]
        assert len(index[k]) <= 1 and len(codes[k]) <= 1
        if index[k]:
            n = index[k][0]
            assert z[n]["U"] == k
            meta = [
                z[n]["A"],
                n,
                z[n].get("Q", ".") if i in FOCAL else ".",
                ids(z[n].get("P", "")) if i in FOCAL else ".",
            ]
        else:
            meta = ["."] * 4
        ret.append([i, k, *meta, codes[k][0] if codes[k] else "."])
    save(
        "links.tsv",
        "left identifier z24 z24_row focus_collection focus_z24_voucher_number onekp_row",
        ret,
        out,
    )
    # Only ENA secondary sample numbers, names and voucher text are checked in addition to direct run hits.
    secondary = {next(rows(raw / (k + ".tsv")))["secondary_sample_accession"] for k in keys}
    genera = {n.split()[0] for n in names}
    gen = re.compile(
        r"\b(?:" + "|".join(map(re.escape, sorted(genera))) + r")\b",
        flags=re.IGNORECASE,
    )
    checks = []
    for label, s, nfield, afield, vfield in [
        ("Z24", z, "J", "U", "P"),
        ("Chen", c, "B", "H", "E"),
        ("OneKP", o, "C", "E", None),
    ]:
        hits = [[], [], [], []]
        for i, r in s.items():
            a = r.get(afield, "")
            if set(tokens(a)) & set(keys):
                hits[0].append(i)
            if set(re.findall(r"\b[DES]RS\d+\b", a)) & secondary:
                hits[1].append(i)
            if gen.search(r.get(nfield, "")):
                hits[2].append(i)
            if vfield and r.get(vfield, "").strip() in evidence.values():
                hits[3].append(i)
        checks.append(
            [
                label,
                *[",".join(map(str, h)) or "." for h in hits[:3]],
                (",".join(map(str, hits[3])) or ".") if vfield else "NA",
            ]
        )
    save(
        "search.tsv",
        "source run_rows secondary_rows genus_index_rows exact_ENA_voucher_rows",
        checks,
        out,
    )
    assert all(k not in index for k in ALSO)


def collections(raw, out):
    a = []
    for i in range(1, 9):
        with (raw / f"gb{i}.json").open() as f:
            r = json.load(f)
        assert r["count"] == len(r["results"])
        for x in r["results"]:
            assert x["license"] == "http://creativecommons.org/licenses/by/4.0/legalcode"
            a.append(
                [
                    i,
                    r["count"],
                    x["key"],
                    x["basisOfRecord"],
                    x["institutionCode"],
                    x["recordNumber"],
                    x.get("eventDate", ".")[:4],
                    x["occurrenceID"],
                ]
            )
        if not r["count"]:
            a.append([i, 0, *["."] * 6])
    save(
        "catalog.tsv",
        "query count key basis institution number year occurrence",
        a,
        out,
    )


def main(raw, st, out, live):
    if not __debug__:
        raise RuntimeError("This audit requires assertions. Run Python without -O.")
    for r in rows(HERE / "sources.tsv"):
        path = raw / r["file"]
        if hashlib.sha256(path.read_bytes()).hexdigest() != r["sha256"]:
            if not live or path.suffix not in {".xml", ".tsv", ".json"}:
                raise ValueError("archive mismatch " + path.name)
            print("live response differs from original:", path.name)
    body, pairs, audit = study_data(st)
    keys = [pairs[i]["runs"] for i in FOCAL] + list(ALSO)
    evidence = metadata(raw, keys, out)
    names = manifests(raw, keys, out)
    publications(raw, body, audit, keys, names, evidence, out)
    collections(raw, out)
    start = min(body)
    mat = []
    for r in rows(raw / "k4_topologies.tsv.gz"):
        a = tips(r["tree"]) & body
        mat.append([r["locus"], format(sum(1 << (i - start) for i in a), "x")])
    assert len(mat) == 353
    save("full402.tsv", "gene hex", mat, out)


if __name__ == "__main__":
    a = argparse.ArgumentParser(
        description="Verify published registration and unordered terminal sets from local copies."
    )
    a.add_argument("--study", type=Path, default=HERE.parent)
    a.add_argument("--raw", type=Path, required=True)
    a.add_argument("--out", type=Path)
    a.add_argument(
        "--live",
        action="store_true",
        help="permit changed ENA/GBIF response bytes, with diagnostics",
    )
    args = a.parse_args()
    main(args.raw, args.study, args.out, args.live)
