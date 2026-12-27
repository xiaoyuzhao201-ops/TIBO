"""Recompute a provenance correction to one shared-BioSample conflict.

Python 3.10+, standard library only. Default replay is offline and reads the
public evidence summary. --data reads a complete local TIBO research archive.
"""

import argparse
import csv
import gzip
import io
import json
import re
import xml.etree.ElementTree as ET
from collections import Counter, defaultdict
from hashlib import sha256
from itertools import combinations
from pathlib import Path
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent
G23 = Path("study/g23/inputs")
STUDIES = ("kew4", "nuclear", "chen", "onekp")
TARGET = "biosample:SAMN13895404"
RNA = "run:SRR11109040"
DNA = "assembly:GCA_013350335.1"
FOCUS = {"k4-s04368": DNA, "k4-s04369": RNA, "s31858": RNA}
RUN = re.compile(r"[EDS]RR\d+(?:_[EDS]RR\d+)*")
COLUMNS = ["record", "study", "sample", "tip", "expanded", "literal"]
CHANGE = [
    "rule",
    "study",
    "sample",
    "record",
    "tip",
    "expanded",
    "scoped",
    "unit_before",
    "unit_after",
]
SUMMARY = [
    "condition",
    "records",
    "exact",
    "overlap",
    "joint",
    "singletons",
    "pairs",
    "triples",
    "four",
    "kew4_z24",
    "same_runs",
    "kew4_chen",
    "kew4_onekp",
    "z24_chen",
    "z24_onekp",
    "chen_onekp",
]
SOURCE = [
    "sample",
    "tip",
    "label",
    "source_row",
    "accession",
    "herbarium",
    "number",
    "catalog",
    "biosample",
]
ACCESSIONS = {
    "SRR8844649": "SAMN11334120",
    "ERR4180176": "SAMEA6863571",
    "ERR7618693": "SAMEA11052167",
    "ERR7621626": "SAMEA11055275",
    "ERR7620769": "SAMEA11054087",
    "ERR7620881": "SAMEA11054199",
    "SRR16483075": "SAMN22335630",
    "GCA_013350335.1": "SAMN13895404",
    "SRR11109040": "SAMN13895404",
}


def check(test, message):
    if not test:
        raise ValueError(message)


def rows(path):
    with (gzip.open if path.suffix == ".gz" else open)(
        path, "rt", encoding="utf8", newline=""
    ) as f:
        yield from csv.DictReader(f, delimiter="\t")


def table(fields, records):
    out = io.StringIO()
    w = csv.writer(out, lineterminator="\n", delimiter="\t")
    w.writerow(fields)
    w.writerows(records)
    return out.getvalue().encode()


def tokens(r, study):
    name = r["sample"]
    if study == "onekp":
        return {"onekp:" + name[4:]} if re.fullmatch("1kp-[A-Z]{4}", name) else set()
    acc = r.get("accession", "")
    if r.get("source", "").casefold() == "onekp" and re.fullmatch("[A-Z]{4}", acc):
        return {"onekp:" + acc}
    if re.fullmatch(r"GC[AF]_\d{9}\.\d+", acc):
        return {"assembly:" + acc}
    code = acc or r.get("data_source", "").lstrip("$")
    return {"run:" + x for x in code.split("_")} if RUN.fullmatch(code) else set()


def unit(ids):
    return "tbu" + sha256("\0".join(sorted(ids)).encode("ascii")).hexdigest()[:20]


def extract(data):
    """Exact G20 units include the complete normalized key set of every member."""
    expanded = {}
    expected = {"exact": {}, "overlap": {}, "joint": {}}
    for r in rows(data / "registrations/registry-eval/partitions.tsv.gz"):
        if r["mode"] != "expanded":
            continue
        names = [r[s] for s in STUDIES if r[s]]
        ids = r["materials"].split(",")
        check(r["unit"] == unit(ids), "bad G20 ID")
        for sample, rec in zip(names, ids, strict=True):
            expected[r["rule"]][rec] = r["unit"]
            if r["rule"] == "exact":
                check(
                    r["basis"] in ("unpaired", "same_set"), "incomplete normalized set"
                )
                expanded[sample] = (rec, set(filter(None, r["shared"].split(","))))
    for r in rows(data / "registrations/expanded/extent/roster.tsv.gz"):
        expected["joint"][r["record"]] = r["unit"]
    incidence = []
    sources = []
    # Other identifiers are anonymized by first occurrence to retain equality only.
    codebook = {}

    def encode(keys):
        result = []
        for k in sorted(keys):
            if k in (TARGET, RNA, DNA):
                result.append(k)
            else:
                kind = "r" if k.startswith("run:") else "x"
                result.append(codebook.setdefault(k, kind + str(len(codebook) + 1)))
        return ",".join(sorted(result))

    for s in STUDIES:
        path = data / ("kew4" if s == "kew4" else "genetic") / (s + "_samples.tsv.gz")
        for tip, r in enumerate(rows(path), 1):
            x = r["sample"]
            rec, keys = expanded[x]
            raw = tokens(r, s)
            incidence.append((rec, s, x, tip, encode(keys), encode(raw)))
            if s not in STUDIES[:2] or r["accession"] not in ACCESSIONS:
                continue
            no = re.findall(r"\d+", r["voucher"])
            check(len(no) <= 1, "ambiguous collection")
            herb = r["herbarium"].split(" (")[0].strip("-")
            catalog = r.get("specimen_id", "").strip("-")
            if " (" in r["herbarium"]:
                catalog = r["herbarium"].split(" (")[1].strip(")")
            sources.append(
                (
                    x,
                    tip,
                    r["scientific_name"],
                    r.get("manifest_row", r.get("row")),
                    r["accession"],
                    herb,
                    no[0] if no else "",
                    catalog,
                    ACCESSIONS[r["accession"]],
                )
            )
    return table(COLUMNS, incidence), table(SOURCE, sources), expected


def matching(index, sets, exact):
    """Build the full bipartite overlap graph before applying set equality."""
    result = {}
    for s, t in combinations(STUDIES, 2):
        left = defaultdict(set)
        right = defaultdict(set)
        for study, by_key in ((s, left), (t, right)):
            for r in index[study]:
                for k in sets[r]:
                    by_key[k].add(r)
        links = defaultdict(set)
        for k in left.keys() & right.keys():
            for a in left[k]:
                links[a].update(right[k])
            for b in right[k]:
                links[b].update(left[k])
        result[s, t] = {
            (a, b)
            for a in index[s]
            if len(links.get(a, ())) == 1
            for b in links[a]
            if len(links[b]) == 1 and (not exact or sets[a] == sets[b])
        }
    return result


def partition(records, links):
    near = {i: {i} for i in records}
    for group in links.values():
        for a, b in group:
            near[a].add(b)
            near[b].add(a)
    # There are no inconsistent components in the tested two profiles.
    check(
        all(near[a] == near[b] for a in near for b in near[a]), "non-clique in mapping"
    )
    return {r: unit(near[r]) for r in near}


def memberships(records, sets, raw):
    index = {s: [i for i, r in records.items() if r["study"] == s] for s in STUDIES}
    pairs = matching(index, sets, True)
    selected = partition(records, pairs)
    broad = partition(records, matching(index, sets, False))
    parts = defaultdict(set)
    for r in records:
        parts[selected[r], broad[r]].add(r)
    joint = {r: unit(g) for g in parts.values() for r in g}
    direct = matching(index, raw, True)["kew4", "nuclear"]

    def is_run(k):
        return k == RNA or bool(re.fullmatch(r"r\d+", k))

    shared = {
        (a, b)
        for a, b in direct
        if joint[a] == joint[b] and all(is_run(k) for k in raw[a])
    }
    same = {(a, b) for a, b in pairs["kew4", "nuclear"] if joint[a] == joint[b]}
    check(len(same) == len(pairs["kew4", "nuclear"]), "finer joint partition")
    by_size = Counter(Counter(joint.values()).values())
    counts = (
        len(records),
        len(set(selected.values())),
        len(set(broad.values())),
        len(parts),
        *[by_size[i] for i in range(1, 5)],
        len(same),
        len(shared),
        *[len(pairs[p]) for p in list(combinations(STUDIES, 2))[1:]],
    )
    return (
        counts,
        {"exact": selected, "overlap": broad, "joint": joint},
        {"same_unit": same, "literal_runs": shared},
    )


def review(records, expected=None):
    def read(field):
        return {k: set(filter(None, v[field].split(","))) for k, v in records.items()}

    check(
        len(records) == 30770 and all(i == r["record"] for i, r in records.items()),
        "records",
    )
    base, raw = read("expanded"), read("literal")
    targets = {
        r["sample"]: i
        for i, r in records.items()
        if TARGET in base[i] or raw[i] & {RNA, DNA}
    }
    check(set(targets) == set(FOCUS), "different competition set")
    check(
        all(base[i] == {TARGET} and raw[i] == {FOCUS[x]} for x, i in targets.items()),
        "partial match",
    )
    scoped = dict(base)
    for i in targets.values():
        scoped[i] = raw[i]
    a, before, old = memberships(records, base, raw)
    b, after, new = memberships(records, scoped, raw)
    register = list(rows(Path("study/registry/inputs/records.tsv.gz")))
    check(
        len(register) == len(records) == len({r["record"] for r in register}),
        "published registry",
    )
    for r in register:
        rec = r["record"]
        check(
            (r["sample"], r["study"], r["expanded"])
            == (records[rec]["sample"], records[rec]["study"], before["joint"][rec]),
            "published assignment " + rec,
        )
        if r["sample"] in FOCUS:
            check(r["previous"] == after["joint"][rec], "previous Chimonanthus record")
    if expected is not None:
        check(before == expected, "G20/G21 unit assignments")
    original = list(rows(G23 / "matching.tsv.gz"))
    pair = (targets["k4-s04369"], targets["s31858"])
    delta = []
    for policy in old:
        public = {
            (r["left"], r["right"], r["peer_sample"])
            for r in original
            if r["peer"] == "nuclear" and r["policy"] == policy
        }
        reconstructed = {
            (records[x]["tip"], records[y]["tip"], records[y]["sample"])
            for x, y in old[policy]
        }
        check(public == reconstructed, "old G23 panel")
        check(
            new[policy] == old[policy] | {pair} and pair not in old[policy],
            "pair difference",
        )
        delta.append(
            (
                "nuclear",
                policy,
                records[pair[0]]["tip"],
                records[pair[1]]["tip"],
                "s31858",
            )
        )
    changes = []
    for mode in before:
        check(
            {r for r in records if before[mode][r] != after[mode][r]} == set(pair),
            "nonlocal changes",
        )
        for sample, i in sorted(targets.items()):
            r = records[i]
            changes.append(
                (
                    mode,
                    r["study"],
                    sample,
                    i,
                    r["tip"],
                    TARGET,
                    FOCUS[sample],
                    before[mode][i],
                    after[mode][i],
                )
            )
    return {
        "counts.tsv": table(SUMMARY, [("expanded", *a), ("scoped", *b)]),
        "changes.tsv": table(CHANGE, changes),
        "matching_delta.tsv": table(list(original[0]), delta),
    }


def original(paths):
    """Only table lookups from the two original studies' metadata."""

    def locate(name, digest):
        for directory in paths:
            path = directory / name
            if path.is_file() and sha256(path.read_bytes()).hexdigest() == digest:
                return path
        raise ValueError("not available or changed " + name)

    seq = list(
        rows(
            locate(
                "sequence_manifest.txt",
                "972b0fa4c4bd1ee3206167565ec697a3e765971a53014bd4208e2b249eaa7eb5",
            )
        )
    )
    spec = defaultdict(list)
    for r in rows(
        locate(
            "specimen_manifest.txt",
            "9836d93eb194cbbfefc413d70e524b666b647cfcf08a65a93a94287184feb4e9",
        )
    ):
        spec[r["Species_name"]].append(r)
    zipfile = locate(
        "Figures_tables_files.zip",
        "42786688fa88032e7f30a2e57bf100d83752509b82b0144ba58af044695f3adf",
    )
    z = {}
    with (
        ZipFile(zipfile) as arc,
        ZipFile(
            io.BytesIO(arc.read("Figures_tables_files/Supplementary_Tables.xlsx"))
        ) as book,
    ):
        strings = [
            "".join(e.itertext())
            for e in ET.fromstring(book.read("xl/sharedStrings.xml"))
        ]
        for _, row in ET.iterparse(book.open("xl/worksheets/sheet1.xml")):
            if not row.tag.endswith("}row"):
                continue
            fields = {}
            for cell in row.findall("{*}c"):
                key = cell.get("r").rstrip("0123456789")
                val = cell.findtext("{*}v")
                if val and key in ("A", "J", "P", "Q", "T", "U"):
                    fields[key] = (
                        strings[int(val)] if cell.get("t") == "s" else val
                    ).strip()
            z[row.get("r")] = fields
            row.clear()
    target = {r["sample"]: r for r in rows(HERE / "terminals.tsv")}
    for x, r in target.items():
        if x.startswith("k4-"):
            k = seq[int(r["source_row"]) - 2]
            check(
                (k["Species_name"], k["Sequence_ID"]) == (r["label"], r["accession"]), x
            )
            (v,) = spec[r["label"]]
            herb, catalog = v["Collection_ID"].strip("-"), v["Specimen_ID"].strip("-")
            number = "".join(re.findall(r"\d+", v["Voucher_information"]))
        else:
            item = z[r["source_row"]]
            check(
                (item["A"], item["J"], item["U"]) == (x, r["label"], r["accession"]), x
            )
            parts = item.get("Q", "").strip("-").split(" (")
            herb, catalog = parts[0], parts[-1].strip(")") if len(parts) > 1 else ""
            number = "".join(re.findall(r"\d+", item.get("P", "")))
            if x == "s31858":
                check(item["T"] == "Transcriptome", "Z24 type")
        check((herb, number, catalog) == (r["herbarium"], r["number"], r["catalog"]), x)
    # Both original accession columns must be unique over all rows.
    for token in (RNA.split(":")[1], DNA.split(":")[1]):
        n = sum(token in r["Sequence_ID"] for r in seq)
        m = sum(token in item.get("U", "") for item in z.values())
        check((n, m) == (1, int(token == RNA.split(":")[1])), "accession reused")


OBSERVATIONS = {
    "1258535337": "SAMN11334120",
    "2430743499": "SAMEA6863571",
    "4527468252": "SAMEA6863571",
    "4849421407": "SAMEA11055275",
    "1840396370": "SAMEA11055275",
    "1840396440": "SAMEA11055275",
    "4527475404": "SAMEA11055275",
    "5060801221": "SAMEA11052167",
    "2853654825": "SAMEA11052167",
    "4527469078": "SAMEA11052167",
    "2268946318": "SAMEA11054087",
    "1320388722": "SAMEA11054199",
    "3028070313": "SAMEA11054199",
    "4527468110": "SAMEA11054087",
    "4527476155": "SAMEA11054199",
}
ARCHIVE = [
    "accession",
    "sample",
    "project",
    "label",
    "institution",
    "number",
    "year",
    "material",
    "country",
]
OCCURRENCE = [
    "gbif",
    "dataset",
    "kind",
    "name",
    "institution",
    "collector_no",
    "date",
    "catalog",
    "citation",
    "cited_run",
    "compared_sample",
    "same_word",
    "same_number",
    "same_year",
    "same_institution",
]
FAMILY = ["record_type", "count", "sample", "project", "selected", "detail"]


def urls():
    q = {}
    prefix = "https://www.ebi.ac.uk/ena/portal/api/filereport?accession="
    fields = "&result=read_run&fields=run_accession,sample_accession,study_accession,scientific_name,sample_alias,"
    for ac in ACCESSIONS:
        if ac not in (DNA[9:], RNA[4:]):
            q["ENA-" + ac + ".tsv"] = prefix + ac + fields + "sample_title&format=tsv"
    for x in ["PRJNA602413", "SAMN13895404", "SRR11109040"]:
        q["scope-" + x + ".tsv"] = (
            prefix
            + x
            + fields
            + "library_source,library_strategy,experiment_title,experiment_accession&format=tsv"
        )
    q["registrationA.json"] = (
        "https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/GCA_013350335.1/dataset_report"
    )
    for sample in sorted(set(ACCESSIONS.values())):
        q[sample + ".xml"] = "https://www.ebi.ac.uk/ena/browser/api/xml/" + sample
    for item in OBSERVATIONS:
        q[item + ".verb"] = "https://api.gbif.org/v1/occurrence/" + item + "/verbatim"
    q["samples.tab"] = (
        "https://raw.githubusercontent.com/bmichanderson/Santalaceae/2264f879c3a79bfd7c284b3f0f5453846bfafc34/files/samples.tab"
    )
    return q


def metadata(raw):
    """No raw names of collectors, precise localities, or full records leave this step."""
    main = "SAMN13895404"
    project = "PRJNA602413"

    def registry(name):
        return list(
            csv.DictReader(io.StringIO(raw[name + ".tsv"].decode()), delimiter="\t")
        )

    def scope(item):
        block = registry("scope-" + item)
        index = {r["run_accession"]: r for r in block}
        check(len(index) == len(block), "duplicated runs")
        return index

    runs = scope(project)
    check(
        scope(main) == runs
        and scope("SRR11109040") == {"SRR11109040": runs["SRR11109040"]},
        "project, sample and single-run queries diverge",
    )
    # Lv et al. 2020, Data Availability Statement, ranges inclusive.
    categories = {f"SRR11109{i:03d}": "TRANSCRIPTOMIC" for i in range(13, 43)}
    categories.update(
        {
            f"SRR{i}": "GENOMIC"
            for start, stop in ((11127589, 11127597), (11191851, 11191853))
            for i in range(start, stop + 1)
        }
    )
    check(
        categories == {ac: r["library_source"] for ac, r in runs.items()},
        "scope mismatch",
    )
    check(
        all(
            (r["study_accession"], r["sample_accession"]) == (project, main)
            for r in runs.values()
        ),
        "project range",
    )
    r = runs["SRR11109040"]
    check(
        r["experiment_title"].endswith("Leaf_Senescent_Replicate2")
        and r["experiment_accession"] == "SRX7746594",
        "run metadata",
    )
    (a,) = json.loads(raw["registrationA.json"])["reports"]
    info = a["assembly_info"]
    wgs = a["wgs_info"]
    check(
        (a["accession"], info["bioproject_accession"], info["biosample"]["accession"])
        == ("GCA_013350335.1", project, main),
        "assembly link",
    )
    check(
        wgs["wgs_project_accession"] == "JAAGOE01"
        and wgs["master_wgs_url"].endswith("/JAAGOE000000000.1"),
        "different assembly",
    )
    counts = Counter(categories.values())
    papers = [
        ("assembly", 1, main, project, a["accession"], wgs["wgs_project_accession"]),
        ("genomic", counts["GENOMIC"], main, project, "", ""),
        (
            "transcriptomic",
            counts["TRANSCRIPTOMIC"],
            main,
            project,
            r["run_accession"],
            r["experiment_accession"],
        ),
    ]
    sampledata = {}
    for bio in sorted(set(ACCESSIONS.values())):
        root = ET.fromstring(raw[bio + ".xml"])
        check(root.findtext(".//PRIMARY_ID") == bio, "sample XML")
        sampledata[bio] = {
            attr.findtext("TAG"): attr.findtext("VALUE")
            for attr in root.iter("SAMPLE_ATTRIBUTE")
        }
    archive = []
    for accession, bio in ACCESSIONS.items():
        if accession == "GCA_013350335.1":
            study = info["bioproject_accession"]
            name = a["organism"]["organism_name"]
        else:
            (entry,) = (
                [runs[accession]] if accession in runs else registry("ENA-" + accession)
            )
            check(
                entry["run_accession"] == accession
                and entry["sample_accession"] == bio,
                "run link",
            )
            study = entry["study_accession"]
            name = entry["scientific_name"]
        attrs = sampledata.get(bio, {})
        archive.append(
            (
                accession,
                bio,
                study,
                name,
                attrs.get("isolation_source", "").split(":")[0],
                attrs.get("collectorNo", ""),
                attrs.get("collection_date", ""),
                attrs.get("bio_material", ""),
                attrs.get(
                    "geo_loc_name",
                    attrs.get("geographic location (country and/or sea)", ""),
                ).split(":")[0],
            )
        )
    occurrences = []

    def words(s):
        return set(re.findall(r"[a-z]{4,}", s.lower()))

    def same(a, b):
        return int(a == b) if a and b else ""

    for item, bio in OBSERVATIONS.items():
        v = json.loads(raw[item + ".verb"])
        check(str(v["key"]) == item, "GBIF occurrence changed")
        d = {k.split("/")[-1]: value for k, value in v.items() if k.startswith("http")}
        kind = d["basisOfRecord"].lower().replace("_", "")
        attrs = sampledata[bio]
        no = d.get("recordNumber", "")
        inst = d.get("institutionCode", "")
        date = d.get("eventDate", "")[:10]
        yr = d.get("year", date[:4])
        if d.get("day"):
            date = f"{int(yr):04d}-{int(d['month']):02d}-{int(d['day']):02d}"
        c = words(attrs.get("collected_by", ""))
        h = words(d.get("recordedBy", ""))
        cue = int(bool(c & h)) if c and h else ""
        cited = d["occurrenceID"] if kind == "materialcitation" else ""
        if cited:
            check(
                v["datasetKey"] == "4195e042-b632-47ba-9545-32a5e3033ff7",
                "citation dataset",
            )
            same_run = d["associatedSequences"].split("/")[-1]
            check(
                next(
                    r["accession"]
                    for r in rows(HERE / "terminals.tsv")
                    if r["sample"] == cited
                )
                == same_run,
                "GBIF-Z24 accession",
            )
        occurrences.append(
            (
                item,
                v["datasetKey"],
                kind,
                d["scientificName"],
                inst,
                no,
                date,
                d.get("catalogNumber", d.get("materialEntityID", "")),
                cited,
                same_run if cited else "",
                bio,
                cue,
                same(no, attrs.get("collectorNo", "")),
                same(yr, attrs.get("collection_date", "")),
                same(inst, attrs.get("isolation_source", "").split(":")[0]),
            )
        )
    check(
        sha256(raw["samples.tab"]).hexdigest()
        == "0e7e8ccb871bdd89176706d50faabfc05072c46fe67c8e4d8cf44b25c1e5ca27",
        "Anderson table",
    )
    labels = raw["samples.tab"].decode().splitlines()
    check(
        labels[78] == "K24\tHeisteria_parvifolia_PAFTOL"
        and labels[90] == "K37\tOlax_benthamiana_PAFTOL",
        "sample list",
    )
    return {
        "archive.tsv": table(ARCHIVE, archive),
        "occurrences.tsv": table(OCCURRENCE, occurrences),
        "scope.tsv": table(FAMILY, papers),
        "urls.tsv": table(["item", "url"], urls().items()),
    }


PINS = {
    "incidence.tsv.gz": "98bb3686546fed1e7bceafd1ab04858e91d86676b2d54d4ee03d796fea9e98a4",
    "scope.tsv": "171d740b4c4911122240ef0739324cb95ef5a5a82bd872bbaf314f1314e0fa07",
    "terminals.tsv": "49e2200bd86a829bca25b705d18dd1d7806bdfb3af0140ca20ccdb61d5840652",
    "occurrences.tsv": "ecae304a9df542dad41316c398629b7ca9f3beb98b6661228a99608b81210715",
    "archive.tsv": "bced07f66c02221bfe35eca71cd4985a07cefd9a51d150ceb3679d65431ef5f6",
}


def retrieve(pair):
    """Use the system HTTPS client and its certificate store if available."""
    from shutil import which
    from subprocess import run
    from urllib.request import Request, urlopen

    key, url = pair
    if which("curl"):
        result = run(
            [
                "curl",
                "--disable",
                "--fail",
                "--silent",
                "--show-error",
                "--proto",
                "=https",
                "--location",
                "--connect-timeout",
                "10",
                "--max-time",
                "45",
                "--retry",
                "2",
                "--max-filesize",
                "500000",
                url,
            ],
            check=True,
            capture_output=True,
        )
        return key, result.stdout
    with urlopen(
        Request(url, headers={"User-Agent": "TIBO-voucher-verification/1"}), timeout=30
    ) as f:
        return key, f.read(500000)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, help="full TIBO archive")
    parser.add_argument(
        "--sources",
        nargs="+",
        type=Path,
        help="paths containing original source tables",
    )
    group = parser.add_mutually_exclusive_group()
    group.add_argument(
        "--online",
        action="store_true",
        help="compare selected fields against current public metadata",
    )
    group.add_argument(
        "--metadata", type=Path, help="local copies named as in urls.tsv"
    )
    parser.add_argument("--sample", help="show publications sharing this BioSample")
    args = parser.parse_args()
    for file, digest in PINS.items():
        blob = (HERE / file).read_bytes()
        check(
            sha256(gzip.decompress(blob) if file.endswith(".gz") else blob).hexdigest()
            == digest,
            file,
        )
    check(
        table(["item", "url"], urls().items()) == (HERE / "urls.tsv").read_bytes(),
        "URL list",
    )
    records = {r["record"]: r for r in rows(HERE / "incidence.tsv.gz")}
    expected = None
    if args.data:
        inc, src, expected = extract(args.data)
        check(sha256(inc).hexdigest() == PINS["incidence.tsv.gz"], "incidence")
        check(sha256(src).hexdigest() == PINS["terminals.tsv"], "terminals")
    if args.sources:
        original(args.sources)
    files = review(records, expected)
    if args.online or args.metadata:
        if args.online:
            from concurrent.futures import ThreadPoolExecutor

            with ThreadPoolExecutor(max_workers=3) as pool:
                raw = dict(pool.map(retrieve, urls().items()))
        else:
            raw = {key: (args.metadata / key).read_bytes() for key in urls()}
        files.update(metadata(raw))
    for name, content in files.items():
        check(content == (HERE / name).read_bytes(), f"{name} changed")
    if args.sample:
        selected = [
            r for r in rows(HERE / "terminals.tsv") if args.sample == r["biosample"]
        ]
        if not selected:
            parser.error("unknown BioSample, see terminals.tsv")
        print(
            table(SOURCE, ([r[k] for k in SOURCE] for r in selected)).decode(), end=""
        )
    else:
        print(files["counts.tsv"].decode(), end="")
        if args.online or args.metadata:
            print(f"Compared {len(raw)} metadata records or reports.")
        if args.data:
            print("Checked G20 exact and overlap, G21 joint, archived literal inputs.")
        if args.sources:
            print("Checked Kew 4.0 manifests and Z24 supplementary table 1.")


if __name__ == "__main__":
    main()
