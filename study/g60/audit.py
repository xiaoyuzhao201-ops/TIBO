"""Check the G60 manually transcribed observations against archived metadata only. Never requests material."""

import argparse
import csv
import json
import re
from collections import Counter, defaultdict
from hashlib import md5, sha256
from pathlib import Path
from zipfile import ZipFile

from study.g40.constraints.history import check, read
from study.g40.constraints.storage import Tables, destination, digest
from study.marine_inputs.inputs import sheet

HERE = Path(__file__).resolve().parent
RESULT = HERE / "results"
SOURCE = HERE.parent / "g51"
K = "https://sftp.kew.org/pub/paftol/releases/"
G = "https://api.gbif.org/v1/"
ECO = "1d31211e-350e-492a-a597-34d24bbc1769"
VOUCHER = "K000400424"
BANK = re.compile(r"Kew DNA Bank \(([0-9]+)\)")
BARCODE = re.compile(r"K \((K[0-9]{9})\)")
CONTROL = 23760
VERSIONS = ("1.0", "1.1", "2.0", "2.1", "3.0", "4.0")


def adjacent(rows, target=CONTROL):
    pool = []
    for number, r in rows.items():
        b = BARCODE.fullmatch(r.get("Q", ""))
        h = BANK.fullmatch(r.get("R", ""))
        if b and h:
            pool.append((int(h[1]), int(number), b[1]))
    (center,) = [x for x in pool if x[0] == target]
    selected = [center]
    counts = []
    for sign in (-1, 1):
        items = [x for x in pool if sign * (x[0] - target) > 0]
        counts.append(len(items))
        selected.extend(sorted(items, key=lambda t: (sign * t[0], t[1]))[:2])
    return counts, selected


def read_cards(rows):
    by_barcode = defaultdict(set)
    seen = set()
    for r in rows:
        check(r["image"] not in seen, "repeated image")
        seen.add(r["image"])
        check(r["first"] == r["second"], "retain differing readings for review")
        if r["first"]:
            by_barcode[r["barcode"]].add(int(r["first"]))
        else:
            by_barcode[r["barcode"]]
    check(
        all(len(items) <= 1 for items in by_barcode.values()),
        "multiple card identifiers",
    )
    return {b: next(iter(v), None) for b, v in by_barcode.items()}


def jpeg_size(data):
    check(data[:2] == b"\xff\xd8", "not JPEG")
    i = 2
    while i + 9 < len(data) and data[i] == 255:
        n = int.from_bytes(data[i + 2 : i + 4], "big")
        check(n >= 2 and i + n + 2 <= len(data), "invalid JPEG")
        if data[i + 1] in (192, 194):
            return int.from_bytes(data[i + 7 : i + 9], "big"), int.from_bytes(
                data[i + 5 : i + 7], "big"
            )
        i += n + 2
    raise ValueError("missing JPEG dimensions")


def check_boxes(r, width, height):
    for k in ("barcode_box", "voucher_box", "bank_box", "ecology_box"):
        if not r[k] and k == "ecology_box" and r["barcode"] != VOUCHER:
            continue
        x, y, u, v = map(int, r[k].split(","))
        check(0 <= x < u <= width and 0 <= y < v <= height, "outside image")


def page(data):
    check(
        data["endOfRecords"] and data["count"] == len(data["results"]), "partial query"
    )
    return data["results"]


def namespace(occ, n):
    return (
        occ["datasetKey"] == ECO
        and occ["collectionCode"] == "Economic Botany"
        and occ["catalogNumber"] == str(n)
        and occ["occurrenceID"].endswith(f"/K:EBC-{n:09}")
    )


def decisions():
    # Test the full distribution at root 0 and equal costs, not just one example.
    scores = defaultdict(Counter)
    for r in read(SOURCE / "independent/frontiers.tsv.gz"):
        v = [tuple(map(int, x.split(","))) for x in r["front0"].split("|")]
        cost = min(map(sum, v))
        optima = tuple(sorted(x for x in v if sum(x) == cost))
        scores[r["panel"], r["layer"], r["treatment"], r["label"]][optima] += int(
            r["placements"]
        )
    rows = []
    for p, l, t in sorted({k[:3] for k in scores}):
        old, z, o = (scores[p, l, t, s] for s in ("unknown", "zero", "one"))
        check(old == z and z, "zero changed primary distribution")
        expected = Counter(
            {tuple((g + 1, b) for g, b in v): count for v, count in z.items()}
        )
        check(o == expected, "positive hypothesis did not add one gain")
        for hist, n in sorted(old.items()):
            render = lambda d, h=hist: "|".join(f"{g + d},{b}" for g, b in h)
            rows.append((p, l, t, render(0), render(1), n))
    return rows


def inputs(raw, workbook, files, readings):
    sources = {}

    def source(name, url):
        b = (raw / name).read_bytes()
        check(name not in sources, "duplicate raw filename")
        sources[name] = (url, len(b), sha256(b).hexdigest())
        return b

    with ZipFile(workbook) as archive:
        name = "Figures_tables_files/Supplementary_Tables.xlsx"
        check(archive.namelist().count(name) == 1, "ambiguous workbook")
        book = archive.read(name)
    original = {x["name"]: x for x in read(SOURCE / "records/receipt.tsv")}
    check(sha256(book).hexdigest() == original[name]["sha256"], "different workbook")
    sources["Figures_tables_files.zip"] = (
        original[name]["url"],
        workbook.stat().st_size,
        digest(workbook),
    )
    matrix = sheet(book, ("A", "J", "P", "Q", "R", "U"))
    check(
        matrix["3"]["R"] == "Special collection" and matrix["3"]["Q"] == "Herbarium",
        "S1 header",
    )
    counts, selected = adjacent(matrix)
    check(counts == [49, 91] and selected[0] == (CONTROL, 8670, VOUCHER), "selection")
    for word in ("23411", "23760", "K000400424", "s06714", "ERR7618832", "13130"):
        found = [
            (int(i), c)
            for i, r in matrix.items()
            for c, x in r.items()
            if re.search(r"(?<!\d)" + word + r"(?!\d)", x)
        ]
        col = {
            "23760": "R",
            "K000400424": "Q",
            "s06714": "A",
            "ERR7618832": "U",
            "13130": "P",
        }.get(word)
        check(found == ([(8670, col)] if col else []), ("distinct hits", word))
    images = {x["image"]: x for x in readings}
    seen = set()
    media, registry = [], []
    for bank, i, b in selected:
        row = matrix[str(i)]
        records = page(
            json.loads(source(b + ".json", G + "occurrence/search?catalogNumber=" + b))
        )
        check(
            len(records) == 2
            and all(
                r["catalogNumber"] == b and r["institutionCode"] == "K" for r in records
            ),
            "collision",
        )
        (preserved,) = [
            r for r in records if r["basisOfRecord"] == "PRESERVED_SPECIMEN"
        ]
        (citation,) = [r for r in records if r["basisOfRecord"] == "MATERIAL_CITATION"]
        check(
            citation["occurrenceID"] == row["A"]
            and preserved["recordNumber"] == citation["recordNumber"]
            and row["P"].endswith(" " + preserved["recordNumber"]),
            "voucher lookup",
        )
        check(
            preserved["datasetKey"] == "cd6e21c8-9e8a-493a-8a76-fbf7862069e5"
            and citation["datasetKey"] == "4195e042-b632-47ba-9545-32a5e3033ff7",
            "different corpus",
        )
        registry.append(
            (
                i,
                row["A"],
                row["J"],
                row["P"],
                b,
                bank,
                preserved["key"],
                citation["key"],
            )
        )
        for m in preserved["media"]:
            q = m["identifier"]
            tag = md5(q.encode(), usedforsecurity=False).hexdigest()
            check(tag not in seen and images[tag]["barcode"] == b, "unassigned picture")
            seen.add(tag)
            check(
                m["rightsHolder"] == "Royal Botanic Gardens, Kew"
                and m["license"].rstrip("/").endswith("by/4.0"),
                "licence",
            )
            u = G + f"image/cache/occurrence/{preserved['key']}/media/{tag}"
            data = source(tag + ".jpg", u)
            width, height = jpeg_size(data)
            check_boxes(images[tag], width, height)
            media.append(
                (
                    tag,
                    b,
                    width,
                    height,
                    m["rightsHolder"],
                    m["license"],
                    q,
                    u,
                    sha256(data).hexdigest(),
                )
            )
    check(seen == set(images), "not all images inspected")
    files.table(
        "registry.tsv",
        "row sample name voucher barcode bank specimen citation",
        registry,
    )
    files.table(
        "media.tsv",
        "image barcode width height owner license original cache sha256",
        media,
    )
    check(
        sources[VOUCHER + ".json"][2] == original["gbif.json"]["sha256"], "G51 search"
    )
    verb = json.loads(
        source("specimen-verbatim.json", G + "occurrence/912335270/verbatim")
    )
    check(
        sources["specimen-verbatim.json"][2]
        == original["specimen-verbatim.json"]["sha256"],
        "G51 specimen",
    )
    dw = "http://rs.tdwg.org/dwc/terms/"
    check(
        verb[dw + "habitat"] == "open field terrace"
        and "flopping on to ground" in verb[dw + "eventRemarks"],
        "observation",
    )
    api = G + "occurrence/search?institutionCode=K&"
    for n in (23411, 23760):
        (occ,) = page(
            json.loads(source(f"gbif-{n}.json", api + f"catalogNumber={n}&limit=45"))
        )
        check(namespace(occ, n), "number outside its collection")
    dataset = json.loads(source("other-catalog.json", G + "dataset/" + ECO))
    check(dataset["key"] == ECO and dataset["doi"] == "10.15468/c3dx8a", "EBC")
    hits = page(
        json.loads(source("gbif-13130.json", api + "recordNumber=13130&limit=80"))
    )
    check(
        len(hits) == 59
        and sorted(x["key"] for x in hits if "Eminium" in x.get("scientificName", ""))
        == [912335270, 4527472146],
        "collection event search",
    )
    old = []
    for v in VERSIONS:
        for table in ("specimen", "sequence"):
            key = table + "_manifest.txt"
            base = (
                K.replace("/releases/", "/deprecated_releases/")
                if v in ("1.0", "2.0")
                else K
            )
            data = source("k" + v + "-" + key, base + v + "/" + key)
            rows = list(
                csv.DictReader(data.decode("utf-8-sig").splitlines(), delimiter="\t")
            )
            token = "K000400424" if table == "specimen" else "ERR7618832"
            hits = [
                (i, r)
                for i, r in enumerate(rows, 2)
                if any(
                    re.search(
                        r"Eminium|Helicophyllum|Hepper.{0,20}13130|\b(?:23411|23760)\b|"
                        + token,
                        w,
                        re.IGNORECASE,
                    )
                    for w in r.values()
                    if isinstance(w, str)
                )
            ]
            ok = v in ("2.0", "2.1")
            check(len(hits) == int(ok), ("historical extra or missing", v, table))
            if ok:
                ((line, h),) = hits
                check(
                    line == 3251
                    and h["Species_name"] == "Eminium spiculatum"
                    and token in h.values(),
                    "historical membership",
                )
                if table == "specimen":
                    check(
                        " ".join(h["Voucher_information"].split())
                        == "Hepper, F.N.; Davies, P.S. 13130",
                        "historical voucher",
                    )
            old.append(
                (
                    v,
                    table,
                    len(rows),
                    len(hits),
                    line if ok else "",
                    token if ok else "",
                )
            )
    files.table("releases.tsv", "release register records hits line literal", old)
    bank = "https://dnabank.science.kew.org/"
    response = source("form.html", bank + "search")
    check(
        response == source("dna-index.html", bank)
        and b"Service unavailable" in response,
        "current form changed",
    )
    flora = source(
        "lebanon.html", "https://floraoflebanon.org/en/plants/eminium-spiculatum/"
    )
    check(
        b"Mouterde" in flora and b"Fields, waste ground, rocks." in flora,
        "regional account",
    )
    for pdf, url in (
        ("historic", "https://www.zobodat.at/pdf/ANNA_73_0103-0121.pdf"),
        ("turkiye", "https://dergipark.org.tr/en/download/issue-full-file/49454"),
    ):
        check(source(f"tmp/pdfs/{pdf}.pdf", url).startswith(b"%PDF-"), "not a document")
    files.table(
        "receipt.tsv",
        "file url bytes sha256",
        [(k, *values) for k, values in sorted(sources.items())],
    )
    return [
        dict(
            zip(
                [
                    "row",
                    "sample",
                    "name",
                    "voucher",
                    "barcode",
                    "bank",
                    "specimen",
                    "citation",
                ],
                map(str, x),
            )
        )
        for x in registry
    ]


def main(raw=None, workbook=None, out=None):
    destination(out)
    files = Tables(RESULT, out)
    readings = list(read(HERE / "readings.tsv"))
    cards = read_cards(readings)
    if raw:
        check(workbook is not None, "--workbook required")
        registry = inputs(raw, workbook, files, readings)
    else:
        check(not workbook and not out, "full inputs required for writing")
        registry = list(read(RESULT / "registry.tsv"))
        for r in read(RESULT / "manifest.tsv"):
            check(digest(RESULT / r["file"]) == r["sha256"], "archive hash")
        media = {x["image"]: x for x in read(RESULT / "media.tsv")}
        check(len(media) == len(readings), "coverage")
        for r in readings:
            item = media[r["image"]]
            check(r["barcode"] == item["barcode"], "different sheet")
            check_boxes(r, int(item["width"]), int(item["height"]))
    expect = json.loads((SOURCE / "records/sample.json").read_text())
    check(
        expect["table"]["Q"] == f"K ({VOUCHER})"
        and expect["table"]["R"] == f"Kew DNA Bank ({CONTROL})"
        and expect["ena"]["bio_material"] == VOUCHER,
        "G51 identifier",
    )
    check(set(cards) == {x["barcode"] for x in registry}, "missing observed card")
    rows = []
    for r in registry:
        b = r["barcode"]
        n = cards[b]
        delta = int(r["bank"]) - n if n is not None else None
        status = {None: "unread", 349: "same_difference", 0: "equal"}.get(
            delta, "different"
        )
        rows.append(
            (
                r["row"],
                b,
                r["bank"],
                n or "",
                delta if delta is not None else "",
                status if b != VOUCHER else "focal",
            )
        )
    files.table(
        "comparison.tsv", "row barcode special_collection slip difference status", rows
    )
    files.table(
        "histories.tsv",
        "panel layer treatment unknown_or_zero one placements",
        decisions(),
    )
    if raw:
        files.table(
            "manifest.tsv",
            "file rows sha256",
            files.manifest.copy()
            + [("../readings.tsv", len(readings), digest(HERE / "readings.tsv"))],
        )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("raw", "workbook", "out"):
        p.add_argument("--" + key, type=Path)
    main(**vars(p.parse_args()))
