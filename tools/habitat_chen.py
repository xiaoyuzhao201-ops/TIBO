"""Join Chen et al. (2022) Table S1 to the published nuclear-tree samples.

No alignment or sequence inputs. Run with the article PDF and supplement XLSX.
"""
import csv
import gzip
import hashlib
import io
from pathlib import Path
import re
import sys
from xml.etree import ElementTree as ET
from zipfile import ZipFile

import pymupdf

ROOT = Path(__file__).resolve().parents[1]
PDF = "8c4867ff700838524de93413dd7932f4ff1dc3d7e0807bcbc8df2a0db74db80b"
XLSX = "f82f3957f4f7752407f663fad65870dc386cbe56ed30a3e2ef11a68e55cc6772"
C = "10.1093/molbev/msac079"
M = "10.1038/s41477-023-01608-5"
FL = "https://www.floridamuseum.ufl.edu/southflorida/habitats/seagrasses/species/"
BAY = "10.1073/pnas.2220678120"
SC = "https://www.dnr.sc.gov/marine/mrri/acechar/speciesgallery/Plants/WidgeonGrass/index.html"
RGB = {"57ae4f":"Emergent", "59ae4e":"Emergent", "e88e2f":"Terrestrial",
       "41b3b2":"Submersed", "594d9f":"Marine"}
# Species-level contexts, not observations from Chen's collecting sites.
CONTEXT = {
    "najamari": ("low_salinity_baltic", "https://maps.helcom.fi/website/hub/PDF/AA.J1B5.pdf", "AA.J1B5, Physical environment"),
    "potaperf": ("low_salinity_baltic", "https://maps.helcom.fi/website/hub/PDF/AA.H1B1.pdf", "AA.H1B1, Physical environment"),
    "potapect": ("baltic_coastal", "10.1080/23818107.2017.1400464", "Results, vegetation analyses"),
    "zannpalu": ("baltic_coastal", "10.1080/23818107.2017.1400464", "Results, vegetation analyses"),
    "trigmari": ("salt_marsh", "10.1111/j.1469-8137.1982.tb03258.x", "Abstract, Portaferry"),
    "elodnutt": ("brackish_tolerance", C, "Results, ethylene and Fig. 5b, secondary report"),
}
MA_SEA = {"Cymodocea nodosa", "Posidonia oceanica", "Zostera marina", "Thalassia testudinum"}
MA_FLOAT = {"Spirodela polyrhiza", "Wolffia australiana"}
MA = MA_SEA | MA_FLOAT | {"Potamogeton acutifolius", "Najas minor", "Butomus umbellatus", "Aponogeton lakhonensis"}
SEA_CHECKLIST = {"Amphibolis antarctica", "Zostera nigricaulis", "Phyllospadix torreyi",
                 "Halophila stipulacea", "Halophila beccarii"}
CHECKLIST = "https://www.tio.org.cn/OWUP/u/cms/www/202611/10120634e2so.pdf#page=74"
SPECIES = {
    "Lagarosiphon cordofanus": ("", "freshwater", "https://redlist.sanbi.org/species.php?species=2051-1",
        "SANBI Red List, Habitat and ecology, Major system"),
    "Najas gracillima": ("", "freshwater", "https://ohiodnr.gov/discover-and-learn/plants-trees/flowering-plants/thread-like-naiad",
        "Ohio DNR, Habitat, soft-water lakes"),
    "Nechamandra alternifolia": ("", "inland_water", "https://indiaflora-ces.iisc.ac.in/FloraPeninsular/plants.php?name=Nechamandra+alternifolia",
        "Herbarium JCB, Comments / notes"),
    "Vallisneria americana": (1, "fresh_low_salinity_submerged",
        "https://txmarspecies.tamug.edu/vegdetails.cfm?scinameID=Vallisneria+americana",
        "Texas A&M, Habitat and Characteristics"),
    "Ottelia ovalifolia": ("", "freshwater_mixed_leaves",
        "https://plantnet.rbgsyd.nsw.gov.au/cgi-bin/NSWfl.pl?lvl=sp&name=Ottelia~ovalifolia&page=nswfl",
        "NSW Flora Online, Description and Distribution and occurrence"),
    "Hydrocharis morsus-ranae": (0, "floating_inland",
        "https://www.dfo-mpo.gc.ca/species-especes/profiles-profils/european-frog-bit-hydrocharide-grenouillette-eng.html",
        "Fisheries and Oceans Canada, Description and Habitat"),
    "Vallisneria natans": (1, "lake_submerged", "10.1016/j.gecco.2020.e01330",
        "Title and Abstract, Yangtze floodplain lakes"),
}
KEYS = """sample scientific_name marine marine_broad submerged material_direct match author_form
source locator chen_sample s1_name s1_form fig2_label fig2_color fig2_form shared_run
species_context context_source context_locator possible_issues""".split()


def require(ok, why):
    if not ok:
        raise ValueError(why)


def read(name):
    with gzip.open(ROOT / "data/genetic" / name, "rt", encoding="utf-8") as inp:
        return list(csv.DictReader(inp, delimiter="\t"))


def table(content):
    with ZipFile(io.BytesIO(content)) as z:
        strings = ["".join(s.itertext()) for s in ET.fromstring(z.read("xl/sharedStrings.xml"))]
        result = {}
        for r in ET.fromstring(z.read("xl/worksheets/sheet1.xml")).findall(".//{*}row"):
            n = int(r.get("r"))
            if not 3 <= n <= 98:
                continue
            result[n] = {}
            for c in r:
                key = c.get("r").rstrip("0123456789")
                val = c.findtext("{*}v")
                result[n][key] = (strings[int(val)] if c.get("t") == "s" else val or "").strip()
        return result


def figure(pdf):
    colors = {}
    with pymupdf.open(stream=pdf, filetype="pdf") as doc:
        for block in doc[4].get_text("dict")["blocks"]:
            for line in block.get("lines", []):
                x, y = line["bbox"][:2]
                if 54 < y < 378 and 144 < x < 306:
                    label = "".join(s["text"] for s in line["spans"]).strip()
                    if " " in label and not re.match(r"N\d", label):
                        idx = round((y - 54.2) / 3.579) + 1
                        require(idx not in colors, "overlapping Fig. 2 labels")
                        colors[idx] = label, f"{line['spans'][0]['color']:06x}"
    require(set(colors) == set(range(1, 92)), "unexpected Fig. 2 layout")
    return colors


def empty(s):
    return dict.fromkeys(KEYS, "") | dict(sample=s["sample"], scientific_name=s["scientific_name"],
                                        material_direct=0, match="unknown")


def chen_rows(pdf, book):
    require(hashlib.sha256(pdf).hexdigest() == PDF and hashlib.sha256(book).hexdigest() == XLSX,
            "recheck new source versions")
    codes, colors = table(book), figure(pdf)
    result, runs = [], {}
    for s in read("chen_samples.tsv.gz"):
        n, i = int(s["row"]), int(s["figure_position"])
        r = codes[n]
        label, rgb = colors[i]
        require(r["D"] == s["sample_code"] and r["B"] == s["s1_name"] and label == s["label"],
                "source identity drift: " + s["sample"])
        require(RGB[rgb] == r["C"], "life-form discrepancy: " + label)
        marine = int(r["C"] == "Marine")
        submerged = int(r["C"] in {"Submersed", "Marine"})
        note, src, loc = CONTEXT.get(r["D"], ("", "", ""))
        row = empty(s) | dict(marine=marine, marine_broad=marine, submerged=submerged,
            material_direct=1, match="author_sample", author_form=r["C"], source=C,
            locator=f"Table S1 C{n}, sample D{n}, Fig. 2 tip {i}", chen_sample=s["sample"],
            s1_name=r["B"], s1_form=r["C"], fig2_label=label, fig2_color=rgb, fig2_form=RGB[rgb],
            species_context=note, context_source=src, context_locator=loc, possible_issues=s["possible_issues"])
        result.append(row)
        for run in re.findall(r"\b[DES]RR[0-9]+\b", r["H"]):
            require(run not in runs, "ambiguous Chen run " + run)
            runs[run] = row
    return result, runs


def project(chen, runs, target):
    for s in target:
        if s["order"] != "Alismatales":
            continue
        name = s["scientific_name"]
        row = empty(s)
        if len(name.split()) < 2 or name.split()[1].lower() in {"sp", "sp.", "spp.", "cf.", "aff."}:
            yield row
            continue
        direct = runs.get(s.get("accession", ""))
        same = [c for c in chen if c["scientific_name"] == name]
        if direct or len(same) == 1:
            c = direct or same[0]
            row = c | dict(sample=s["sample"], scientific_name=name,
                           match="shared_run" if direct else "same_name",
                           material_direct=int(bool(direct)), shared_run=s["accession"] if direct else "")
            if direct and c["scientific_name"] != name:
                row["possible_issues"] += "同一运行号在两研究中的名称不一致。"
        if name in MA:
            ma_value = int(name in MA_SEA)
            if row["marine"] != "":
                require(row["marine"] == ma_value, "Ma and Chen disagree")
            else:
                sub = 1 if ma_value or name == "Potamogeton acutifolius" else (0 if name in MA_FLOAT else "")
                row.update(marine=ma_value, marine_broad=ma_value, submerged=sub, match="ma_species",
                           source=M, locator="Fig. 2 diamonds and caption, Fig. 3a and legend",
                           author_form="seagrass" if ma_value else "non-seagrass")
        if name in SPECIES and row["marine"] == "":
            sub, meaning, src, loc = SPECIES[name]
            row.update(marine=0, marine_broad=0, submerged=sub, match="species_habitat",
                       source=src, locator=loc, species_context=meaning,
                       context_source=src, context_locator=loc)
        if name in SEA_CHECKLIST and row["marine"] == "":
            row.update(marine=1, marine_broad=1, submerged=1, match="species_checklist",
                       source=CHECKLIST, locator="Appendix Table 1, Global seagrass species",
                       author_form="seagrass")
        if name == "Ruppia maritima":
            row.update(marine=0, marine_broad=1, submerged=1, match="species_definition",
                       source=FL, locator="Widgeon Grass; broad definition " + BAY + " abstract",
                       species_context="euryhaline_submersed", context_source=SC,
                       context_locator="Widgeon Grass, habitat and salinity",
                       possible_issues="狭义名录与河口草床研究定义不同，材料采集处的盐度未知。")
        yield row


def write(tables):
    for name, rows, size in tables:
        require(len(rows) == len({x["sample"] for x in rows}) == size, "sample coverage")
        out = ROOT / "data/habitat" / (name+".tsv")
        out.parent.mkdir(exist_ok=True)
        with out.open("w", encoding="utf-8", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=KEYS, delimiter="\t", lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)


def main(pdf, book):
    chen, runs = chen_rows(pdf, book)
    tables = [("chen", chen, 91), ("zuntini", list(project(chen, runs, read("nuclear_samples.tsv.gz"))), 178)]
    kew = ROOT / "data/kew4/kew4_samples.tsv.gz"
    if kew.is_file():
        with gzip.open(kew, "rt", encoding="utf-8") as inp:
            target = list(csv.DictReader(inp, delimiter="\t"))
        projected = list(project(chen, runs, target))
        require(projected, "Kew 4.0: no matching Alismatales")
        tables.append(("kew4", projected, len(projected)))
    write(tables)


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit("python3 tools/habitat_chen.py article.pdf tables.xlsx")
    main(*(Path(path).read_bytes() for path in sys.argv[1:]))
