"""Reconcile TIBO's 22 specimen labels against a pinned Kew WCVP release.

The POWO checks below are curated facts, not results of automated page scraping.
Run with the original ZIP and redirect stdout to regenerate the JSON.
"""
import csv
import hashlib
import json
from pathlib import Path
import sys
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parents[1]
SOURCE = {
    "title": "World Checklist of Vascular Plants",
    "authors": "Govaerts R. (ed.), Royal Botanic Gardens, Kew",
    "url": "https://sftp.kew.org/pub/data-repositories/WCVP/wcvp.zip",
    "doi": "10.34885/egs6-cp24",
    "version": "2026-06-04",
    "accessed": "2026-12-26",
    "license": "CC BY 3.0",
    "sha256": "d32ea2b3a85e489b14e83bcc9eae7274532e1d113753f7be290d4b2dfde573fa",
    "member": "wcvp_names.csv",
}
# POWO indexed record headings, accepted status and IPNI name identifiers.
ACCEPTED = {
    "Cymodocea nodosa": ("602935-1", "(Ucria) Asch."),
    "Posidonia oceanica": ("603103-1", "(L.) Delile"),
    "Potamogeton acutifolius": ("67836-3", "Link"),
    "Zostera marina": ("603618-1", "L."),
    "Aponogeton lakhonensis": ("82954-1", "A.Camus"),
    "Thalassia testudinum": ("431950-1", "Banks & Sol. ex K.D.Koenig"),
    "Najas minor": ("603043-1", "All."),
    "Butomus umbellatus": ("58290-1", "L."),
    "Spirodela polyrhiza": ("526250-1", "(L.) Schleid."),
    "Wolffia australiana": ("148868-3", "(Benth.) Hartog & Plas"),
    "Alisma plantago-aquatica": ("30019518-2", "L."),
    "Enhalus acoroides": ("160634-3", "(L.f.) Royle"),
    "Halophila ovalis": ("431761-1", "(R.Br.) Hook.f."),
    "Aponogeton abyssinicus": ("602839-1", "Hochst. ex A.Rich."),
    "Triglochin maritima": ("258178-2", "L."),
    "Zostera muelleri": ("603622-1", "Irmisch ex Asch."),
    "Zostera japonica": ("699880-1", "Asch. & Graebn."),
    "Potamogeton crispus": ("323116-2", "L."),
    "Maundia triglochinoides": ("602981-1", "F.Muell."),
    "Scheuchzeria palustris": ("603500-1", "L."),
    "Lemna minor": ("526194-1", "L."),
    "Tofieldia thibetica": ("542313-1", "Franch."),
}


def require(test, message):
    if not test:
        raise ValueError(message)


def select(z, wanted, column):
    """Filter by exact WCVP columns. Only decode the small matched set."""
    with z.open(SOURCE["member"]) as rows:
        fields = rows.readline().decode().strip().split("|")
        idx = fields.index(column)
        wanted = {v.encode() for v in wanted if v}
        for line in rows:
            if line.split(b"|", idx + 1)[idx] in wanted:
                values = next(csv.reader([line.decode()], delimiter="|"))
                require(len(values) == len(fields), "invalid row width")
                record = dict(zip(fields, values))
                require(record[column].encode() in wanted, "ambiguous match")
                yield record


def authority(row):
    require(row["ipni_id"] and row["ipni_id"] == row["powo_id"], row["taxon_name"])
    lsid = "urn:lsid:ipni.org:names:" + row["ipni_id"]
    return {
        "authors": row["taxon_authors"],
        "lsid": lsid,
        "url": "https://powo.science.kew.org/taxon/" + lsid,
        "wcvp_id": row["plant_name_id"],
    }


def extract(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1048576), b""):
            digest.update(block)
    require(digest.hexdigest() == SOURCE["sha256"], "WCVP version differs; re-audit before import")
    lines = (ROOT / "data/taxa.psv").read_text(encoding="utf-8").splitlines()
    labels = [s.split("|") for s in lines if s and not s.startswith("#")]
    families = {r[0]: r[1] for r in labels if r[3] == "family"}
    targets = [r for r in labels if r[1] in ACCEPTED and r[0].startswith("s")]
    require(len(targets) == len({r[1] for r in targets}) == 22, "taxon selection changed")
    with ZipFile(path) as z:
        matches = list(select(z, set(ACCEPTED) | {"Zostera angustifolia"}, "taxon_name"))
        ids = {r[k] for r in matches for k in ("parent_plant_name_id", "basionym_plant_name_id")}
        links = {r["plant_name_id"]: r for r in select(z, ids, "plant_name_id")}
    records = []
    for taxon, original, _, family, _, aliases in targets:
        key, author = ACCEPTED[original]
        hit, = [r for r in matches if r["taxon_name"] == original and r["taxon_status"] == "Accepted"]
        require(hit["taxon_rank"] == "Species" and hit["plant_name_id"] == hit["accepted_plant_name_id"], original)
        require((hit["ipni_id"], hit["taxon_authors"]) == (key, author), original)
        parent = links[hit["parent_plant_name_id"]]
        require(parent["taxon_rank"] == "Genus" and parent["taxon_status"] == "Accepted", original)
        require(parent["taxon_name"] == hit["genus"] and
                parent["family"] == hit["family"] == families[family], original)
        synonyms = []
        if hit["basionym_plant_name_id"]:
            synonyms.append(("basionym", links[hit["basionym_plant_name_id"]]))
        if original == "Zostera marina":
            alt, = [r for r in matches if r["ipni_id"] == "603610-1"]
            require(alt["taxon_name"] + " " + alt["taxon_authors"] in aliases.split(";"), original)
            synonyms.append(("synonym", alt))
        for kind, row in synonyms:
            require(row["taxon_status"] == "Synonym" and row["accepted_plant_name_id"] == hit["plant_name_id"], original)
            if kind == "basionym":
                require(row["homotypic_synonym"] == "T", original)
        records.append({
            "taxon": taxon, "original": original, "status": "accepted",
            "accepted": hit["taxon_name"], **authority(hit),
            "genus": hit["genus"], "family": hit["family"],
            "genus_lsid": authority(parent)["lsid"],
            "synonyms": [{"kind": kind, "rank": row["taxon_rank"].lower(),
                          "name": row["taxon_name"], **authority(row)} for kind, row in synonyms],
        })
    return {"source": SOURCE, "records": records}


if __name__ == "__main__":
    print(json.dumps(extract(Path(sys.argv[1])), indent=2, ensure_ascii=False))
