"""Build a separate, species-level WCVP sensitivity layer for missing tips only."""
import csv
import gzip
from collections import defaultdict, Counter
from hashlib import sha256
from pathlib import Path
import sys
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parents[1] / "data"
WCVP = "d32ea2b3a85e489b14e83bcc9eae7274532e1d113753f7be290d4b2dfde573fa"
TABLES = {
    "nuclear": ("habitat/zuntini.tsv", "genetic/nuclear_samples.tsv.gz",
                "4c9a83f5cb2d8af4d6d56428f327c8c6a504f01518414eec3d5899dd185d8a7c"),
    "kew4": ("habitat/kew4.tsv", "kew4/kew4_samples.tsv.gz",
             "9169d4a4b4e0a4da79b8868d093b665e859695aad14a72cd292d1464111043ca"),
}
# Exact whole descriptions. Optional subshrub-only support is marked separately.
GROUPS = {
    "climbing": {"climber", "liana", "climbing shrub", "climbing subshrub"},
    "epiphytic": {"epiphyte", "hemiepiphyte", "epiphytic subshrub",
                   "hemiepiphytic subshrub"},
    "tree_shrub": {"shrub", "shrub or tree", "scrambling tree"},
    "chamaephyte": {"subshrub", "subshrub or shrub", "subshrub or epiphyte"},
}
RULES = {term: group for group, terms in GROUPS.items() for term in terms}


def require(value, error):
    if not value:
        raise ValueError(error)


def inputs():
    combined, accessions = [], defaultdict(set)
    for tree, (obs, samples, expected) in TABLES.items():
        require(sha256((ROOT / obs).read_bytes()).hexdigest() == expected, obs)
        with gzip.open(ROOT / samples, "rt", encoding="utf-8") as f:
            indexed = {s["sample"]: s for s in csv.DictReader(f, delimiter="\t")
                       if s["order"] == "Alismatales"}
        with (ROOT / obs).open(encoding="utf-8") as f:
            for row in csv.DictReader(f, delimiter="\t"):
                s = indexed.pop(row["sample"])
                require(s["scientific_name"] == row["scientific_name"], s["sample"])
                accessions[s["accession"]].add(s["scientific_name"])
                combined.append((tree, row, s))
        require(not indexed, "incomplete habitat table")
    return combined, accessions


def lookup(path, wanted):
    require(sha256(path.read_bytes()).hexdigest() == WCVP, "WCVP release changed")
    records = defaultdict(list)
    with ZipFile(path).open("wcvp_names.csv") as f:
        columns = f.readline().decode().strip().split("|")
        pos = columns.index("taxon_name")
        for b in f:
            if b.split(b"|", pos + 1)[pos] in wanted:
                fields = next(csv.reader([b.decode()], delimiter="|"))
                require(len(fields) == len(columns), "invalid WCVP row")
                w = dict(zip(columns, fields))
                records[w["taxon_name"]].append(w)
    return records


def compare_accession(s, w, labels, records):
    """Reject conflicting species, allow an earlier genus-only label or verified synonym."""
    notes = []
    for label in sorted(labels - {s["scientific_name"]}):
        if label == s["genus"] + " sp.":
            notes.append("older_genus_label=" + label)
        elif len(records[label]) == 1 and records[label][0]["taxon_status"] == "Synonym" and (
                records[label][0]["accepted_plant_name_id"] == w["plant_name_id"]):
            notes.append("same_accepted_id=" + label)
        else:
            return None
    return ", ".join(notes)


def collect(path):
    rows, labels = inputs()
    records = lookup(path, {s["scientific_name"].encode() for _, _, s in rows})
    result = []
    for tree, row, s in rows:
        name = s["scientific_name"]
        if len(records[name]) != 1:
            continue
        w = records[name][0]
        term = w["lifeform_description"]
        if term not in RULES:
            continue
        require(row["marine"] != "1" and row["marine_broad"] != "1", "positive conflict")
        if row["marine"] or row["marine_broad"] or row["possible_issues"] or s.get("review_flag"):
            continue
        if not (w["taxon_status"] == "Accepted" and w["taxon_rank"] == "Species"
                and w["plant_name_id"] == w["accepted_plant_name_id"]
                and w["genus"] == s["genus"] and w["family"] == s["family"]
                and w["reviewed"] == "Y" and s.get("manifest_name", name) == name
                and name == w["genus"] + " " + w["species"]
                and not any(w[k] for k in ("genus_hybrid", "species_hybrid", "hybrid_formula",
                                           "nomenclatural_remarks"))):
            continue
        note = compare_accession(s, w, labels[s["accession"]], records)
        if note is None:
            continue
        result.append(dict(study=tree, sample=s["sample"], scientific_name=name,
            wcvp_id=w["plant_name_id"], lifeform=term, marine=0,
            source="https://doi.org/10.34885/egs6-cp24",
            locator=f"WCVP v16 wcvp_names.csv plant_name_id={w['plant_name_id']} lifeform_description",
            material_direct=0, evidence=RULES[term],
            powo_url="https://powo.science.kew.org/taxon/urn:lsid:ipni.org:names:" + w["powo_id"],
            accession=s["accession"], name_note=note))
    return result


def main(path):
    result = collect(path)
    for tree, counts in (("nuclear", (20, 24)), ("kew4", (41, 53))):
        items = [r for r in result if r["study"] == tree]
        counts_by_rule = Counter(r["evidence"] for r in items)
        print(tree, counts_by_rule)
        require((len(items) - counts_by_rule["chamaephyte"], len(items)) == counts, tree)
    out = ROOT / "ecology-extra/wcvp.tsv"
    out.parent.mkdir(exist_ok=True)
    with out.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(result[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(result)


if __name__ == "__main__":
    main(Path(sys.argv[1]))
