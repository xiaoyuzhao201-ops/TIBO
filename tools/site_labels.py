"""Optional CC0 search hints. No classification, sample or tree input is modified.

Usage after the private atlas has been built:
    python3 tools/site_labels.py --cache .work/names --out site/data/wikidata.tsv
A frozen extract is already in the public repository. Live updates may differ.
"""

import argparse
import csv
import hashlib
import json
import re
import subprocess
import time
from collections import defaultdict
from pathlib import Path


def search(names, cache):
    # Filter to taxon records with species rank. Language tags are kept verbatim.
    words = " ".join(map(json.dumps, names))
    query = (
        "SELECT DISTINCT ?name ?item ?label WHERE { VALUES ?name { "
        + words
        + " } ?item wdt:P225 ?name; wdt:P105 wd:Q7432; rdfs:label ?label. "
        'FILTER(LANG(?label) IN ("zh","zh-hans","zh-hant","en")) }'
    )
    path = cache / (hashlib.sha256(query.encode()).hexdigest() + ".json")
    if not path.exists():
        time.sleep(1.8)
        raw = subprocess.check_output(
            [
                "curl",
                "-fsSL",
                "--retry",
                "2",
                "--retry-max-time",
                "95",
                "--max-time",
                "65",
                "-A",
                "TIBO/0.1 (https://github.com/xiaoyuzhao201-ops/TIBO)",
                "-G",
                "https://query.wikidata.org/sparql",
                "--data-urlencode",
                "format=json",
                "--data-urlencode",
                "query=" + query,
            ]
        )
        json.loads(raw)["results"]["bindings"]
        path.write_bytes(raw)
    return json.loads(path.read_bytes())["results"]["bindings"]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--atlas", type=Path, default=Path("build/atlas"))
    parser.add_argument("--cache", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    args.cache.mkdir(parents=True, exist_ok=True)
    with (args.atlas / "records.tsv").open(encoding="utf-8") as file:
        names = sorted(
            {
                r["scientific_name"]
                for r in csv.DictReader(file, delimiter="\t")
                if r["match"] in ("accepted", "synonym")
                and re.fullmatch("[A-Z][A-Za-z-]+ [a-z-]+", r["scientific_name"])
            }
        )
    data = defaultdict(lambda: defaultdict(dict))
    for i in range(0, len(names), 125):
        batch = names[i : i + 125]
        for item in search(batch, args.cache):
            name = item["name"]["value"]
            entity = item["item"]["value"].rsplit("/", 1)[-1]
            lang = item["label"]["xml:lang"]
            value = item["label"]["value"].strip()
            if name not in batch or not re.fullmatch(r"Q[0-9]+", entity):
                raise ValueError(item)
            if (
                len(value) > 80
                or re.search(r"[\n\t\r<>]", value)
                or value.casefold() == name.casefold()
            ):
                continue
            if lang == "en" or re.search("[一-鿿]", value):
                data[name][entity][lang] = value
        print(f"{min(i + 125, len(names))}/{len(names)} names, {len(data)} with labels", flush=True)
    with args.out.open("x", encoding="utf-8") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        order = ("zh-hans", "zh", "zh-hant", "en")
        writer.writerow(["name", "wikidata", *order])
        for name, entities in sorted(data.items()):
            if len(entities) == 1:
                entity, values = next(iter(entities.items()))
                writer.writerow([name, entity, *(values.get(lang, "") for lang in order)])


if __name__ == "__main__":
    main()
