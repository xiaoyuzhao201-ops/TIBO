"""G106. Extract archive identifiers and verify run to registration links, without sequences."""

import argparse
from hashlib import sha256
from pathlib import Path
from xml.etree.ElementTree import fromstring

from .benchmark import deliver
from .orchid_counts import HOME, ORDER, STUDY
from .systematics import ensure, rows, tsv


def collect(directory):
    urls = {}

    def get(code):
        raw = (directory / (code + ".xml")).read_bytes()
        urls[code] = {
            "accession": code,
            "url": "https://www.ebi.ac.uk/ena/browser/api/xml/" + code,
            "sha256": sha256(raw).hexdigest(),
        }
        return fromstring(raw)

    data = []
    for r in rows(STUDY / "g67/counts/materials.tsv"):
        if r["record"] not in ORDER:
            continue
        run = get(r["accession"])
        exp = run.find(".//EXPERIMENT_REF").get("accession")
        info = get(exp)
        sid = info.find(".//SAMPLE_DESCRIPTOR").get("accession")
        study = info.find(".//STUDY_REF").get("accession")
        sample = get(sid)
        project = get(study)
        attrs = {
            a.findtext("TAG"): a.findtext("VALUE")
            for a in sample.findall(".//SAMPLE_ATTRIBUTE")
        }
        ensure(
            sample.findtext(".//SCIENTIFIC_NAME") == r["scientific_name"], "wrong taxon"
        )
        data.append(
            {
                k: r[k]
                for k in (
                    "record",
                    "tip",
                    "unit",
                    "row",
                    "scientific_name",
                    "accession",
                )
            }
            | {
                "experiment": exp,
                "sample": sid,
                "biosample": sample.findtext('.//EXTERNAL_ID[@namespace="BioSample"]'),
                "study": study,
                "project": project.findtext(".//PRIMARY_ID"),
                "pubmed": project.findtext('.//XREF_LINK[DB="PUBMED"]/ID', ""),
                "date": attrs.get("collection_date", ""),
                "isolate": attrs.get("isolate", ""),
                "voucher_field": int(any("voucher" in k.lower() for k in attrs)),
            }
        )
    ensure(len(data) == 4 and len(urls) == 15, "wrong archive set")
    return {
        "materials.tsv": tsv(data),
        "sources.tsv": tsv([urls[k] for k in sorted(urls)]),
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--ena", type=Path, required=True)
    p.add_argument("--out", type=Path)
    a = p.parse_args()
    print(deliver(a.out or HOME / "evidence", collect(a.ena), a.out is None))
