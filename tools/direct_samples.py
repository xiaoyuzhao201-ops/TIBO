"""Check literal BioSample / secondary accessions in the two public plant tables."""
from pathlib import Path
from hashlib import sha256
from urllib.parse import urlencode
import argparse
import re
import subprocess
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent), str(HERE)]
from tibo.systematics import DATA, GEN, rows, ensure, tsv
from tibo.systematics.materials import identities
from other_registrations import SEARCH
from voucher_reports import DIR

FIELDS = "sample_accession,secondary_sample_accession,scientific_name,tax_id,specimen_voucher".split(",")
KEY = re.compile(r"(?:SAM[NDE]A?|[SED]RS)[0-9]+")


def targets(folder=DIR):
    names = set()
    for study, p in (("kew4", DATA/"kew4"), ("nuclear", GEN)):
        for r in rows(p/(study+"_samples.tsv.gz")):
            k = r["accession"]
            if KEY.fullmatch(k) and not identities(study, r):
                names.add(k)
    # Recover a missing primary only via an explicit public secondary ID.
    for r in rows(folder/"additional.tsv.gz"):
        if not r["sample_accession"] and KEY.fullmatch(r["secondary_sample_accession"]):
            names.add(r["secondary_sample_accession"])
    return sorted(names)


def batches(keys):
    for field, match in (("sample_accession", True), ("secondary_sample_accession", False)):
        items = [k for k in keys if k.startswith("SAM") == match]
        for i in range(0, len(items), 30):
            ask = items[i:i+30]
            query = " OR ".join(field+"="+k for k in ask)
            url = SEARCH+"?"+urlencode(dict(result="sample", query=query, fields=",".join(FIELDS),
                                            format="tsv", limit=len(ask)+2))
            yield field, ask, url


def collect(cache, out):
    cache.mkdir(exist_ok=True, parents=True)
    out.mkdir(exist_ok=True, parents=True)
    found, evidence = {}, []
    for field, ask, url in batches(targets(out)):
        path = cache/(sha256(url.encode()).hexdigest()[:20]+".tsv")
        if not path.exists():
            dest = path.with_suffix(".part")
            subprocess.run(["curl","-fLsS","--max-time","60","--retry","2",url,"-o",str(dest)],check=True)
            ensure(dest.read_text().splitlines()[0].split("\t")==FIELDS, "unexpected ENA fields")
            dest.replace(path)
        values = sorted(rows(path), key=lambda r:r[field])
        for r in values:
            k = r[field]
            ensure(k in ask and k not in found and list(r)==FIELDS and None not in r.values(),
                   "sample mismatch or ambiguity")
            found[k] = dict(requested=k, **r)
        evidence.append(dict(requested=",".join(ask), returned=",".join(r[field] for r in values),
                              sorted_sha256=sha256(tsv(values).encode()).hexdigest(), url=url))
    (out/"direct.tsv").write_text(tsv(found[k] for k in sorted(found)))
    (out/"direct-sources.tsv").write_text(tsv(evidence))
    (out/"direct-missing.txt").write_text("".join(k+"\n" for k in targets(out) if k not in found))


def verify(folder):
    data = list(rows(folder/"direct.tsv"))
    entries = {r["requested"]:r for r in data}
    keys = targets(folder)
    ensure(len(entries)==len(data) and set(entries)<=set(keys), "duplicated sample")
    ensure([k for k in keys if k not in entries]==(folder/"direct-missing.txt").read_text().splitlines(),
           "direct sample coverage")
    for r, (field, ask, url) in zip(rows(folder/"direct-sources.tsv"), batches(keys), strict=True):
        result = [k for k in ask if k in entries]
        body = tsv({f: entries[k][f] for f in FIELDS} for k in result)
        ensure(r["requested"]==",".join(ask) and r["returned"]==",".join(result) and r["url"]==url
               and r["sorted_sha256"]==sha256(body.encode()).hexdigest()
               and all(entries[k][field]==k for k in result), "sample source changed")
    print("direct", len(keys), len(data), "missing", len(keys)-len(data))


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--verify", type=Path, default=DIR)
    a = parser.parse_args()
    if a.cache:
        if not a.output:
            parser.error("retrieval needs a separate output folder")
        collect(a.cache, a.output)
    verify(a.output or a.verify)
