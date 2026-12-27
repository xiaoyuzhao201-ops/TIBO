"""Recheck the four public ENA accession tables used for G5. Metadata fields only.

Pass a directory containing the four PRJEB*.tsv reports. No sequence, URLs to data files,
name or taxonomic fields are requested or accepted. Network access requires --fetch.
"""
import argparse
import csv
from hashlib import sha256
import io
import json
from pathlib import Path
import re
import subprocess

ROOT = Path(__file__).resolve().parents[1]
DIR = ROOT / "data" / "registry"
COLUMNS = ("run_accession","study_accession","sample_accession","secondary_sample_accession")
URL = ("https://www.ebi.ac.uk/ena/portal/api/filereport?accession={}&result=read_run"
       "&fields=study_accession,sample_accession,secondary_sample_accession,run_accession&format=tsv")
# Digest of sorted, tab-delimited data rows in COLUMNS order. ENA can reorder its responses.
PIN = {
    "PRJEB21674":"89bf74805c5a3bfd1e76533c9ef24de3f831b8907b8d9a849effc708d4d67717",
    "PRJEB4921":"9b36eeb715d435b8d795fe4ba677ed67169de90f94aced8d901e965d29b3378b",
    "PRJEB49212":"c836bd239daf344cf7037c6d9d4a847aad175a016bbfce44a726338434c220ed",
    "PRJEB8056":"03313113a2ddcc94f3907d77070f11e5a06a59d90cc6fd64939e88a2ce9736b2"
}


def load(cache, project, fetch):
    path = cache / (project+".tsv")
    if not path.is_file() and fetch:
        cache.mkdir(exist_ok=True,parents=True)
        body = subprocess.check_output(["curl","-q","-fsSL","--retry","2","--max-time","60",URL.format(project)])
        with path.open("xb") as out:
            out.write(body)
    table = csv.DictReader(io.StringIO(path.read_text()),delimiter="\t")
    if sorted(table.fieldnames or ())!=sorted(COLUMNS):
        raise ValueError("ENA metadata field drift")
    result=[]
    for r in table:
        if None in r or None in r.values():
            raise ValueError("row width")
        run,study,primary,secondary=(r[k] for k in COLUMNS)
        fields = " ".join((run,primary,secondary))
        if study!=project or not re.fullmatch(r"(?:ERR\d+ SAMEA\d+ ERS\d+|SRR\d+ SAMN\d+ SRS\d+)",fields):
            raise ValueError("expected sample accessions")
        result.append("\t".join((run,study,primary,secondary))+"\n")
    result.sort()
    if sha256("".join(result).encode()).hexdigest()!=PIN[project]:
        raise ValueError(f"{project} changed, preserve this version and review a new release")
    return result


def extract(cache, fetch=False):
    all_records=[]
    sources=[]
    for project,checksum in PIN.items():
        records=load(cache,project,fetch)
        all_records.extend(records)
        sources.append(dict(project=project,url=URL.format(project),rows=len(records),sorted_rows_sha256=checksum))
    for i in (0,2,3):
        if len({r.split("\t")[i] for r in all_records})!=len(all_records):
            raise ValueError("non-unique mapping in this snapshot")
    report=("\t".join(COLUMNS)+"\n"+"".join(sorted(all_records))).encode()
    summary=dict(archive="European Nucleotide Archive, EMBL-EBI",retrieved="2026-12-26",
        terms="https://www.ebi.ac.uk/about/terms-of-use/",
        scope="Four metadata-only file reports. Local injectivity does not imply global uniqueness.",
        sources=sources,rows=len(all_records),sha256=sha256(report).hexdigest())
    return {"ena.tsv":report,"source.json":(json.dumps(summary,indent=2)+"\n").encode()}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("cache",type=Path)
    p.add_argument("--fetch",action="store_true")
    p.add_argument("--output",type=Path,help="new files in this directory, default compares the pinned tables")
    args=p.parse_args()
    tables=extract(args.cache,args.fetch)
    for name,blob in tables.items():
        if args.output:
            args.output.mkdir(exist_ok=True,parents=True)
            with (args.output/name).open("xb") as stream:
                stream.write(blob)
        elif (DIR/name).read_bytes()!=blob:
            raise ValueError("local registry drift "+name)
        print(name,len(blob),sha256(blob).hexdigest())
