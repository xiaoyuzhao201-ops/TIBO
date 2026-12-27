"""Phylogenetic evidence, name usages and published classifications live in separate layers."""
from pathlib import Path
import csv
import gzip
import io
import json
from hashlib import sha256
from .. import ROOT

DATA = ROOT/"data"
REF = DATA/"taxonomy"
GEN = DATA/"genetic"
DEFAULT = ROOT/"build"/"classification"


def ensure(condition, message):
    if not condition:
        raise ValueError(message)


def rows(path):
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        ensure(reader.fieldnames and len(set(reader.fieldnames)) == len(reader.fieldnames), f"bad header: {path}")
        for item in reader:
            ensure(None not in item and None not in item.values(), f"malformed line {path}:{reader.line_num}")
            yield item


def tsv(items, fields=None):
    output = io.StringIO()
    writer = None
    for row in items:
        if writer is None:
            writer = csv.DictWriter(output, fields or list(row), delimiter="\t", lineterminator="\n")
            writer.writeheader()
        writer.writerow(row)
    return output.getvalue()


def check_file(path):
    h = sha256()
    with open(path,"rb") as f:
        for chunk in iter(lambda:f.read(1024*1024),b""):
            h.update(chunk)
    return h.hexdigest()


def dump(obj):
    return json.dumps(obj, ensure_ascii=False, indent=2, allow_nan=False)+"\n"
# Public names used by both the portable files and the read-only database views.
COMBINED=("synthesis","balanced")
DERIVATIONS=("genetic","core","ena",*COMBINED,"locus","inferred")
HIERARCHIES=("tibo",*DERIVATIONS)
