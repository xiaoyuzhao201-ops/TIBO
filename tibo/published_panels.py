"""Read the archived numerical topologies, checking the original uncompressed hashes."""

import gzip
import json
from hashlib import sha256

from . import ROOT
from .systematics import check_file, ensure

ARCHIVE = ROOT / "study/topologies/sources.jsonl"
PANELS = {item["panel"]: item for item in map(json.loads, ARCHIVE.read_text().splitlines())}


def numerical(directory, panel):
    meta = PANELS[panel]
    folder = directory / panel
    ensure(
        check_file(folder / "manifest.tsv") == meta["manifest_sha256"], "incorrect marker manifest"
    )
    digest = sha256()
    seen = set()
    with gzip.open(folder / "topologies.tsv.gz", "rb") as f:
        header = f.readline()
        ensure(header == b"locus\ttree\n", "wrong numerical tree header")
        digest.update(header)
        for line in f:
            digest.update(line)
            locus, raw = line.rstrip(b"\n").split(b"\t")
            ensure(
                raw.endswith(b";") and locus not in seen and len(raw.split()) == 1,
                "invalid tree row",
            )
            seen.add(locus)
            yield locus.decode("ascii"), raw
    ensure(
        len(seen) == meta["loci"] and digest.hexdigest() == meta["numeric_sha256"],
        "unrecognised numerical panel",
    )
