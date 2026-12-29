"""G46. Recover exact per-locus counts for the two recorded G45 branches."""

import gzip
import json
from collections import defaultdict
from hashlib import sha256

from study.g40.constraints.history import check, read
from study.g40.constraints.provenance import CELL, decide

from .study_removal_sources import ORIGINAL, SOURCES


def panel_blocks(archive, base, alt, markers):
    for panel in SOURCES:
        standard = panel in ORIGINAL
        directory = base if standard else alt
        study = archive.study / ("g40" if standard else "g41")
        sha = {
            (r["node"], r["question"]): r["sha256"]
            for r in read(study / "counts/ledger.tsv.gz")
            if r["panel"] == panel
        }
        meta = json.loads((directory / "manifest.json").read_text())
        genes = markers[panel.split("-")[0]]
        check(meta["panels"][panel]["loci"] == genes, "locus order mismatch")
        with (directory / (panel + ".bin.gz")).open("rb") as f:
            for r in read(directory / (panel + ".tsv")):
                k, q = r["node"], r["question"]
                if (panel, k, q, 0) not in archive.key:
                    continue
                f.seek(int(r["offset"]))
                data = gzip.decompress(f.read(int(r["bytes"])))
                width = int(r["units"])
                check(
                    sha256(data).hexdigest() == sha[k, q]
                    and len(data) == len(genes) * width * CELL.size,
                    "integer provenance",
                )
                yield (panel, k, q), data, width


def controls(archive, location, base, alt):
    check((base is None) == (alt is None), "use both original count directories")
    markers = defaultdict(list)
    for r in read(archive.study / "g40/counts/markers.tsv.gz"):
        series = markers[r["panel"].split("-")[0]]
        check(int(r["position"]) == len(series), "nonsequential marker")
        series.append(r["locus"])
    if base is None:
        stored = iter(read(location / "key_counts.tsv.gz"))
    else:
        raw = {key: (d, w) for key, d, w in panel_blocks(archive, base, alt, markers)}
    counts = []
    profiles = []
    for number, ((p, k, q, j), (index, block, row)) in enumerate(
        sorted(archive.key.items())
    ):
        cells = []
        for pos, gene in enumerate(markers[p.split("-")[0]]):
            if base is None:
                entry = next(stored)
                check(
                    (int(entry["profile"]), int(entry["position"]), entry["locus"])
                    == (number, pos, gene),
                    "misaligned entry",
                )
                cell = tuple(
                    int(entry[c]) for c in ("x", "z", "y", "d", "A", "B", "C", "U")
                )
            else:
                data, width = raw[p, k, q]
                cell = CELL.unpack_from(data, CELL.size * (width * pos + j))
            x, z, y, d, *v = cell
            check(min(cell) >= 0 and x * z * y * d == sum(v), "four-way denominator")
            counts.append((number, pos, gene, *cell))
            cells.append(v)
        outcomes = []
        for half in (None, 0, 1):
            votes = [
                v
                for i, v in enumerate(cells)
                if sum(v) and (half is None or half == i % 2)
            ]
            outcomes.extend((str(len(votes)), decide(votes)))
        check(
            outcomes == [row[h] for h in ("n", "vote", "n0", "half0", "n1", "half1")],
            "key branch vote",
        )
        profiles.append(
            (number, p, index, k, block, q, row["unit"], row["record"], j, *outcomes)
        )
    if base is None:
        check(next(stored, None) is None, "extra stored cell")
    return profiles, counts
