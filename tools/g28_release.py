"""Verify the 144 common-membership catalogs and package the public comparison tables."""

import argparse
import gzip
import json
import sys
from hashlib import sha256
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from tibo.common import ARCHIVE, SCOPES
from tibo.extensions import LAYERS
from tibo.placements import Positions
from tibo.registry import verify_files
from tibo.shared import REFERENCE, RESULTS
from tibo.systematics import ensure, rows
from tools.archive_panels import pack


def catalogs(path):
    tables = {}
    seen = set()
    count = 0
    for record in rows(REFERENCE / "canonical.tsv"):
        scope, level, n = record["scope"], record["level"], int(record["condition"])
        key = (scope, n, level)
        ensure(scope in SCOPES and level in LAYERS and n in (1, 2) and key not in seen, "catalog key")
        seen.add(key)
        name = f"{scope}-{n}-{level}.tsv.gz"
        p = path / name
        ensure(p.is_file() and not p.is_symlink(), f"missing table {name}")
        data = gzip.decompress(p.read_bytes())
        ensure(data.startswith(b"target\tnode\tstatus\tways\tlow\thigh\tshown\n"), "wrong format")
        ensure(
            sha256(data).hexdigest() == record["sha256"]
            and data.count(b"\n") == int(record["targets"]) + 1,
            f"incorrect {name}",
        )
        tables["comparisons/" + name] = p
        count += int(record["targets"])
    ensure(len(seen) == 144 and count == 1049544, "missing comparisons")
    print(len(tables), "tables", count, "comparisons")
    return tables


def primary():
    files = (
        "claims.tsv.gz",
        "comparisons.tsv.gz",
        "disputed.tsv",
        "sets.tsv.gz",
        "summary.json",
        "units.tsv.gz",
        "working.tsv.gz",
        "working.nwk",
        "strict.tsv.gz",
        "strict.nwk",
    )
    verify_files(RESULTS, files)
    stats = json.loads((RESULTS / "summary.json").read_text())["layers"]
    for layer in LAYERS:
        p = Positions(layer)
        ensure(p.joint([])["compatible"], "no simultaneous minima")
        for k, r in p.data.items():
            result = p.inspect(k)
            if r["status"] == "none":
                ensure(int(r["hops"]) + 2 == len(result["proof"]), "proof length")
                continue
            for prefix in ("min", "max"):
                for unit in ("units", "records"):
                    ensure(
                        int(r[prefix + "_" + unit]) == result[prefix + "imum"][unit], "membership size"
                    )
            if r["conflict"]:
                block = p.feature[r["shared_unit"]]
                other = p.lookup[r["conflict"]]
                ensure(p.h.groups[k].isdisjoint(p.h.groups[other]), "non-disjoint candidates")
                for x in (r, p.data[other]):
                    low, high = p.bands(x)[0][0], p.bands(x)[-1][1]
                    ensure(block in high - low, "competition not possible")
        ensure(len(p.data) == stats[layer]["targets"], "unmatched layer size")
        print(layer, len(p.data), "claims and membership queries")
    return {"results/" + key: RESULTS / key for key in (*files, "manifest.json")}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, help="folder with 144 compressed tables from --export")
    parser.add_argument("--out", type=Path, help="publishable ZIP, in a new or empty directory")
    args = parser.parse_args()
    data = catalogs(args.directory) | primary()
    data.update(
        {
            "README.md": ARCHIVE / "README.md",
            "NOTICE.md": ROOT / "NOTICE.md",
            "independent/canonical.tsv": REFERENCE / "canonical.tsv",
            "independent/certificates.tsv": REFERENCE / "certificates.tsv",
        }
    )
    if args.out:
        pack(data, args.out, "TIBO-G28-membership")


if __name__ == "__main__":
    main()
