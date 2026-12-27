"""Validate nine numeric panels and optionally create the public research archives.

This script reads only the allowlisted counts, numerical topologies, source
manifests and project credits. It does not retrieve upstream studies.
"""

import argparse
import gzip
import hashlib
import json
import re
import sys
from pathlib import Path
from zipfile import ZIP_DEFLATED, ZIP_STORED, ZipFile, ZipInfo

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from tibo.systematics import check_file, ensure


def digest(data):
    return hashlib.sha256(data).hexdigest()


def panels(directory):
    meta = ROOT / "study/topologies"
    paths = {
        "README.md": meta / "README.md",
        "sources.jsonl": meta / "sources.jsonl",
        "NOTICE.md": ROOT / "NOTICE.md",
    }
    entries = [json.loads(line) for line in (meta / "sources.jsonl").read_text().splitlines()]
    seen = set()
    for row in entries:
        key = row["panel"]
        ensure(re.fullmatch("[a-z0-9-]+", key) and key not in seen, "invalid panel")
        seen.add(key)
        manifest = directory / key / "manifest.tsv"
        table = directory / key / "topologies.tsv.gz"
        for p in (manifest, table):
            ensure(p.is_file() and not p.is_symlink(), f"missing or linked {p}")
            paths[f"data/{key}/{p.name}"] = p
        ensure(
            check_file(manifest) == row["manifest_sha256"] and check_file(table) == row["gzip_sha256"],
            f"incorrect panel files for {key}",
        )
        with gzip.open(table, "rb") as f:
            raw = f.read()
        ensure(
            digest(raw) == row["numeric_sha256"] and raw.count(b"\n") == row["loci"] + 1,
            f"incorrect uncompressed contents for {key}",
        )
        ensure(raw.startswith(b"locus\ttree\n"), "unknown table")
        for line in raw.splitlines()[1:]:
            locus, tree = line.split(b"\t")
            ensure(locus.isdigit() and re.fullmatch(rb"[(0-9),]+;", tree), "non-numeric tree")
        print(key, row["loci"], row["tips"])
    ensure(len(seen) == 9 and sum(r["loci"] for r in entries) == 4595, "wrong release")
    return paths


def pack(paths, out, name):
    out.mkdir(parents=True, exist_ok=True)
    path = out / (name + ".zip")
    expected = {k: check_file(p) for k, p in sorted(paths.items())}
    checks = "".join(f"{v}  {k}\n" for k, v in expected.items()).encode()
    with ZipFile(path, "x") as z:
        for key in [*expected, "CONTENTS.sha256"]:
            info = ZipInfo(name + "/" + key, date_time=(2026, 12, 27, 0, 0, 0))
            info.create_system = 3
            info.external_attr = 0o100644 << 16
            data = checks if key == "CONTENTS.sha256" else paths[key].read_bytes()
            z.writestr(info, data, compress_type=ZIP_STORED if key.endswith(".gz") else ZIP_DEFLATED)
    with ZipFile(path) as z:
        ensure(
            len(z.namelist()) == len(expected) + 1 and z.read(name + "/CONTENTS.sha256") == checks,
            "contents",
        )
        for k, v in expected.items():
            ensure(digest(z.read(name + "/" + k)) == v, "packaged data differ")
    h = check_file(path)
    with path.with_name(path.name + ".sha256").open("x", encoding="ascii") as f:
        f.write(f"{h}  {path.name}\n")
    print(name, path.stat().st_size, h)


def transcript(edition, cells, out):
    meta = ROOT / "study" / edition
    config = json.loads((cells / "trials.json").read_text())
    ensure(check_file(meta / "inputs/manifest.json") == config["inputs"], "wrong input version")
    paths = {
        "trials.json": cells / "trials.json",
        "README.md": meta / "README.md",
        "NOTICE.md": ROOT / "NOTICE.md",
    }
    for trial in config["trials"]:
        key = trial["file"]
        ensure(
            re.fullmatch(r"[a-z0-9_-]+\.bin\.gz", key) and key not in paths, "invalid transcript name"
        )
        paths[key] = cells / key
        with gzip.open(paths[key], "rb") as f:
            b = f.read()
        ensure(len(b) == trial["bytes"] and digest(b) == trial["sha256"], "transcript changed")
    if edition == "g24":
        from tibo.benchmark import build

        build(meta, cells, True)
    elif edition == "g25":
        from tibo.exterior import edition as check_edition

        check_edition(meta, cells)
    elif edition == "g33":
        from tibo.kew_reuse import reuse
        from tibo.kew_votes import recount

        paths["LICENSE"] = ROOT / "LICENSE"
        paths["index.json"] = meta / "counts/index.json"
        recount(cells)
        reuse(cells)
    else:
        raise ValueError("unknown study")
    pack(paths, out, "TIBO-" + edition.upper() + "-quartets")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    a = p.add_mutually_exclusive_group(required=True)
    a.add_argument("--verify", type=Path, metavar="PANELS")
    a.add_argument("--g24", type=Path, metavar="TRANSCRIPTS")
    a.add_argument("--g25", type=Path, metavar="TRANSCRIPTS")
    a.add_argument("--g33", type=Path, metavar="TRANSCRIPTS")
    p.add_argument("--out", type=Path, help="write a ZIP and .sha256 in this directory")
    args = p.parse_args()
    if args.g24 or args.g25 or args.g33:
        ensure(args.out, "provide --out")
        edition = next(k for k in ("g24", "g25", "g33") if getattr(args, k))
        transcript(edition, getattr(args, edition), args.out)
    else:
        files = panels(args.verify)
        if args.out:
            pack(files, args.out, "TIBO-numeric-trees-r1")
