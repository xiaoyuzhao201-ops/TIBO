"""Build a named public data bundle from a frozen, explicit file list."""

import argparse
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from tibo.systematics import check_file, ensure
from tools.archive_panels import pack


def selected(manifest):
    files = {}
    for line in manifest.read_text(encoding="utf-8").splitlines():
        digest, sep, key = line.partition("  ")
        ensure(sep and re.fullmatch(r"[a-f0-9]{64}", digest), "invalid digest")
        p = ROOT / key
        ensure(
            key not in files
            and key != "CONTENTS.sha256"
            and re.fullmatch(r"[A-Za-z0-9_-][A-Za-z0-9_./-]*", key)
            and all(x and x[0] != "." for x in key.split("/"))
            and p.resolve(strict=True) == p
            and p.is_file(),
            "invalid path",
        )
        ensure(check_file(p) == digest, "unexpected file contents " + key)
        files[key] = p
    ensure({"LICENSE", "NOTICE.md"} <= files.keys(), "missing rights or credits")
    return files


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("manifest", type=Path, help="tools/bundles/TIBO-*.sha256")
    p.add_argument("out", type=Path)
    args = p.parse_args()
    name = args.manifest.stem
    ensure(re.fullmatch(r"TIBO-(?:G|TEL)[0-9]+-[a-z-]+", name), "incorrect bundle name")
    pack(selected(args.manifest), args.out, name)


if __name__ == "__main__":
    main()
