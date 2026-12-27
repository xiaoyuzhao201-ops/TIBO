"""Verify the native G31 transcript before publishing its new numeric counts."""

import argparse
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from tibo.challenge import read_transcript
from tibo.systematics import check_file, ensure
from tibo.windows import COUNTS, HOME
from tools.archive_panels import pack


def bundle(directory, out):
    meta = json.loads((COUNTS / "index.json").read_text())
    p = directory / "trials.json"
    ensure(check_file(p) == meta["native"], "different trial list")
    files = {
        "trials.json": p,
        "README.md": HOME / "README.md",
        "NOTICE.md": ROOT / "NOTICE.md",
        "LICENSE": ROOT / "LICENSE",
        "index.json": COUNTS / "index.json",
    }
    count = 0
    for item in json.loads(p.read_text())["trials"]:
        k = item["file"]
        ensure(k not in files and item["side"] in ("left", "right"), "trial list")
        data = read_transcript(directory, item)
        files[k] = directory / k
        count += len(data)
    ensure(count == 4600296 * 40 and len(files) == 9, "incomplete counts")
    pack(files, out, "TIBO-G31-windows")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--own", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    bundle(args.own, args.out)
