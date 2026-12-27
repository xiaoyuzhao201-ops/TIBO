"""Recount published G27 panels, check both study versions, or package the G27 transcript."""

import argparse
import json
import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from tibo.revision import verify
from tibo.scoped import HOME, STAGES
from tibo.systematics import check_file, ensure
from tools import g23_replay, g25_replay
from tools.archive_panels import pack, panels


def recount(trees, out):
    panels(trees)
    out.mkdir(parents=True, exist_ok=False)
    for s in STAGES:
        path = HOME / s / "inputs"
        replay = g25_replay.main if s == "g25" else g23_replay.make
        replay(path, trees, out / s)
    return out


def audit(trees, cells):
    from tempfile import TemporaryDirectory

    with TemporaryDirectory() as temp:
        for s in STAGES:
            subprocess.run(
                [
                    sys.executable,
                    "-IB",
                    ROOT / "tools/independent/recount.py",
                    "--study",
                    s,
                    "--trees",
                    trees,
                    "--inputs",
                    HOME / s / "inputs",
                    "--trials",
                    cells / s,
                    "--build",
                    temp,
                ],
                check=True,
            )


def package(cells, out):
    data = {
        "NOTICE.md": ROOT / "NOTICE.md",
        "README.md": HOME / "README.md",
        "transcripts.json": HOME / "transcripts.json",
    }
    expected = json.loads((HOME / "transcripts.json").read_text())
    for s in STAGES:
        trial = cells / s / "trials.json"
        ensure(check_file(trial) == expected[s]["new"], "unexpected ledger")
        data[s + "/trials.json"] = trial
        for item in json.loads(trial.read_text())["trials"]:
            name = item["file"]
            ensure(
                re.fullmatch(r"[a-z0-9_-]+\.bin\.gz", name) and s + "/" + name not in data,
                "unexpected file",
            )
            data[s + "/" + name] = cells / s / name
    pack(data, out, "TIBO-G27-quartets")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    mode = ap.add_mutually_exclusive_group(required=True)
    mode.add_argument("--recount", type=Path, help="write a fresh transcript suite here")
    mode.add_argument("--cells", type=Path, help="inspect an existing G27 transcript suite")
    ap.add_argument("--trees", type=Path, help="extracted TIBO-numeric-trees-r1/data")
    ap.add_argument("--previous", type=Path, nargs=3, metavar=("G23", "G24", "G25"), required=True)
    ap.add_argument("--independent", action="store_true")
    ap.add_argument("--zip", type=Path, help="write an archive after verification")
    a = ap.parse_args()
    if (a.recount or a.independent) and not a.trees:
        ap.error("pass --trees to recount from numeric panels")
    cells = recount(a.trees, a.recount) if a.recount else a.cells
    current = {s: cells / s for s in STAGES}
    previous = dict(zip(STAGES, a.previous, strict=True))
    verify(HOME, previous, current)
    if a.independent:
        audit(a.trees, cells)
    if a.zip:
        package(cells, a.zip)


if __name__ == "__main__":
    main()
