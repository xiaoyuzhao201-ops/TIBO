"""Reproduce the four restricted nuclear profiles per treatment, without names."""
import argparse
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from tibo.systematics import check_file,ensure
from tibo.systematics.focus_profile import FILE, extract

if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path)
    args=parser.parse_args()
    with TemporaryDirectory() as folder:
        dest = args.output or Path(folder)/"constraints.tsv.gz"
        extract(dest)
        digest = check_file(dest)
        if args.output is None:
            ensure(digest==check_file(FILE),"focal nuclear constraints changed")
        print("OK",FILE.name,digest)
