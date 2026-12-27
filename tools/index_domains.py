"""Bind every registered position, decoration and relocation file to its TEL claim."""
import argparse
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE),str(HERE.parent)]
from extend_roster import stores
from tibo.systematics import DATA,check_file,ensure
from tibo.systematics.tree import Index
from tibo.domain_sources import inventory


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("series",type=int,choices=(10,11))
    p.add_argument("--output",type=Path)
    a=p.parse_args()
    with TemporaryDirectory() as d:
        file=a.output or Path(d)/"artifacts.tsv.gz"
        file.parent.mkdir(exist_ok=True,parents=True)
        stores(file,inventory(a.series))
        if not a.output:
            ensure(check_file(file)==check_file(DATA/"domains"/f"g{a.series}.tsv.gz"),"artifact inventory differs")
            print("verified")
