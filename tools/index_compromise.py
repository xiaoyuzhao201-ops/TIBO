"""Rebuild the hash inventory linked from a score-sensitivity evidence line."""
import argparse
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from tibo.systematics import DATA,tsv
from tibo.systematics.score_review import inventory,check_inventory

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("series",type=int,choices=(10,11))
    p.add_argument("--folder",type=Path)
    p.add_argument("--make",action="store_true")
    a=p.parse_args()
    name="g"+str(a.series)
    d=a.folder or DATA/"compromise"/name
    table=list(inventory(name,d))
    if a.make:
        with (d/"inventory.tsv").open("x",encoding="utf8") as f:
            f.write(tsv(table))
    check_inventory(name,d)
    print("verified",name,len(table),"resources")
