"""Recheck G5 with only the four nuclear trees, occurrence numbers and public metadata."""
import argparse
import gzip
import json
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from tibo.systematics import tsv
from tibo.systematics.registry import Registered,registered_inputs


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path,help="write a new snapshot. Existing files are never replaced")
    p.add_argument("--locus",action="store_true",help="build the G9 locus sensitivity edition")
    args=p.parse_args()
    if args.locus:
        from tibo.systematics.locus_backbone import build
        g=build()
    else:
        g=Registered(*registered_inputs())
    if args.output:
        with args.output.open("xb") as out,gzip.GzipFile(filename="",mode="wb",mtime=0,fileobj=out) as z:
            z.write(tsv(g.table()).encode())
    else:
        g.verify()
    print(json.dumps(g.summary,indent=2))
