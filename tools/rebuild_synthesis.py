"""Rebuild G6 from partial nuclear trees and registered sample tokens without names."""
import argparse
import gzip
import json
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from tibo.systematics import tsv
from tibo.systematics.registry import Registered,registered_inputs
from tibo.systematics.synthesis import Synthesis,source_trees


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path,help="write a new directory, otherwise check frozen G6")
    p.add_argument("--balanced",action="store_true",help="reproduce G7 across all eight treatments")
    p.add_argument("--detail",action="store_true",help="output the four profiles too")
    args=p.parse_args()
    g=Registered(*registered_inputs())
    trees=source_trees()
    product=Synthesis(g,trees)
    if args.balanced:
        from tibo.systematics.balanced import Balanced
        product=Balanced(g,trees,product)
    if args.output:
        args.output.mkdir(parents=True,exist_ok=False)
        path=args.output/"hierarchy.tsv.gz"
        with path.open("xb") as out,gzip.GzipFile(filename="",mode="wb",mtime=0,fileobj=out) as z:
            z.write(tsv(product.table()).encode())
        names=product.files if args.detail else (("summary.json","additions.tsv","review.tsv") if args.balanced else ("summary.json","additions.tsv"))
        for name in names:
            target=args.output/name
            target.parent.mkdir(exist_ok=True)
            with target.open("x",encoding="utf-8",newline="") as stream:
                stream.write(product.files[name])
    else:
        product.verify()
    print(json.dumps(product.summary,indent=2))
