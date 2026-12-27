"""Regenerate the two TEL linked tables after a reviewed classification change."""
import argparse
import gzip
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from tibo.systematics import DATA, GEN, tsv
from tibo.systematics.classify import Classification


def tables(c):
    tag="primary" if c.anchor=="nuclear" else "expanded"
    yield tag+".tsv.gz", (
        dict(id=x["id"],parent=x["parent"],sample=x["sample"],source=x["source_node"])
        for x in c.classification)
    yield tag+"_material.tsv.gz", (
        dict(sample=r["id"],scientific_name=r["scientific_name"],source=r["sample"])
        for r in c.samples[c.anchor].values())


def freeze(out,backbone="nuclear"):
    c=Classification(backbone)
    out.mkdir(exist_ok=True,parents=True)
    for name,items in tables(c):
        with (out/name).open("wb") as f, gzip.GzipFile(filename="",fileobj=f,mode="wb",mtime=0) as z:
            z.write(tsv(items).encode())


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path)
    p.add_argument("--backbone",choices=["nuclear","kew4"],default="nuclear")
    args=p.parse_args()
    freeze(args.output or (GEN if args.backbone=="nuclear" else DATA/"reference"),args.backbone)
