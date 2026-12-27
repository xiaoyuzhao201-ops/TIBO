"""Rebuild G10 from observed gene-tree scores and specimen keys without a publication topology."""
import argparse
import gzip
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from tibo.systematics import tsv,ensure,check_file
from tibo.systematics.inferred import build,FIXED


def main(out):
    g=build()
    data=tsv(g.table()).encode()
    if out:
        with out.open("xb") as f:
            f.write(gzip.compress(data,compresslevel=6,mtime=0))
    else:
        ensure(gzip.decompress(FIXED.read_bytes())==data,"table or column mismatch")
        g.verify()
    print(g.release,g.summary["samples"],g.summary["retained_nonroot"],check_file(out or FIXED))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path)
    main(p.parse_args().output)
