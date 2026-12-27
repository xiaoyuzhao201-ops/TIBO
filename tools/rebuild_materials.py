"""Regenerate or check G4 without accessing any taxonomic reference table."""
from pathlib import Path
import argparse,sys,gzip,json
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from tibo.systematics import tsv
from tibo.systematics.materials import Materials,inputs

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,help="new .tsv.gz file, must not already exist")
    args=parser.parse_args()
    g=Materials(*inputs())
    if args.output:
        with args.output.open("xb") as f,gzip.GzipFile(filename="",fileobj=f,mode="wb",mtime=0) as z:
            z.write(tsv(g.table()).encode())
    else:
        g.verify()
    print(json.dumps(g.summary,indent=2))
