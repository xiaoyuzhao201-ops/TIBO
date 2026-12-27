"""Record an explicitly selected, verified TEL release. Existing snapshots cannot be replaced."""
import argparse
import gzip
from pathlib import Path
import sys

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from tibo.notation import read_document
from tibo.research import assemble_current,verify_resources
from tibo.store import digest
from tibo.validate import canonical,require


def freeze(expected, path):
    doc=assemble_current()
    data=canonical(doc)
    require(digest(data)==expected, "verify the intended digest first")
    require(read_document(path)==doc, "published document differs from current source")
    verify_resources(doc)
    target=ROOT / "data/history" / (doc["release"]+".tel.json.gz")
    if target.exists():
        require(read_document(target)==doc, "immutable release, choose a new ID")
        return target,"unchanged"
    content=gzip.compress(data.encode("utf-8"),compresslevel=9,mtime=0)
    require(gzip.decompress(content).decode("utf-8")==data,"compression did not round-trip")
    with target.open("xb") as out:
        out.write(content)
    require(read_document(target)==doc,"snapshot did not round-trip")
    return target,"frozen"


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("digest")
    p.add_argument("--published",type=Path,default=ROOT/"build/research/current.tel.json")
    a=p.parse_args()
    path,status=freeze(a.digest,a.published)
    print(status,path.relative_to(ROOT),a.digest)
