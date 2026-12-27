"""Package and re-open a checked G23 count transcript for publication.

The file list is deliberately narrow. The original research data directory
is never walked; gene trees, user paths and local logs are not included.
"""
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZipFile, ZipInfo, ZIP_DEFLATED, ZIP_STORED
import argparse
import json
import re
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from tibo.challenge import ROOT, ROOT23, verify
from tibo.systematics import check_file, ensure


def bundle(cells,out):
    name="TIBO-G23-quartets"
    prefix=name+"/"
    meta=json.loads((cells/"trials.json").read_text())
    ensure(len(meta["trials"])==17,"needs 17 trials")
    index={"trials.json":cells/"trials.json","README.md":ROOT23/"README.md","NOTICE.md":ROOT/"NOTICE.md"}
    for trial in meta["trials"]:
        f=trial["file"]
        ensure(re.fullmatch(r"(nuclear|chen|onekp)-(same_unit|overlap|literal_runs)-(main|raw|raw_mask)-(pair|left|right)\.bin\.gz",f)
               and f not in index,"unexpected transcript")
        index[f]=cells/f
    out.mkdir(exist_ok=True,parents=True)
    package=out/(name+".zip")
    with ZipFile(package,"x") as z:
        checks=[]
        for filename,path in sorted(index.items()):
            entry=ZipInfo(prefix+filename,date_time=(2026,12,27,0,0,0))
            entry.create_system=3
            entry.external_attr=0o100644<<16
            entry.compress_type=ZIP_STORED if filename.endswith(".gz") else ZIP_DEFLATED
            data=path.read_bytes()
            checks.append(sha256(data).hexdigest()+"  "+filename+"\n")
            z.writestr(entry,data)
        z.writestr(ZipInfo(prefix+"CONTENTS.sha256",(2026,12,27,0,0,0)),"".join(checks).encode())
    with TemporaryDirectory() as td,ZipFile(package) as z:
        z.extractall(td)
        folder=Path(td)/name
        for fn,src in index.items():
            ensure(check_file(src)==check_file(folder/fn),"copied bytes differ")
        verify(ROOT23/"inputs",ROOT23/"results",folder)
    digest=check_file(package)
    (out/(package.name+".sha256")).write_text(digest+"  "+package.name+"\n",encoding="utf-8")
    print("verified",package.name,package.stat().st_size,digest)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("cells",type=Path)
    p.add_argument("out",type=Path)
    a=p.parse_args()
    bundle(a.cells,a.out)
