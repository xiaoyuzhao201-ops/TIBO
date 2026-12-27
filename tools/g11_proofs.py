"""Deterministically pack the numeric G11 working archive as independent ZIPs.

This helper takes only the completed, reviewed G11 tree-search archive.
It neither downloads upstream data nor publishes files.
"""
from pathlib import Path
from hashlib import sha256
from zipfile import ZipFile, ZipInfo, ZIP_STORED, ZIP_DEFLATED
import argparse


def part(path):
    name = path.parts[0]
    if name in ("scores", "omissions"): return "scores"
    if name == "heldout": return "heldout-" + path.parts[1]
    if name == "peers": return "z24" if path.parts[1].startswith("z24") else "peers"
    if name in ("rooting","crown"): return name
    return "search"


def make(source, out):
    out.mkdir(parents=True)
    pieces = {}
    for path in sorted(source.rglob("*")):
        if path.is_symlink():
            raise ValueError("Symbolic link in working archive")
        if path.is_file():
            rel = path.relative_to(source)
            if rel.suffix not in (".tsv",".gz",".json",".nwk"):
                raise ValueError(f"Unexpected file {rel}")
            pieces.setdefault(part(rel),[]).append(rel)
    lines = []
    for group, items in sorted(pieces.items()):
        name = out / f"TIBO-G11-{group}.zip"
        manifest = []
        with ZipFile(name,"x") as z:
            for rel in items:
                raw = (source/rel).read_bytes()
                filename = "G11/" + rel.as_posix()
                manifest.append(sha256(raw).hexdigest()+"  "+filename)
                info = ZipInfo(filename,(2026,12,27,0,0,0))
                info.external_attr = 0o100644 << 16
                z.writestr(info,raw,compress_type=ZIP_STORED if rel.suffix==".gz" else ZIP_DEFLATED)
            z.writestr(ZipInfo(f"FILES-{group}.sha256",(2026,12,27,0,0,0)), "\n".join(manifest)+"\n")
        with ZipFile(name) as z:
            if z.testzip() is not None:
                raise ValueError(f"Damaged proof package {name}")
        lines.append(sha256(name.read_bytes()).hexdigest()+"  "+name.name)
        print(name.name,len(items),name.stat().st_size,flush=True)
    (out/"TIBO-G11.zip.sha256").write_text("\n".join(lines)+"\n",encoding="ascii")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--archive",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    make(a.archive,a.out)
