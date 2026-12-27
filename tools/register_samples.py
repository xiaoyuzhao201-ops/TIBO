"""Append stable TIBO identifiers for new sample occurrences. Never join by name."""
import gzip
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from tibo.systematics import DATA, GEN, ensure, rows, tsv


def register(path):
    entries = list(rows(path)) if path.is_file() else []
    old = {(r["study"],r["sample"]):r for r in entries}
    ensure(len(old)==len(entries)==len({r["id"] for r in entries}),"duplicate occurrence")
    seq=max((int(r["id"][3:]) for r in entries),default=0)
    for study in ("nuclear","plastid","chen","onekp"):
        for row in sorted(rows(GEN/f"{study}_samples.tsv.gz"),key=lambda r:r["sample"]):
            code=row["sample"]
            if (study,code) not in old:
                seq+=1
                entries.append(dict(id=f"tbm{seq:06d}",study=study,sample=code))
    with path.open("wb") as f, gzip.GzipFile(filename="",mode="wb",fileobj=f,mtime=0) as z:
        z.write(tsv(entries).encode())


def extend(path):
    reserved=list(rows(GEN/"registry.tsv.gz"))
    entries=list(rows(path)) if path.exists() else []
    known={row["sample"] for row in entries}
    seq=max(int(row["id"][3:]) for row in reserved+entries)
    for k in sorted(r["sample"] for r in rows(DATA/"kew4"/"kew4_samples.tsv.gz")):
        if k not in known:
            seq+=1
            entries.append(dict(id=f"tbm{seq:06d}",study="kew4",sample=k))
    path.parent.mkdir(parents=True,exist_ok=True)
    with path.open("wb") as f, gzip.GzipFile(filename="",mode="wb",fileobj=f,mtime=0) as z:
        z.write(tsv(entries).encode())


if __name__=="__main__":
    register(GEN/"registry.tsv.gz")
    if (DATA/"kew4"/"kew4_samples.tsv.gz").is_file():
        extend(DATA/"reference"/"registry4.tsv.gz")
