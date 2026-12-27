"""G23 exact quartet counts from paired published numeric gene trees.

A run starts with five numeric panels, or a local TIBO data directory.
Output is a stand-alone, little-endian transcript of every locus, including
unmeasured cells. No floating point or framework-specific arrays are stored.
"""
import argparse
from collections import defaultdict
from gzip import GzipFile
from pathlib import Path
import shutil
import struct
import subprocess
import sys
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from tibo import ROOT
from tibo.systematics import DATA, dump, check_file, ensure, rows

PUBLIC = ROOT / "study/g23"
CELL = struct.Struct("<4H4Q")
LEFT = "loci"
SOURCE = {"kew4": LEFT, "nuclear": "z24-loci", "onekp": "onekp-loci", "chen": "chen-loci"}
TAXA = {"loci": 20485, "z24-loci": 9524, "z24-raw": 9524, "chen-loci": 95, "onekp-loci": 1178}
LENGTH = {"loci": 353, "z24-loci": 353, "z24-raw": 353, "chen-loci": 1005, "onekp-loci": 410}
PROFILES = ("main", "raw_mask", "raw")


def source(folder, name):
    return folder / name / "topologies.tsv.gz"


def query_files(inputs):
    matches, queries = defaultdict(list), defaultdict(list)
    for r in rows(inputs / "matching.tsv.gz"):
        matches[r["peer"],r["policy"]].append((int(r["left"]),int(r["right"])))
    for r, matrix in zip(rows(inputs / "comparisons.tsv.gz"), rows(inputs / "matrix.tsv.gz"), strict=True):
        key = (r["peer"], r["policy"])
        arms = tuple(tuple(int(i) for i in matrix[k].split(",") if i) for k in ("x","z","y","exclude"))
        ensure(matrix["test"] == r["test"] and len(matches[key]) == int(r["n"]) and
               all(len(a) == int(r[k]) for k,a in zip(("x","z","y"),arms[:3])) and
               int(r["n"])-sum(map(len,arms)) == int(r["d"]), "bad comparison table")
        queries[key].append((r["test"],arms))
    ensure(queries.keys()==matches.keys(), "unmatched profiles")
    return matches, queries


def header(left,right,mapping,tests,modes=None):
    yield f"{left} {right} {len(mapping)} {len(tests)}\n"
    for x,y in mapping:
        yield f"{x} {y}\n"
    for ident,arms in tests:
        prefix = str(int(modes[ident]))+" " if modes is not None else ""
        yield prefix+" ".join(str(len(a))+" "+" ".join(map(str,a)) for a in arms)+"\n"


def topology_rows(path):
    # The uncompressed Newick column can exceed the CSV default field limit.
    with GzipFile(filename=str(path), mode="rb") as src:
        ensure(src.readline().strip() == b"locus\ttree", "unknown topology format")
        for line in src:
            key, tree = line.decode("ascii").rstrip("\r\n").split("\t")
            ensure(tree.endswith(";") and not any(c.isspace() for c in tree), "unexpected tree tokens")
            yield dict(locus=key, tree=tree)


def stream(folder,peer,mode,which):
    p = SOURCE[peer]
    if which == "left":
        files = (LEFT, None, None)
    elif which == "right":
        files = (None, p, None)
    else:
        files = (LEFT, p if mode == "main" else "z24-raw", p if mode == "raw_mask" else None)
    panels = {v:topology_rows(source(folder,v)) for v in files if v}
    seen = set()
    for group in zip(*panels.values(),strict=True):
        k = group[0]["locus"]
        ensure(all(r["locus"] == k for r in group) and k not in seen, "mismatched loci")
        seen.add(k)
        trees = dict(zip(panels, (r["tree"] for r in group),strict=True))
        yield k, (" ".join(trees.get(v, "-") for v in files) + "\n").encode("ascii")
    ensure(len(seen) == LENGTH[next(iter(panels))], "truncated panel")


def compile_worker(dest):
    subprocess.run(["c++","-O3","-Wall","-Wextra","-std=c++17",str(HERE/"challenge_counts.cpp"),
                    "-o",str(dest)],check=True)


def plans(peer):
    if peer == "kew4":
        yield "main", "left"
    elif peer == "nuclear":
        for name in PROFILES:
            yield name, "pair"
    else:
        yield "main", "left"
        yield "main", "right"


def run(binary,folder,peer,policy,mapping,tests,mode,side,out,tmp,modes=None):
    stage = tmp / "request"
    result = tmp / "reply"
    tag = f"{peer}-{policy}-{mode}-{side}"
    loci = []
    with stage.open("wb") as f:
        for s in header(TAXA[LEFT], TAXA[SOURCE[peer]], mapping, tests, modes):
            f.write(s.encode("ascii"))
        for k,line in stream(folder,peer,mode,side):
            f.write(line)
            loci.append(k)
    with stage.open("rb") as req, result.open("wb") as reply:
        subprocess.run([binary, "--d-lists"] if modes is not None else [binary],stdin=req,stdout=reply,check=True)
    size = len(tests)*len(loci)*(2 if side == "pair" else 1)*CELL.size
    ensure(result.stat().st_size == size, "incomplete count transcript")
    name = tag + ".bin.gz"
    info = dict(file=name,sha256=check_file(result),bytes=size,tests=[k for k,_ in tests],loci=loci)
    with (out/name).open("xb") as f, GzipFile(filename="",fileobj=f,mode="wb",mtime=0,compresslevel=2) as z:
        with result.open("rb") as data:
            shutil.copyfileobj(data,z,1024**2)
    print(tag,len(tests),len(loci),info["sha256"],flush=True)
    return info


def make(inputs,folder,out,select=None,peer_filter=None):
    out.mkdir(parents=True,exist_ok=False)
    matches, queries = query_files(inputs)
    manifest = dict(inputs=check_file(inputs/"manifest.json"),
                    panels={k:check_file(source(folder,k)) for k in TAXA},trials=[])
    with TemporaryDirectory() as path:
        tmp = Path(path)
        binary = tmp/"count"
        compile_worker(binary)
        for (peer,policy), tests in queries.items():
            if peer_filter and peer not in peer_filter:
                continue
            for mode,side in plans(peer):
                if select and mode not in select:
                    continue
                info = run(binary,folder,peer,policy,matches[peer,policy],tests,mode,side,out,tmp)
                manifest["trials"].append(dict(peer=peer,policy=policy,profile=mode,side=side,**info))
    (out/"trials.json").write_text(dump(manifest),encoding="utf-8")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--inputs",type=Path,default=PUBLIC/"inputs")
    p.add_argument("--trees",type=Path,default=DATA)
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--profile",choices=PROFILES,action="append")
    p.add_argument("--peer",choices=tuple(SOURCE),action="append")
    args = p.parse_args()
    make(args.inputs,args.trees,args.output,args.profile,args.peer)
