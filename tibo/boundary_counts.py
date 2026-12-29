"""G40. Replayable, losslessly compressed integer tape and its semantic content ledger."""

import argparse
import gzip
import json
import subprocess
from hashlib import sha256
from pathlib import Path
from struct import Struct
from tempfile import TemporaryDirectory

from .benchmark import deliver
from .boundary_input import FOCUS,G39,HOME,QUESTIONS,ROOT,SOURCES,Design
from .early_decisions import source
from .published_panels import PANELS,numerical
from .systematics import check_file,dump,ensure,rows,tsv

CELL=Struct("<4H4Q")
COUNTS=HOME/"counts"
COLUMNS=("x","z","y","d","xz","xy","yz","u")
MATRIX_FIELDS=("node","panel","question","units","loci","sha256")


def compile_counter(exe):
    subprocess.run(["c++","-std=c++17","-O3","-Wall","-Wextra","-pedantic",
                    str(ROOT/"tools/boundary_quartets.cpp"),"-o",str(exe)],check=True)


def submit(exe, d, trees, panel, callback):
    """One panel resident, two question buffers per group. Reuse the same parsed trees."""
    s, limit=d.panel_map[panel]
    refs=sorted(d.registered[s].values())
    observed={k:d.available(k,panel) for k in d.candidates}
    n=PANELS[panel]["loci"]
    genes=[]
    with subprocess.Popen([str(exe),*getattr(d,"counter_options",())],stdin=subprocess.PIPE,stdout=subprocess.PIPE) as job:
        def line(*vals):
            job.stdin.write((" ".join(map(str,vals))+"\n").encode("ascii"))
        try:
            line(limit,n,sum(bool(v) for v in observed.values()))
            line(len(refs),*refs)
            for (gene,raw),r in zip(numerical(trees,panel),rows(trees/panel/"manifest.tsv"),strict=True):
                ensure(gene==r["locus"],"changed locus order")
                genes.append(gene)
                job.stdin.write(raw+b"\n")
            ensure(len(genes)==n,"wrong number of loci")
            for j,(node,samples) in enumerate(observed.items()):
                size=len(samples)*n*CELL.size
                if samples:
                    for arm in d.arms(node,panel):
                        line(len(arm),*arm)
                    line(len(samples),*(t for m,t in samples.values()))
                    job.stdin.flush()
                for q in QUESTIONS:
                    data=job.stdout.read(size) if size else b""
                    ensure(len(data)==size, "missing block "+panel+" "+node+" "+q)
                    callback(panel,node,q,samples,genes,data)
                if j%500==0:
                    print(panel,j,node,flush=True)
        finally:
            job.stdin.close()
        ensure(not job.stdout.read(1) and job.wait()==0, "numerical counter failed")
    return genes


def focal():
    return {(r["panel"],r["question"]):r for r in rows(source(G39,"ledger.tsv"))}


def ledger(node,panel,q,size,data):
    n=PANELS[panel]["loci"]
    ensure(len(data)==CELL.size*n*size,"truncated cell block")
    return {"node":node,"panel":panel,"question":q,"units":str(size),"loci":str(n),"sha256":sha256(data).hexdigest()}


def build(trees,out):
    """Never overwrite a prior tape. Each nonempty block is a complete gzip member."""
    return build_tape(trees,out,Design(),focal(),118061648)


def build_tape(trees,out,d,reference,expected_total):
    summary=d.summary()
    out.mkdir(exist_ok=False,parents=True)
    files={}
    total=0
    with TemporaryDirectory() as tmp:
        exe=Path(tmp)/"count"
        compile_counter(exe)
        for p in d.panel_map:
            index=[]
            file=out/(p+".bin.gz")
            with file.open("xb") as f:
                def write(panel,node,q,samples,genes,data):
                    row=ledger(node,panel,q,len(samples),data)
                    if node==FOCUS and reference is not None:
                        ensure((panel,q) in reference or not samples, "unplanned focus panel")
                        if (panel,q) in reference:
                            ensure(row==reference.pop((panel,q)),"G39 integers differ")
                    compressed=gzip.compress(data,compresslevel=4,mtime=0) if data else b""
                    index.append({**row,"offset":f.tell(),"bytes":len(compressed)})
                    f.write(compressed)
                genes=submit(exe,d,trees,p,write)
            file_index=out/(p+".tsv")
            file_index.write_text(tsv(index),encoding="ascii")
            n=sum(int(r["units"])*int(r["loci"]) for r in index)
            total+=n
            files[p]={"cells":n,"loci":genes,"sha256":check_file(file),"bytes":file.stat().st_size,
                      "index_sha256":check_file(file_index),"source":PANELS[p]["numeric_sha256"]}
            print(p,n,files[p]["bytes"],flush=True)
    ensure(not reference and total==expected_total,"incomplete count")
    info={**summary,"version":d.version,"format":CELL.format,"columns":COLUMNS,"cells":total,"panels":files}
    (out/"manifest.json").write_text(dump(info),encoding="utf-8")
    return total


def indexed(directory,panel):
    return list(rows(directory/(panel+".tsv")))


def contents(file,entry):
    offset,size=int(entry["offset"]),int(entry["bytes"])
    ensure(offset>=0 and size>=0 and (size==0)==(int(entry["units"])==0),"bad location")
    file.seek(offset)
    raw=file.read(size)
    ensure(len(raw)==size,"missing bytes")
    data=gzip.decompress(raw) if size else b""
    ensure(len(data)==CELL.size*int(entry["units"])*int(entry["loci"]) and
           sha256(data).hexdigest()==entry["sha256"], "wrong cell bytes")
    return data


def walk(directory,d,panel,expected=None):
    """Require exact coverage in canonical node / question / locus / unit order."""
    meta=json.loads((directory/"manifest.json").read_bytes())
    ensure(meta["version"]==d.version and meta["columns"]==list(COLUMNS) and meta["format"]==CELL.format,
           "unexpected tape version")
    spec=meta["panels"][panel]
    path=directory/(panel+".bin.gz")
    ensure(spec["source"]==PANELS[panel]["numeric_sha256"] and len(spec["loci"])==PANELS[panel]["loci"]
           and spec["sha256"]==check_file(path) and spec["index_sha256"]==check_file(directory/(panel+".tsv")),
           "changed panel or index")
    table=iter(indexed(directory,panel))
    offset=total=0
    with path.open("rb") as f:
        for node in d.candidates:
            samples=d.available(node,panel)
            for q in QUESTIONS:
                r=next(table,None)
                ensure(r and int(r["offset"])==offset, "misplaced G40 block")
                data=contents(f,r)
                row=ledger(node,panel,q,len(samples),data)
                ensure(row=={k:r[k] for k in MATRIX_FIELDS} and (expected is None or row==expected[node,panel,q]),
                       "changed G40 ledger")
                offset+=int(r["bytes"])
                total+=len(data)//CELL.size
                yield row,samples,spec["loci"],data
    ensure(next(table,None) is None and offset==spec["bytes"]==path.stat().st_size and total==spec["cells"],
           "excess tape data")


def verify(directory,out=None):
    """Check stored and derived quantities independently of compression layout."""
    d=Design()
    check=focal()
    archive=rows(source(G39,"primary.tsv.gz"))
    blocks=[]
    markers=[]
    counts={}
    fixed=0
    for panel in SOURCES:
        n=0
        for row,samples,genes,raw in walk(directory,d,panel):
            if not n and not any(r["panel"]==panel for r in markers):
                markers.extend({"panel":panel,"position":i,"locus":g} for i,g in enumerate(genes))
            n+=len(raw)//CELL.size
            if row["node"]==FOCUS:
                q=row["question"]
                ensure(row==check.pop((panel,q)), "G39 focus block differs")
                # G39 interleaves O and I within each locus. Reassociate
                # by explicit keys before checking individual integers below.
                if q=="O":
                    twin=raw
                else:
                    streams=[CELL.iter_unpack(twin),CELL.iter_unpack(raw)]
                    for gene in genes:
                        for question,data in zip(QUESTIONS,streams,strict=True):
                            for unit,(record,tip) in samples.items():
                                prior=next(archive)
                                ensure((FOCUS,panel,question,unit,record,str(tip),gene)==tuple(prior[k] for k in
                                       ("node","panel","question","unit","record","tip","locus"))
                                       and next(data)==tuple(int(prior[c]) for c in COLUMNS),"G39 cell mismatch")
                                fixed+=1
                    ensure(all(next(x,None) is None for x in streams),"excess focus cells")
            blocks.append(row)
        counts[panel]=n
    ensure(not check and next(archive,None) is None and fixed==117108 and sum(counts.values())==118061648,
           "missing cells")
    rank={k:i for i,k in enumerate(SOURCES)}
    blocks.sort(key=lambda r:(r["node"],rank[r["panel"]],QUESTIONS.index(r["question"])))
    summary={**d.summary(),"columns":COLUMNS,"format":CELL.format,"blocks":len(blocks),
             "cells":sum(counts.values()),"by_panel":counts,"focus_cells":fixed,
             "trees":{p:PANELS[p]["numeric_sha256"] for p in SOURCES}}
    return deliver(out or COUNTS,{"ledger":blocks,"markers":markers,"summary.json":dump(summary)},out is None)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cells",type=Path, required=True)
    parser.add_argument("--trees",type=Path,help="build new --cells from numerical trees before verifying")
    parser.add_argument("--out",type=Path,help="export ledger to a new folder, otherwise verify stored ledger")
    args=parser.parse_args()
    if args.trees:
        print(build(args.trees,args.cells))
    print(verify(args.cells,args.out))
