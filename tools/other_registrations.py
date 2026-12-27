"""Freeze public ENA run-to-sample catalogue fields for additional published plant terminals."""
from pathlib import Path
from hashlib import sha256
import argparse
import gzip
import subprocess
import sys
from urllib.parse import urlencode

HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE.parent),str(HERE)]
from voucher_reports import DIR,FIELDS,panel,URL
from tibo.systematics import rows,DATA,GEN,ensure,tsv
from tibo.systematics.materials import identities,STUDIES

SEARCH="https://www.ebi.ac.uk/ena/portal/api/search"
BATCH=60


def targets():
    prior={r["run"] for r in panel()}
    prior.update(r["run_accession"] for r in rows(DATA/"registry/ena.tsv"))
    all_runs=set()
    for s in STUDIES:
        p=DATA/"kew4" if s=="kew4" else GEN
        for r in rows(p/(s+"_samples.tsv.gz")):
            for tag in identities(s,r):
                if tag.startswith("run:"):
                    all_runs.add(tag.split(":")[1])
    return sorted(all_runs-prior)


def address(group):
    if len(group)==1:
        return URL.format(group[0])
    query=" OR ".join("run_accession="+v for v in group)
    return SEARCH+"?"+urlencode(dict(result="read_run",query=query,fields=",".join(FIELDS),format="tsv",limit=len(group)+2))


def retrieve(cache,ask):
    url=address(ask)
    tag=sha256(url.encode("ascii")).hexdigest()[:20]
    table=cache/(tag+".tsv")
    if not table.exists():
        dst=table.with_suffix(".part")
        proc=subprocess.run(["curl","-fLsS","--max-time","65","--retry","1",url,"-o",str(dst)])
        if proc.returncode!=0:
            print("unavailable",ask[0],len(ask),flush=True)
            return None
        if dst.read_text().split("\n")[0].strip().split("\t")!=FIELDS:
            print("unexpected header",ask[0],len(ask),flush=True)
            return None
        dst.replace(table)
    records=list(rows(table))
    ensure(all(r["run_accession"] in ask and list(r)==FIELDS for r in records),"unrequested run or field")
    return records


def collect(cache,out):
    cache.mkdir(exist_ok=True,parents=True)
    out.mkdir(exist_ok=True,parents=True)
    keys=targets()
    by={}
    evidence=[]
    def group(ask):
        data=retrieve(cache,ask)
        if data is None and len(ask)>1:
            ensure(len(ask)>10,"repeated ENA errors")
            h=len(ask)//2
            group(ask[:h])
            group(ask[h:])
            return
        if data is None:
            return
        for r in data:
            key=r["run_accession"]
            ensure(key not in by,"duplicated run")
            by[key]=r
        trace=tsv(sorted(data,key=lambda r:r["run_accession"]))
        evidence.append(dict(requested=",".join(ask),returned=",".join(sorted(r["run_accession"] for r in data)),
                             sorted_sha256=sha256(trace.encode()).hexdigest(),url=address(ask)))
    for i in range(0,len(keys),BATCH):
        group(keys[i:i+BATCH])
        print("catalogue",min(len(keys),i+BATCH),len(by),flush=True)
    missing=sorted(set(keys)-by.keys())
    ensure(len(missing)<=250,"review missing runs before individual lookup")
    for item in missing:
        group([item])
    with (out/"additional.tsv.gz").open("wb") as stream, gzip.GzipFile(fileobj=stream,filename="",mode="wb",mtime=0) as z:
        z.write(tsv(by[k] for k in sorted(by)).encode())
    (out/"additional-sources.tsv").write_text(tsv(evidence))
    (out/"additional-missing.txt").write_text("".join(k+"\n" for k in keys if k not in by))


def verify(folder):
    data=list(rows(folder/"additional.tsv.gz"))
    by={r["run_accession"]:r for r in data}
    keys=set(targets())
    missing=(folder/"additional-missing.txt").read_text().splitlines()
    ensure(len(by)==len(data) and set(by)<=keys and sorted(keys-set(by))==missing,"incomplete run coverage")
    seen=set()
    for r in rows(folder/"additional-sources.tsv"):
        asked=r["requested"].split(",")
        found=r["returned"].split(",") if r["returned"] else []
        body=tsv(by[k] for k in found)
        ensure(r["url"]==address(asked) and set(found)<=set(asked)<=keys and seen.isdisjoint(found)
               and r["sorted_sha256"]==sha256(body.encode()).hexdigest(),"bad source for additional run")
        seen.update(found)
    ensure(seen==by.keys(),"untraced catalogue entry")
    print("verified",len(data),"missing",len(missing))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache",type=Path)
    parser.add_argument("--output",type=Path)
    parser.add_argument("--verify",type=Path,default=DIR)
    a=parser.parse_args()
    if a.cache:
        if not a.output:
            parser.error("retrieval needs a separate output folder")
        collect(a.cache,a.output)
    verify(a.output or a.verify)
