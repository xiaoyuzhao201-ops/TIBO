"""Retrieve ENA catalogue fields for PAFTOL rows. No sequence or read files.

By default read the pinned metadata offline. --fetch needs an explicit cache
directory. Study reports are screened down to the target accessions before
publication. Store sorted extracts to remove transport-order dependence.
"""
import argparse
from collections import Counter
import gzip
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
import subprocess
import sys
import re

HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE),str(HERE.parent)]
from tibo.systematics import DATA,rows,ensure,tsv,check_file

FIELDS="run_accession,study_accession,sample_accession,secondary_sample_accession,sample_alias,scientific_name,tax_id,sample_title,bio_material,specimen_voucher".split(",")
URL="https://www.ebi.ac.uk/ena/portal/api/filereport?accession={}&result=read_run&fields="+",".join(FIELDS)+"&format=tsv"
DIR=DATA/"registrations"
RUN=re.compile("[EDS]RR[0-9]+")
SOURCES={"kew4":DATA/"kew4/kew4_samples.tsv.gz","z24":DATA/"genetic/nuclear_samples.tsv.gz"}


def panel():
    for key,f in SOURCES.items():
        for r in rows(f):
            if r.get("project",r["source"])!="PAFTOL":
                continue
            ensure(not RUN.sub("",r["accession"]).strip(",_ ;"),"new accession syntax")
            items=RUN.findall(r["accession"])
            ensure(items and len(items)==len(set(items)),"duplicate or missing accession")
            for run in items:
                yield dict(study=key,sample=r["sample"],run=run,parts=len(items),
                           name=r["scientific_name"],voucher=r["voucher"],herbarium=r["herbarium"],
                           specimen=r.get("specimen_id",""))


def report(cache,accession,fetch):
    ensure(re.fullmatch("[A-Z0-9]+",accession),"unsafe accession")
    p=cache/(accession+".tsv")
    if not p.is_file() and fetch:
        print("catalogue",accession,flush=True)
        target=p.with_suffix(".part")
        call=["curl","--fail","--silent","--show-error","--location","--max-time","95",
              "--retry","2","--output",str(target),URL.format(accession)]
        if subprocess.run(call).returncode==0:
            with target.open(encoding="utf-8") as f:
                if f.readline().rstrip().split("\t")==FIELDS:
                    target.replace(p)
    if not p.is_file():
        return []
    result=list(rows(p))
    ensure(all(list(r)==FIELDS and None not in r.values() and RUN.fullmatch(r["run_accession"]) for r in result),
           "malformed report "+accession)
    return result


def gather(cache,fetch):
    keys={r["run"] for r in panel()}
    missing=set(keys)
    reports={}
    found={}
    asked=set()
    def load(key):
        if key in asked:
            return None
        asked.add(key)
        received=report(cache,key,fetch)
        selected=[v for v in received if v["run_accession"] in keys]
        if not selected:
            return None
        for r in selected:
            acc=r["run_accession"]
            prev=found.setdefault(acc,r)
            ensure(prev==r,"conflicting run rows "+acc)
            missing.discard(acc)
        reports[key]=dict(query=key,received=len(received),targets=len(selected),
                         sorted_sha256=sha256(tsv(sorted(selected,key=lambda v:v["run_accession"])).encode()).hexdigest())
        return selected[0]["study_accession"]
    # Stable discovery order makes reports replayable from a raw response cache.
    while missing-asked:
        pending=missing-asked
        counts=Counter(k[:7] for k in pending)
        key=min(pending,key=lambda k:(-counts[k[:7]],k))
        project=load(key)
        # Small or isolated series need no entire-project query.
        if project and counts[key[:7]]>1 and project.startswith("PRJ"):
            load(project)
        if len(asked)>225:
            break
    print("catalogue",len(found),"/",len(keys),"remaining",len(missing),sorted(missing)[:8],flush=True)
    return found,reports,missing


def export(cache,out,fetch):
    cache.mkdir(parents=True,exist_ok=True)
    index,meta,missing=gather(cache,fetch)
    ensure(index,"no ENA catalogue")
    out.mkdir(parents=True,exist_ok=True)
    with (out/"registrations.tsv.gz").open("wb") as f, gzip.GzipFile(fileobj=f,filename="",mode="wb",mtime=0) as z:
        z.write(tsv(index[k] for k in sorted(index)).encode("utf-8"))
    (out/"sources.tsv").write_text(tsv(dict(**val,url=URL.format(k)) for k,val in sorted(meta.items())))
    (out/"missing.txt").write_text("".join(k+"\n" for k in sorted(missing)))


def verify(root):
    from tibo.systematics import rows
    records=list(rows(root/"registrations.tsv.gz"))
    keys={x["run"] for x in panel()}
    by={r["run_accession"]:r for r in records}
    targets=set()
    ensure(len(by)==len(records) and list(by)==sorted(by),"reused or unsorted run")
    for r in rows(root/"sources.tsv"):
        key=r["query"]
        picked=[v for v in records if key in {v["study_accession"],v["run_accession"]}]
        targets.update(v["run_accession"] for v in picked)
        ensure(len(picked)==int(r["targets"])<=int(r["received"]) and URL.format(key)==r["url"] and
               sha256(tsv(picked).encode()).hexdigest()==r["sorted_sha256"],"report drift "+key)
    missing=set((root/"missing.txt").read_text().splitlines())
    ensure(targets==by.keys() and keys==targets|missing and not missing&targets,"incomplete coverage declaration")
    print("verified",len(by),len(missing),"unmatched")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cache",type=Path)
    p.add_argument("--fetch",action="store_true")
    p.add_argument("--output",type=Path)
    p.add_argument("--verify",type=Path,default=DIR)
    a=p.parse_args()
    if a.fetch and not a.cache or a.output and not a.cache:
        p.error("set --cache for retrieval or export")
    if a.cache:
        with TemporaryDirectory() as d:
            dest=a.output or Path(d)
            export(a.cache,dest,a.fetch)
            if not a.output:
                for f in dest.iterdir():
                    ensure(check_file(f)==check_file(a.verify/f.name),"report changed "+f.name)
    verify(a.output or a.verify)
