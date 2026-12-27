"""Retain accession-level metadata from the NCBI Datasets helper. No sequences."""
from pathlib import Path
from collections import Counter
import argparse
from hashlib import sha256
import json
import re
import sys
import subprocess
from datetime import datetime,timezone

HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE.parent),str(HERE)]
from tibo.systematics import rows,DATA,GEN,tsv,ensure
from tibo.systematics.materials import identities

DEST=DATA/"registrations"
PAGESIZE=25
CANON="https://www.ncbi.nlm.nih.gov/datasets/genome/{}/"


def requested():
    keys=set()
    for study,path in (("nuclear",GEN),("kew4",DATA/"kew4"),("chen",GEN)):
        for r in rows(path/(study+"_samples.tsv.gz")):
            for k in identities(study,r):
                if k.startswith("assembly:"):
                    keys.add(k.split(":",1)[1])
    return sorted(keys)


def read_batch(cache,keys,runtime,script,all_versions):
    token=sha256(",".join(keys).encode()).hexdigest()[:20]
    file=cache/(("versions-" if all_versions else "genomes-")+token+".json")
    if file.exists():
        entry=json.loads(file.read_text())
        ensure(entry["requested"]==keys,"catalogue cache collision")
        return entry
    request=dict(path="genome/accession/"+",".join(keys)+"/dataset_report",record_path="reports",
                 params={"page_size":40},max_depth=6,max_items=48,timeout_sec=60)
    if all_versions:
        request["params"]={"filters.assembly_version":"all_assemblies","filters.exclude_atypical":False,
                           "filters.exclude_paired_reports":False,"page_size":100}
        request["max_items"]=100
    result=subprocess.run([runtime,"-B",script],input=json.dumps(request),capture_output=True,text=True,check=False)
    if not result.stdout.strip():
        raise ValueError("no reply from NCBI helper")
    data=json.loads(result.stdout)
    if not data["ok"]:
        print("unavailable",keys[0],data["error"]["code"],flush=True)
        return None
    sources=[s for s in data.get("sources",[]) if s.get("supports_claim") and s.get("kind")=="evidence"]
    if data.get("truncated"):
        print("truncated",keys[0],flush=True)
        return None
    records=[]
    for r in data.get("records",[]):
        acc=r["accession"]
        if acc not in keys:
            continue
        ensure(sources,"unverified helper output")
        info=r.get("assembly_info",{})
        paired=r.get("paired_accession","")
        sample=info.get("biosample",{}).get("accession","")
        organism=r.get("organism",{})
        records.append(dict(accession=acc,paired=paired,biosample=sample,
                            status=info.get("assembly_status",""),taxon=organism.get("tax_id",""),
                            name=organism.get("organism_name",""),url=CANON.format(acc)))
    entry=dict(requested=keys,records=records,sources=sources,checked_sources=data.get("checked_sources",[]),
               date=datetime.now(timezone.utc).date().isoformat())
    file.write_text(json.dumps(entry,ensure_ascii=False))
    return entry


def collect(a):
    a.cache.mkdir(exist_ok=True,parents=True)
    a.output.mkdir(exist_ok=True,parents=True)
    keys=requested()
    records={}
    checked=[]
    def batch(selected,all_versions=False):
        entry=read_batch(a.cache,selected,a.runtime,a.helper,all_versions)
        if entry is None:
            return False
        checked.append(dict(mode="all_assemblies" if all_versions else "default",asked=",".join(selected),received=len(entry["records"]),
            checked_sources=json.dumps(entry["checked_sources"],sort_keys=True),
            sources=json.dumps(entry["sources"],sort_keys=True),date=entry["date"]))
        for r in entry["records"]:
            ensure(r["accession"] not in records,"duplicate assembly response")
            records[r["accession"]]=r
        return True
    consecutive=0
    for i in range(0,len(keys),PAGESIZE):
        consecutive=0 if batch(keys[i:i+PAGESIZE]) else consecutive+1
        ensure(consecutive<=3,"multiple consecutive errors")
        print("matched",len(records),"of",min(len(keys),i+PAGESIZE),flush=True)
    missing=sorted(set(keys)-records.keys())
    ensure(len(missing)<=250,"too many unreturned versions, review the response")
    for i in range(0,len(missing),PAGESIZE):
        batch(missing[i:i+PAGESIZE],True)
    for key in sorted(set(missing)-records.keys()):
        batch([key],True)
    (a.output/"assemblies.tsv").write_text(tsv(records[k] for k in sorted(records)))
    (a.output/"assembly-queries.tsv").write_text(tsv(checked))
    (a.output/"unreturned-assemblies.txt").write_text("".join(k+"\n" for k in keys if k not in records))


def verify(folder):
    ask=Counter()
    for q in rows(folder/"assembly-queries.tsv"):
        keys=q["asked"].split(",")
        sources=json.loads(q["sources"])
        ensure(not int(q["received"]) or any(s["supports_claim"] and s["kind"]=="evidence" for s in sources),
               "no evidence for returned metadata")
        ask.update(keys)
    seen=set()
    for r in rows(folder/"assemblies.tsv"):
        acc=r["accession"]
        ensure(acc not in seen and ask[acc]>0 and r["url"]==CANON.format(acc) and
               (not r["biosample"] or re.fullmatch("SAM[A-Z]+[0-9]+",r["biosample"])), "wrong assembly entry")
        seen.add(acc)
    missing=(folder/"unreturned-assemblies.txt").read_text().splitlines()
    ensure(sorted(set(requested())-seen)==missing and seen<=set(requested()),"wrong coverage")
    print("catalogue assemblies",len(seen),"not returned",len(missing))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--helper",type=Path,help="path to scripts/ncbi_datasets.py from ncbi-datasets-skill")
    p.add_argument("--runtime",type=Path,default=Path(sys.executable))
    p.add_argument("--cache",type=Path)
    p.add_argument("--output",type=Path)
    p.add_argument("--verify",type=Path,default=DEST)
    a=p.parse_args()
    if a.helper:
        if not a.cache or not a.output:
            p.error("retrieval needs --cache and --output")
        collect(a)
    verify(a.output or a.verify)
