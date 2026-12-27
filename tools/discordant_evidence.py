"""Verify the small, source-linked botanical catalogue behind report 129."""
import argparse
from hashlib import sha256
from pathlib import Path
import sys
import xml.etree.ElementTree as ET

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from tibo.systematics import rows,tsv,DATA,GEN,ensure
from tibo.systematics.discordant import audit

ROOT=HERE.parent/"docs/research"
XML="https://www.ebi.ac.uk/ena/browser/api/xml/"
URL="https://www.ebi.ac.uk/ena/portal/api/filereport?accession={}&result=read_run&fields=run_accession,study_accession,sample_accession,secondary_sample_accession,scientific_name,experiment_title&format=tsv"


def trace(cache,key):
    if key.startswith("GCA_"):
        p=cache/(key+".xml")
        a=ET.parse(p).getroot().find("ASSEMBLY")
        ensure(a.attrib["accession"]==key,"wrong assembly version")
        sample=a.findtext("./SAMPLE_REF/IDENTIFIERS/PRIMARY_ID") or a.findtext("./SAMPLE_REF/PRIMARY_ID")
        url=XML+key
    else:
        p=cache/(key+".tsv")
        a,=rows(p)
        ensure(a["run_accession"]==key,"wrong run report")
        sample=a["sample_accession"]
        url=URL.format(key)
    j=cache/(sample+".xml")
    tree=ET.parse(j).getroot().find("SAMPLE")
    ensure(tree.attrib["accession"]==sample,"wrong ENA sample")
    fields={c.findtext("TAG"):c.findtext("VALUE") for c in tree.iter("SAMPLE_ATTRIBUTE")}
    return dict(accession=key,biosample=sample,scientific_name=tree.findtext("./SAMPLE_NAME/SCIENTIFIC_NAME"),
                specimen_voucher=fields.get("specimen_voucher",""),bio_material=fields.get("bio_material",""),
                record=url,sample_source=XML+sample,report_sha256=sha256(p.read_bytes()).hexdigest(),
                sample_sha256=sha256(j.read_bytes()).hexdigest())


def lookup(data,meta):
    needed={m[k] for m in meta.values() for k in ("kew","nuclear","new_kew","new_nuclear")}
    for s,p in (("kew4",DATA/"kew4"),("nuclear",GEN)):
        for r in rows(p/(s+"_samples.tsv.gz")):
            k=r["sample"]
            if k not in needed:
                continue
            needed.remove(k)
            acc=r["accession"]
            d=data(acc)
            ensure(d["accession"]==acc and d["record"]==(XML+acc if acc.startswith("GCA_") else URL.format(acc))
                and d["sample_source"]==XML+d["biosample"] and
                all(len(d[key])==64 for key in ("report_sha256","sample_sha256")),"unsupported attribution")
            yield dict(study=s,sample=k,accession=acc,name=r["scientific_name"],voucher=r["voucher"],
                      herbarium=r["herbarium"],specimen=r.get("specimen_id",""),biosample=d["biosample"],
                      archive_name=d["scientific_name"],archive_voucher=d["specimen_voucher"],
                      archive_material=d["bio_material"],source=d["sample_source"])
    ensure(not needed,"missing publication tip")


def build(cache,output):
    meta,checks=audit()
    tracefile=ROOT/"129-sources.tsv"
    catalogue={r["accession"]:r for r in rows(tracefile)} if not cache else {}
    seen=set()
    def get(k):
        if cache and k not in catalogue:
            catalogue[k]=trace(cache,k)
        seen.add(k)
        return catalogue[k]
    register=list(lookup(get,meta))
    ensure(len(register)==28 and len(catalogue)==19 and seen==set(catalogue),"changed control scope")
    for name,body in [("summary",checks),("registration",register),("sources",[catalogue[k] for k in sorted(catalogue)])]:
        path=(output or ROOT)/("129-"+name+".tsv")
        if output:
            with path.open("x") as f:
                f.write(tsv(body))
        else:
            ensure(path.read_text()==tsv(body),"changed report "+name)
    print("checked",len(register),"records",len(catalogue),"archive entries",len(checks),"panel summaries")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache",type=Path)
    parser.add_argument("--output",type=Path)
    args=parser.parse_args()
    build(args.cache,args.output)
