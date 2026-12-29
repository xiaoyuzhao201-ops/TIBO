"""G51. Authenticate one original study entry, ENA accessions and Kew's GBIF record.

Only public non-sequence metadata are opened. All retrieved responses are
kept outside this package. The default check needs no network or workbook.
"""
import argparse
import csv
import gzip
import json
import sys
from hashlib import sha256
from pathlib import Path
from xml.etree import ElementTree as ET
from zipfile import ZipFile

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]))
from study.marine_inputs.inputs import sheet
from tibo.benchmark import deliver
from tibo.early_decisions import source
from tibo.eminium import RECORD,UNIT,BLOCK
from tibo.systematics import ensure,rows,dump,tsv

FINAL=HERE/"records"
DW="http://rs.tdwg.org/dwc/terms/"
NAME="Eminium spiculatum"
BARCODE="K000400424"
ID="s06714"
RUN="ERR7618832"
ENA="https://www.ebi.ac.uk/ena/browser/api/xml/"
GBIF="https://api.gbif.org/v1/occurrence/"
FILES={
 "ERR7618832.tsv":"https://www.ebi.ac.uk/ena/portal/api/filereport?accession=ERR7618832&result=read_run&fields=run_accession,sample_accession,secondary_sample_accession,study_accession,scientific_name,sample_alias&format=tsv",
 **{k+".xml":ENA+k for k in ("ERR7618832","ERX7189412","SAMEA11052306")},
 "gbif.json":GBIF+"search?catalogNumber=K000400424",
 "specimen-verbatim.json":GBIF+"912335270/verbatim",
 "citation-verbatim.json":GBIF+"4527472146/verbatim",
 "specimen-dataset.json":"https://api.gbif.org/v1/dataset/cd6e21c8-9e8a-493a-8a76-fbf7862069e5",
 "citation-dataset.json":"https://api.gbif.org/v1/dataset/4195e042-b632-47ba-9545-32a5e3033ff7",
}
Z24="https://zenodo.org/records/10778207/files/Figures_tables_files.zip"
BOOK="Figures_tables_files/Supplementary_Tables.xlsx"


def registered():
    base=HERE.parents[1]
    catalog=json.loads(gzip.decompress((base/"site/data/catalog.json.gz").read_bytes()))["rows"]
    match,=[r for r in catalog if RECORD==r[0] or ID==r[1] or UNIT==r[2] or RUN in r[10].split(",") or r[4]==NAME]
    ensure(match[:5]==[RECORD,ID,UNIT,"nuclear",NAME] and match[10]==RUN,"catalogue collision")
    row,=[r for r in rows(HERE.parent/"marine_inputs/locators.tsv") if r["record"]==RECORD]
    ensure((row["row"],row["match"],row["missing"])==("8670","unknown","no_rule") and not row["donor"],"different historical locator")
    item,=[r for r in rows(source(HERE.parent/"g28/results","units.tsv.gz")) if r["unit"]==UNIT]
    ensure(item["block"]==BLOCK and not item["anchor"] and item["records"]==RECORD,"not a singleton addition")
    return row


def extract_ena(text,xml):
    row,=list(csv.DictReader(text.splitlines(),delimiter="\t"))
    run=xml["ERR7618832"].find("RUN")
    ex=xml["ERX7189412"].find("EXPERIMENT")
    sample=xml["SAMEA11052306"].find("SAMPLE")
    ensure(run.get("accession")==row["run_accession"]==RUN and run.find("EXPERIMENT_REF").get("accession")==ex.get("accession")=="ERX7189412","ambiguous run")
    ensure(sample.get("accession")==row["sample_accession"]=="SAMEA11052306" and
           sample.findtext("IDENTIFIERS/SECONDARY_ID")==row["secondary_sample_accession"]==ex.find(".//SAMPLE_DESCRIPTOR").get("accession")=="ERS8702016" and
           sample.get("alias")==row["sample_alias"] and sample.findtext("SAMPLE_NAME/SCIENTIFIC_NAME")==row["scientific_name"]==NAME,"different sample")
    values={}
    for att in sample.findall("SAMPLE_ATTRIBUTES/SAMPLE_ATTRIBUTE"):
        k=att.findtext("TAG")
        if k in ("specimen_voucher","collection_date","collectorNo","bio_material","isolation_source","collected_by","geographic location (country and/or sea)"):
            ensure(k not in values,"ambiguous voucher attribute")
            values[k]=att.findtext("VALUE")
    return dict(**row,experiment=ex.get("accession"),study=ex.find("STUDY_REF").get("accession"),**values)


def specimen(raw,ds):
    def get(k):return raw.get(DW+k,"")
    names=[r[DW+"scientificName"] for r in raw.get("extensions",{}).get(DW+"Identification",[])]
    ensure(raw["datasetKey"]==ds["key"] and "by/4.0" in ds["license"],"collection attribution")
    return {"key":str(raw["key"]),"datasetKey":ds["key"],"doi":ds["doi"],"license":ds["license"],
            "identification_names":"|".join(names),**{k:get(k) for k in ("occurrenceID","basisOfRecord","institutionCode","catalogNumber","recordedBy","recordNumber",
                  "eventDate","scientificName","identifiedBy","habitat")}}


def audit(extract,gb):
    origin=registered()
    meta,seq,search=extract["table"],extract["ena"],extract["lookup"]
    ensure(meta["row"]==origin["row"] and meta["A"]==ID and meta["J"]==NAME and meta["P"]=="Hepper, F.N. 13130"
           and meta["Q"]=="K ("+BARCODE+")" and meta["U"]==RUN and meta["H"]+" "+meta["I"]==NAME,"different workbook cells")
    ensure(seq["run_accession"]==meta["U"] and seq["experiment"]=="ERX7189412" and
        seq["sample_accession"]=="SAMEA11052306" and seq["secondary_sample_accession"]=="ERS8702016"
        and seq["study_accession"]=="PRJEB49293" and seq["scientific_name"]==NAME and seq["collection_date"]=="1999"
        and seq["bio_material"]==BARCODE and seq["isolation_source"]=="K:Herbarium:"+BARCODE and
        seq["specimen_voucher"]==seq["collected_by"]+" 13130 (K); "+BARCODE,"voucher chain")
    ensure(sorted(r["key"] for r in gb)==search==["4527472146","912335270"],"new same-number entry")
    for r in gb:
        ensure(r["scientificName"]==NAME and r["catalogNumber"]==BARCODE and r["recordNumber"]==seq["collectorNo"]=="13130" and r["institutionCode"]=="K","record collision")
    v,=[r for r in gb if r["basisOfRecord"]=="PreservedSpecimen"]
    c,=[r for r in gb if r["basisOfRecord"]=="MaterialCitation"]
    ensure(v["key"]=="912335270" and v["doi"]=="10.15468/ly60bx" and v["eventDate"][:10]=="1999-04-24" and v["recordedBy"]==seq["collected_by"]
           and v["habitat"]=="open field terrace" and v["identification_names"]=="Helicophyllum crassipes" and v["identifiedBy"]=="unknown","different original specimen")
    ensure(c["key"]=="4527472146" and c["doi"]=="10.15468/4njn8b" and c["occurrenceID"]==meta["A"] and c["recordedBy"]+" "+c["recordNumber"]==meta["P"]
           and not c["habitat"],"citation is not a second observation")


def extract(raw,zipfile):
    def read(k): return (raw/k).read_bytes()
    def parsed(k): return json.loads(read(k+".json"))
    with ZipFile(zipfile) as package:
        ensure(package.namelist().count(BOOK)==1,"ambiguous worksheet")
        data=package.read(BOOK)
    ensure(sha256(data).hexdigest()=="4c395acc3d2bae8105a1294680ce1ab6b059a5918f7a11af47fe1846cb6c4bbf","changed Z24 S1")
    entries=sheet(data,"AHIJPQRU")
    m,=[k for k,r in entries.items() if r.get("A")==ID or r.get("J")==NAME or BARCODE in r.get("Q","") or RUN in r.get("U","")]
    seq=extract_ena(read("ERR7618832.tsv").decode(),{k:ET.fromstring(read(k+".xml")) for k in ("ERR7618832","ERX7189412","SAMEA11052306")})
    lookup=parsed("gbif")
    ensure(lookup["endOfRecords"] and lookup["count"]==len(lookup["results"]) and not lookup["offset"],"incomplete same-number lookup")
    meta={"table":dict(row=m,**entries[m]),"ena":seq,"lookup":sorted(str(r["key"]) for r in lookup["results"])}
    gb=[specimen(parsed(k+"-verbatim"),parsed(k+"-dataset")) for k in ("specimen","citation")]
    audit(meta,gb)
    receipt=[dict(name=BOOK,url=Z24,bytes=len(data),sha256=sha256(data).hexdigest())]
    receipt.extend(dict(name=k,url=u,bytes=len(read(k)),sha256=sha256(read(k)).hexdigest()) for k,u in FILES.items())
    return {"sample.json":dump(meta),"catalogue.tsv":tsv(gb),"receipt.tsv":tsv(receipt)}


def local():
    audit(json.loads(source(FINAL,"sample.json").read_bytes()),list(rows(source(FINAL,"catalogue.tsv"))))
    receipt=list(rows(source(FINAL,"receipt.tsv")))
    ensure({r["name"]:r["url"] for r in receipt}=={BOOK:Z24,**FILES} and len(receipt)==len(FILES)+1,"receipt")
    print("OK",ID,RUN,"K000400424","one preserved specimen and one citation")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--raw",type=Path)
    p.add_argument("--zip",type=Path)
    p.add_argument("--out",type=Path)
    p.add_argument("--urls",action="store_true")
    a=p.parse_args()
    if a.urls:
        for k,v in FILES.items(): print(k,v,sep="\t")
    elif a.raw and a.zip:
        print(deliver(a.out or FINAL,extract(a.raw,a.zip),a.out is None))
    else:
        ensure(not (a.raw or a.zip or a.out),"need --raw and --zip together")
        local()
