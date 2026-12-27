"""Build a small nomenclature index without substituting names for genetic evidence.

WCVP v16 (2026-06-04), Govaerts R. (ed.), Royal Botanic Gardens, Kew,
doi:10.34885/egs6-cp24, CC BY 3.0. Source rows filtered, fields selected and
aggregated by TIBO. No sequence, locality or habitat data are imported.
"""
import argparse
from collections import Counter, defaultdict
from pathlib import Path
import gzip
import sys
from zipfile import ZipFile
import io
import json
import csv

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from tibo.systematics import DATA, GEN, REF, check_file, rows, tsv, ensure, dump
from tibo.systematics.reference import Reference

SHA = "d32ea2b3a85e489b14e83bcc9eae7274532e1d113753f7be290d4b2dfde573fa"
COLS = ("plant_name_id","ipni_id","taxon_rank","taxon_status","family","genus_hybrid",
        "genus","species_hybrid","taxon_name","taxon_authors","accepted_plant_name_id",
        "basionym_plant_name_id","homotypic_synonym","parent_plant_name_id","powo_id","reviewed")
EXTRAS = {"3324623","3331747"}  # Check separately, outside the 418 observed family labels.


def compress(path, items):
    with path.open("wb") as file, gzip.GzipFile(filename="",fileobj=file,mode="wb",mtime=0) as zipped:
        zipped.write(tsv(items).encode())


def select(reads, targets):
    result = {k:v for k,v in reads.items() if k in targets}
    return result


def extract(archive, out, expanded=False):
    ensure(check_file(archive)==SHA,"expected WCVP v16, 4 June 2026")
    reference = Reference()
    families = set(reference.old)|set(reference.families)|{"Thismiaceae"}
    alis = {k for k,v in reference.families.items() if v=="Alismatales"}
    targets = set()
    studies = sorted(GEN.glob("*_samples.tsv.gz"))
    if expanded:
        studies.append(DATA/"kew4"/"kew4_samples.tsv.gz")
    species = []
    for path in studies:
        targets.update(r["scientific_name"] for r in rows(path) if r["scientific_name"])
    targets.update(r["original"] for r in json.loads((DATA/"species_names.json").read_text())["records"])
    targets.update(reference.unplaced)
    targets.update(r["record"] for r in reference.unplaced.values())
    targets.update({"Oryza sativa"})
    audits = {r["wcvp_id"] for r in rows(DATA/"parent_audit.tsv")}
    accepted, counts, selected = {}, Counter(), {}
    summary = Counter()
    by_genus = defaultdict(Counter)
    observed = set()
    no_accepted_parent = []

    with ZipFile(archive) as z:
        def records():
            # A strict pipe-separated read. Hash pins the member layout.
            with z.open("wcvp_names.csv") as f:
                columns = next(f).decode("utf-8-sig").rstrip("\r\n").split("|")
                ensure([columns[k] for k in (0,2,3,4,6,21,23,27,29)]==
                       ["plant_name_id","taxon_rank","taxon_status","family","genus","taxon_name",
                        "accepted_plant_name_id","parent_plant_name_id","hybrid_formula"],"WCVP header")
                take = [columns.index(x) for x in COLS]
                for n,line in enumerate(f,2):
                    r = line.decode("utf8").rstrip("\r\n").split("|")
                    ensure(len(r)==len(columns), f"WCVP field count at {n}")
                    yield r,n,take

        for v,n,take in records():
            wid,_,rank,status,fam=v[:5]
            if fam in families:
                observed.add(fam)
                counts[status,rank]+=1
            if fam in alis:
                summary[status,rank]+=1
            if status=="Accepted" and (fam in families or wid in EXTRAS):
                ensure(wid==v[23] and wid not in accepted,"WCVP inconsistent accepted ID")
                accepted[wid]=(rank,v[27],v[6],fam)
                if rank=="Species":
                    if expanded and fam in families:
                        species.append(dict(plant_name_id=wid,ipni_id=v[1],taxon_name=v[21],taxon_authors=v[22],
                             parent_plant_name_id=v[27],family=fam,hybrid_sign=int(bool(v[7] or v[5])),
                             hybrid_formula=int(bool(v[29])),source_row=n))
                    g=by_genus[v[27]]
                    g["species_rows"]+=1
                    if v[7] or v[5]:
                        g["hybrid_sign"]+=1
                    if v[29]:
                        g["hybrid_formula"]+=1
            if (fam in alis or v[21] in targets or wid in audits or
                (rank=="Genus" and status=="Accepted" and fam in families)):
                selected[wid] = dict(zip(COLS,(v[i] for i in take)), row=n, formula_present=int(bool(v[29])))
        # Parents and non-accepted name targets cannot be inferred from the spelling of the genus.
        for w,(rank,p,gen,fam) in accepted.items():
            if rank=="Genus":
                continue
            parent = accepted.get(p)
            if not parent or parent[2:]!=(gen,fam) or parent[0]!=("Genus" if rank=="Species" else "Species"):
                no_accepted_parent.append(w)
        ensure(set(no_accepted_parent)==audits,"parent audit drift")
        # Include cross-family targets of the retained names, keeping their original status.
        while True:
            want = {r[k] for r in selected.values() for k in
                    ("accepted_plant_name_id","parent_plant_name_id","basionym_plant_name_id")
                    if r[k]} - selected.keys()
            if not want:
                break
            found = set()
            for v,n,take in records():
                if v[0] in want:
                    found.add(v[0])
                    selected[v[0]]=dict(zip(COLS,(v[i] for i in take)),row=n,formula_present=int(bool(v[29])))
            if not found:
                break
        dangling=sorted(want)
    genera = []
    for wid,(rank,p,g,fam) in sorted(accepted.items()):
        if rank!="Genus":
            continue
        r=selected[wid]
        cnt=by_genus[wid]
        genera.append(dict(wcvp_id=wid,name=r["taxon_name"],genus=g,source_family=fam,
                           species_rows=cnt["species_rows"],hybrid_sign=cnt["hybrid_sign"],
                           formula_present=cnt["hybrid_formula"]))
    out.mkdir(parents=True,exist_ok=True)
    if expanded:
        ensure(len(species)==counts["Accepted","Species"],"species list coverage")
        compress(out/"species.tsv.gz",species)
        previous=list(rows(REF/"wcvp_names.tsv.gz"))
        for r in previous:
            old=selected.pop(r["plant_name_id"])
            ensure({k:str(v) for k,v in old.items()}==r,"legacy name changed")
        compress(out/"additional.tsv.gz",(selected[k] for k in sorted(selected,key=int)))
        record=dict(source=json.loads((DATA/"species_names.json").read_text())["source"],
                    dataset=studies[-1].name,sha256=check_file(studies[-1]),additional_names=len(selected),
                    accepted_species=len(species),stored_fields=list(species[0]))
        (out/"lookup.json").write_text(dump(record))
        print({k:v for k,v in record.items() if isinstance(v,int)})
        return
    compress(out/"wcvp_names.tsv.gz",(selected[k] for k in sorted(selected,key=int)))
    compress(out/"wcvp_genera.tsv.gz",genera)
    meta = dict(source=json.loads((DATA/"species_names.json").read_text())["source"],
                sampling_inputs={k.name:check_file(k) for k in studies},raw_family_labels=len(observed),
                names_loaded=len(selected),accepted_genera=len(genera),
                species_rows_in_418_labels=counts["Accepted","Species"],
                species_rows_with_parent=sum(r["species_rows"] for r in genera),
                isolated=sorted(no_accepted_parent),dangling=dangling,
                focal=[dict(status=a,rank=b,count=n) for (a,b),n in sorted(summary.items())])
    (out/"wcvp_summary.json").write_text(dump(meta))
    print({k:v for k,v in meta.items() if k not in ("focal","source","sampling_inputs","isolated")})


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("archive",type=Path)
    p.add_argument("--output",type=Path)
    p.add_argument("--expanded",action="store_true")
    a=p.parse_args()
    extract(a.archive,a.output or (DATA/"reference" if a.expanded else REF),a.expanded)
