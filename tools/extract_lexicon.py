"""Extract an attribution-preserving local index from the pinned WCVP v16 snapshot."""
from collections import Counter
from pathlib import Path
from zipfile import ZipFile
import sys,argparse,csv,gzip,io,json
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from tibo.systematics import DATA,REF,GEN,rows,check_file,dump,ensure

COLUMNS=("plant_name_id","ipni_id","taxon_rank","taxon_status","family","taxon_name",
         "taxon_authors","accepted_plant_name_id","parent_plant_name_id","powo_id","reviewed")
EXTRA={"3324623","3331747"}


def data(file):
    with ZipFile(file) as z,z.open("wcvp_names.csv") as stream:
        header=next(stream).decode("utf-8-sig").rstrip("\r\n").split("|")
        fields=[header.index(col) for col in COLUMNS]
        for i,line in enumerate(stream,2):
            content=line.decode().rstrip("\r\n").split("|")
            ensure(len(content)==len(header),"WCVP field count at "+str(i))
            yield i,tuple(content[j] for j in fields)


def extract(file,out):
    source=json.loads((REF/"wcvp_summary.json").read_text())["source"]
    ensure(check_file(file)==source["sha256"],"expected WCVP v16 from 2026-06-04")
    families={r["source_family"] for r in rows(REF/"wcvp_genera.tsv.gz")}
    ensure(len(families)==418,"family scope changed")
    # Keep out-of-scope records only to flag collisions, follow references or
    # resolve the two documented exceptions. Never count them in the denominator.
    external={}
    used=set()
    names=set()
    ids=set()
    counts=Counter()
    for i,r in data(file):
        key,_,rank,status,family,name,_,target,parent,_,_=r
        ensure(key and key not in ids,"missing or reused name ID")
        ids.add(key)
        if family not in families:
            external[key]=r
            continue
        names.add(name.casefold())
        used.update((target,parent))
        counts[status]+=1
    names.discard("")
    used.discard("")
    also={k:"ambiguous_name" for k,r in external.items() if r[5].casefold() in names}
    also.update({k:"manual_review" for k in EXTRA})
    while True:
        needed=used & (external.keys()-also.keys())
        for k in needed:
            also[k]="link_only"
        new={v for k in also for v in external[k][7:9] if v and v not in used}
        if not new:
            break
        used.update(new)
    missing=sorted(used-ids)
    del ids,used,names
    out.mkdir(exist_ok=True,parents=True)
    from contextlib import ExitStack
    shards=[]
    scope_counts=Counter()
    with ExitStack() as stack:
        for i,r in data(file):
            key=r[0]
            if key in external and key not in also:
                continue
            if not shards or shards[-1]["records"]==500000:
                name=f"usage-{len(shards)+1}.tsv.gz"
                shards.append(dict(file=name,records=0))
                f=stack.enter_context((out/name).open("wb"))
                z=stack.enter_context(gzip.GzipFile(filename="",fileobj=f,mode="wb",mtime=0))
                writer=csv.writer(stack.enter_context(io.TextIOWrapper(z,encoding="utf-8",newline="")),
                                  delimiter="\t",lineterminator="\n")
                writer.writerow((*COLUMNS,"source_row","scope"))
            scope=also.get(key,"within")
            writer.writerow((*r,i,scope))
            shards[-1]["records"]+=1
            scope_counts[scope]+=1
    for shard in shards:
        shard["sha256"]=check_file(out/shard["file"])
    report=dict(source=source,families=len(families),scope=dict(scope_counts),
            statuses_in_scope=dict(counts),missing_targets=missing,shards=shards)
    (out/"manifest.json").write_text(dump(report),encoding="utf-8")
    return report


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("file",type=Path)
    p.add_argument("--output",type=Path,default=DATA/"lexicon")
    a=p.parse_args()
    print(dump(extract(a.file,a.output)))
