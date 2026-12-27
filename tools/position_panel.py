"""Project a fitted numeric backbone to exact shared material, then place each additional tip.

The exterior of each source is kept as a single direction in the reference
but exterior samples remain distinct observations in the source gene trees.
"""
import argparse
from collections import Counter,defaultdict
from fractions import Fraction
import csv
from hashlib import sha256
import io
from pathlib import Path
import re
import subprocess
import sys
from tempfile import TemporaryDirectory

HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE.parent),str(HERE)]
from tibo.systematics import DATA,GEN,ensure,rows,tsv,check_file,dump
from tibo.systematics.tree import Index
from tibo.locus_science import content
from tibo.systematics.insertion import collapse
from score_loci import writer

ROSTER=DATA/"extent/roster.tsv.gz"
BASE=DATA/"inference/scores/candidate.tsv.gz"
SOURCE={"chen":"chen-loci","chen50":"chen-contracted","onekp":"onekp-loci",
        "onekpraw":"onekp-uncontracted","z24":"z24-loci","z24raw":"z24-raw",
        "z24retained":"z24-retained","z24cut":"z24-contracted"}
REF={k:("chen" if k.startswith("chen") else "onekp" if k.startswith("onekp") else "nuclear") for k in SOURCE}
PROJECTS=tuple(SOURCE)
NUMBER=re.compile("[0-9]+")
SETS=("optima","even","odd","normalized_bound","union","intersection")


def unpack(s):
    out=set()
    for item in s.split(",") if s else ():
        a,sep,b=item.partition("-")
        start=int(a)
        stop=int(b) if sep else start
        ensure(0<start<=stop,"bad interval")
        out.update(range(start,stop+1))
    return out


def join(t,ref,roster=ROSTER):
    records=list(rows(roster))
    shared={r["unit"]:r["sample"] for r in records if r["genealogy"]=="gen.kew4"}
    ensure(len(shared)==len(t.leaf) and set(shared.values())==t.leaf.keys(),"wrong Kew universe")
    peer={r["sample"]:r for r in records if r["genealogy"]=="gen."+ref}
    samples=Index(rows(GEN/(ref+".tsv.gz"))).tips
    anchors={k:shared[r["unit"]] for k,r in peer.items() if r["unit"] in shared}
    ensure(len(peer)==len(samples) and len(anchors)==len(set(anchors.values())),"incompatible peer samples")
    order,branches,projection=collapse(t,set(anchors.values()))
    terms=[peer[k] for k in samples if k not in anchors]
    return peer,samples,anchors,order,branches,projection,terms


def prepare(panel,folder,index,path):
    peer,samples,anchors,order,branches,projection,terms=index
    outside=list(rows(folder/"outgroups.tsv"))
    ext=len(outside)
    n=len(samples)+ext
    names={r["sample"]:i for i,r in enumerate(terms,1)}
    xrefs=[]
    convert={}
    for i,s in enumerate(samples,1):
        target=anchors.get(s,"")
        j=order[target] if target else len(anchors)+ext+names[s]
        xrefs.append(dict(entry=i,local=j,sample=s,record=peer[s]["record"],unit=peer[s]["unit"],
                         anchor=target,query=names.get(s,"")))
        convert[str(i)]=str(j)
    for i,r in enumerate(outside,1):
        ensure(int(r["tip"])==len(samples)+i,"unnumbered external")
        convert[r["tip"]]=str(len(anchors)+i)
    ensure(set(map(int,convert.values()))==set(range(1,n+1)),"nonbijective gene recoding")
    manifest=list(rows(folder/"manifest.tsv"))
    with path.open("w",encoding="ascii") as f:
        print(n,len(branches),file=f)
        for r in branches:
            print(r["parent"],r["tip"],file=f)
        print(ext,file=f)
        for (key,tree),r in zip(content(folder/"topologies.tsv.gz","locus\ttree"),manifest,strict=True):
            ensure(key==r["locus"] and int(r["tips"])==1+tree.count(","),"locus manifest mismatch")
            print(key,NUMBER.sub(lambda m:convert[m[0]],tree),file=f)
    return xrefs


def refine(record,cell_rows):
    """Resolve the safe fixed-point shortlist exactly, preserving true ties."""
    candidates=sorted(unpack(record["normalized_bound"]))
    valid=int(record["valid"])
    changed={}
    values=Counter()
    seen=set()
    count=0
    for r in cell_rows:
        i=int(r["index"])
        n=int(r["trials"])
        ensure(n>0 and i>0 and i not in seen,"duplicate or empty locus")
        seen.add(i)
        if r["deltas"]:
            ensure(len(candidates)>1,"unneeded fractional correction")
            for edge,v in zip(candidates,r["deltas"].split(","),strict=True):
                ensure(abs(int(v))<=n,"invalid score")
                values[edge]+=Fraction(int(v),n)
            count+=1
        if r["omitted"]:
            changed[i]=unpack(r["omitted"])
    ensure(count==(valid if len(candidates)>1 else 0) and len(changed)==int(record["changed"]),
           "incomplete gene correction data")
    first=unpack(record["optima"])
    ensure(all(s!=first and s for s in changed.values()) and sum(not s&first for s in changed.values())==
           int(record["disjoint"]),"wrong gene omission detail")
    best=max(values.values(),default=0)
    return {edge for edge in candidates if values[edge]==best},changed


def evaluate(binary,panel,folder,index,tmp):
    peer,samples,anchors,order,branches,projection,terms=index
    path=tmp/"trees"
    xrefs=prepare(panel,folder,index,path)
    archive=tmp/"detail.tsv"
    with path.open("rb") as f:
        data=subprocess.check_output([str(binary),"--records",str(archive)],stdin=f)
    details=defaultdict(list)
    for item in rows(archive):
        details[int(item["query"])].append(item)
    genes=[r["locus"] for r in rows(folder/"manifest.tsv")]
    answers=list(csv.DictReader(io.StringIO(data.decode("ascii")),delimiter="\t"))
    groups=Counter(projection.values())
    ensure(set(groups)==set(range(1,len(branches)+1)),"missing edge")
    results=[]
    for i,(r,orig) in enumerate(zip(answers,terms,strict=True),1):
        ensure(r["query"]==str(i),"unmatched placement")
        opts={name:unpack(r[name]) for name in SETS}
        first=opts["optima"]
        norm,changed=refine(r,details.pop(i,[]))
        r["normalized"]=",".join(map(str,sorted(norm)))
        r["omissions"]=";".join(genes[k-1]+"="+",".join(map(str,sorted(w))) for k,w in sorted(changed.items()))
        opts["normalized"]=norm
        ensure(first and all(s<=groups.keys() for s in opts.values()),"invalid insertion positions")
        ensure(0<=int(r["varying"])<=int(r["valid"])<=int(r["present"]) and
               0<=int(r["disjoint"])<=int(r["changed"])<=int(r["valid"]) and
               (bool(int(r["varying"])) or first==groups.keys()),"invalid coverage or deletion count")
        ensure(opts["intersection"]<=opts["union"],"incompatible deletion summary")
        result=dict(panel=panel,sample=orig["sample"],record=orig["record"],unit=orig["unit"],**r)
        for name,edges in opts.items():
            result[name+"_edges"]=len(edges)
            result[name+"_positions"]=sum(groups[k] for k in edges)
        result["unique_projected"]=int(len(first)==1)
        result["fixed_deletion"]=int(bool(int(r["valid"])) and not int(r["changed"]))
        result["agrees_half"]=int(opts["even"]==opts["odd"]==first)
        result["agrees_normalized"]=int(norm==first)
        result["agrees_bound"]=int(opts["normalized_bound"]==first)
        result["exact_position"]=branches[next(iter(first))-1]["node"] if result["optima_positions"]==1 else ""
        results.append(result)
    ensure(not details,"unexpected query")
    return xrefs,results


def report(panel,folder,index,ref,base,binary,tmp,roster=ROSTER):
    peer,samples,anchors,order,branches,projection,terms=index
    xrefs,results=evaluate(binary,panel,folder,index,tmp)
    stats=dict(panel=panel,reference=ref,units=len(peer),shared=len(anchors),queries=len(terms),
               projected=len(branches),positions=len(projection),input=check_file(folder/"topologies.tsv.gz"),
               reference_tree=check_file(base),materials=check_file(roster),
               membership=sha256(tsv(xrefs).encode()).hexdigest(),
               **{k:sum(r[k] for r in results) for k in ("unique_projected","fixed_deletion","agrees_half","agrees_normalized","agrees_bound")},
               unique_position=sum(bool(r["exact_position"]) for r in results),
               refined=sum(r["normalized_edges"]<r["normalized_bound_edges"] for r in results),
               normalized_ties=sum(r["normalized_edges"]>1 for r in results),
               robust_projected=sum(all(r[k] for k in ("unique_projected","fixed_deletion","agrees_half","agrees_normalized"))
                                    for r in results),
               no_information=sum(not int(r["varying"]) for r in results),
               deletion_disjoint=sum(int(r["disjoint"])>0 for r in results))
    print(dump(stats),flush=True)
    return stats,results,xrefs


def write_verified(path,data,verify):
    if verify or path.exists():
        ensure(path.read_bytes()==data,"placement file mismatch "+str(path))
    else:
        path.write_bytes(data)


def produce(binary,selected,folders,base,dest,tmp,verify,roster=ROSTER):
    t=Index(rows(base))
    if not verify:
        dest.mkdir(exist_ok=True)
    for ref in dict.fromkeys(REF[x] for x in selected):
        index=join(t,ref,roster)
        _,_,_,_,branches,projection,_=index
        write_verified(dest/(ref+"-tree.tsv"),tsv(branches).encode(),verify)
        p=tmp/(ref+"-positions.tsv.gz")
        with writer(p) as f:
            f.writerow(["node","edge"])
            f.writerows(projection.items())
        write_verified(dest/p.name,p.read_bytes(),verify)
        for panel in (name for name in selected if REF[name]==ref):
            stats,results,xrefs=report(panel,folders[panel],index,ref,base,binary,tmp,roster)
            write_verified(dest/(ref+"-registry.tsv"),tsv(xrefs).encode(),verify)
            write_verified(dest/(panel+".json"),dump(stats).encode(),verify)
            write_verified(dest/(panel+".tsv"),tsv(results).encode(),verify)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--panel",choices=SOURCE,action="append")
    p.add_argument("--folder",type=Path,help="replace the single selected panel with a test directory")
    p.add_argument("--base",type=Path,default=BASE)
    p.add_argument("--roster",type=Path,default=ROSTER)
    p.add_argument("--output",type=Path)
    p.add_argument("--binary",type=Path)
    a=p.parse_args()
    selected=a.panel or PROJECTS
    folders={name:DATA/SOURCE[name] for name in selected}
    if a.folder:
        ensure(len(selected)==1,"select one panel to override its directory")
        folders[selected[0]]=a.folder
    with TemporaryDirectory() as d:
        tmp=Path(d)
        binary=a.binary.resolve() if a.binary else tmp/"score"
        if not a.binary:
            subprocess.run(["c++","-O3","-std=c++17","-Wall","-Wextra",str(HERE/"insert_panel.cpp"),"-o",binary],
                           check=True)
        produce(binary,selected,folders,a.base,a.output or DATA/"positions/g10",tmp,not a.output,a.roster)
