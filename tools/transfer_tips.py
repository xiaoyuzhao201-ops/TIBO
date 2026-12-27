"""Cross-locus agreement for linked tips and an explicitly non-identifying name contrast."""
import argparse
from collections import defaultdict,Counter
from hashlib import sha256
from itertools import groupby
from math import comb,fsum
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from tibo.systematics import DATA,rows,ensure,tsv,dump,check_file
from tibo.systematics.names import Names
from tibo.systematics.reference import Reference
from tibo.systematics.compare import study
from tibo.systematics.paired import DIR,PRIMARY,PANELS,path
from tibo.locus_science import content

TITLE=("same","conflict","unresolved")
METHODS=("z24","z24raw","z24cut","z24retained")
SELECT={"k4-s06575","k4-s06577","k4-s06578","k4-s06299","k4-s06300"}


def roster():
    tables=["kew4","nuclear"]
    names=Names(Reference(),expanded=True)
    cross={(r["genealogy"],r["sample"]):r for r in rows(DATA/"extent/roster.tsv.gz")}
    by=defaultdict(lambda:defaultdict(list))
    labels={}
    for source in tables:
        t,meta=study(source)
        label={}
        for i,s in enumerate(t.tips,1):
            ident=cross["gen."+source,s]
            r=meta[s]
            a=names.classify(r)["accepted_id"]
            label[s]=dict(sample=s,entry=i,unit=ident["unit"],record=ident["record"],
                         name=r["scientific_name"],accepted=a)
            if a:
                by[a][source].append(s)
        labels[source]=label
    def pair(k,z):
        x=labels["kew4"][k]
        y=labels["nuclear"][z]
        return dict(kew=k,nuclear=z,k=x["entry"],z=y["entry"],k_record=x["record"],z_record=y["record"],
                    k_unit=x["unit"],z_unit=y["unit"],k_name=x["name"],z_name=y["name"],
                    k_accepted=x["accepted"],z_accepted=y["accepted"])
    control=[]
    for r in rows(DIR/"materials.tsv"):
        c=pair(r["kew"],r["nuclear"])
        ensure(int(r["k"])==c["k"] and int(r["z"])==c["z"] and c["k_unit"]==c["z_unit"],
               "different direct pairing")
        control.append(c)
    new=[]
    multi=[]
    for code,groups in sorted(by.items(),key=lambda item:int(item[0])):
        if len(groups)!=2:
            continue
        a,b=[groups[k] for k in tables]
        if {labels["kew4"][s]["unit"] for s in a}&{labels["nuclear"][s]["unit"] for s in b}:
            continue
        if len(a)==len(b)==1:
            new.append(pair(a[0],b[0]))
        else:
            multi.append(dict(accepted=code,kew4=",".join(a),nuclear=",".join(b)))
    blocked={r[k] for r in new for k in ("k_unit","z_unit")}
    removed=[r for r in control if r["k_unit"] in blocked]
    reduced=[r for r in control if r["k_unit"] not in blocked]
    ensure((len(control),len(new),len(multi),len(removed))==(7401,1716,3,9),"changed contrast roster")
    def number(entries):
        return [dict(pair=i,kind="control" if r["k_unit"]==r["z_unit"] else "name_only",**r)
                for i,r in enumerate(entries,1)]
    return number(control),number(reduced+new),removed,multi


def check_binary(exe):
    subprocess.run(["c++","-Wall","-Wextra","-O3","-std=c++17",HERE/"paired_tips.cpp","-o",exe],check=True)


def emit_inputs(panel,people,source):
    with source.open("w",encoding="ascii") as f:
        print(20485,9524,sum(x["kind"]=="control" for x in people),len(people),file=f)
        for r in people:
            print(r["k"],r["z"],file=f)
        for (k,s),(z,t) in zip(*[content(p/"topologies.tsv.gz","locus\ttree") for p in
                               (PRIMARY,path(panel))],strict=True):
            ensure(k==z,"misaligned paired observations")
            print(k,s,t,file=f)


def summarize(counts):
    same,diff,stars,mean,cond,n,active=counts
    total=same+diff+stars
    def ratio(a,b):
        return f"{a/b:.10f}" if b else ""
    return dict(loci=n,informative=active,opportunities=total,same=same,conflict=diff,unresolved=stars,
                pooled=ratio(same,total),star_rate=ratio(stars,total),resolved=ratio(same,same+diff),
                mean=ratio(mean,n),mean_resolved=ratio(cond,active))


def counts(raw,panel,people,full):
    by={r["pair"]:r for r in people}
    selected={i for i,r in by.items() if r["kew"] in SELECT}
    logged={i:[0]*7 for i in by}
    groups={k:[0]*7 for k in {r["kind"] for r in people}}
    checks=[]
    details=[]
    reference=DIR/PANELS[panel]/"loci.tsv"
    def parsed():
        with raw.open("r",encoding="ascii") as f:
            for line in f:
                gene,*nums=line.rstrip().split("\t")
                yield gene,tuple(map(int,nums))
    for (name,entries),prior in zip(groupby(parsed(),key=lambda p:p[0]),rows(reference),strict=True):
        ensure(name==prior["locus"],"incorrect locus order")
        cell={}
        n=0
        integrated=[0,0,0]
        empty=False
        for _,(i,m,a,b,c) in entries:
            if i==0:
                ensure(not cell and not empty and (m,a,b,c)==(0,0,0,0),"invalid empty-locus marker")
                empty=True
                continue
            ensure(not empty and i in by and i not in cell and min(m,a,b,c)>=0 and a+b+c==comb(m,3),"quartet total")
            cell[i]=(m,a,b,c)
            if by[i]["kind"]=="control":
                n+=1
                integrated[0]+=a
                integrated[1]+=b
                integrated[2]+=c
        ensure(all(m==n-(by[i]["kind"]=="control") for i,(m,a,b,c) in cell.items())
            and sum(integrated)==4*comb(n,4) and all(x%4==0 for x in integrated),"conditional census mismatch")
        if full:
            ensure(int(prior["tips"])==n and all(int(prior[k])*4==v for k,v in zip(TITLE,integrated)),
                   "terminal sums differ from global census")
        digest=sha256()
        for i in sorted(cell):
            m,a,b,c=cell[i]
            digest.update(f"{i} {m} {a} {b} {c}\n".encode())
            t=a+b+c
            for part in (logged[i],groups[by[i]["kind"]]):
                part[0]+=a
                part[1]+=b
                part[2]+=c
                if t:
                    part[3]+=a/t
                    part[5]+=1
                if a+b:
                    part[4]+=a/(a+b)
                    part[6]+=1
        for i in sorted(selected):
            vals=cell.get(i,("","","",""))
            details.append(dict(locus=name,pair=i,kew=by[i]["kew"],nuclear=by[i]["nuclear"],both=int(i in cell),
                                references=vals[0],same=vals[1],conflict=vals[2],unresolved=vals[3]))
        checks.append(dict(locus=name,controls=n,queries=len(cell)-n,agreement=integrated[0]//4,
                    conflict=integrated[1]//4,unresolved=integrated[2]//4,digest=digest.hexdigest()))
    ensure(len(checks)==353,"incomplete matched panel")
    stats=[dict(pair=i,**summarize(v)) for i,v in logged.items()]
    return stats,checks,details,{k:summarize(groups[k]) for k in sorted(groups)}


def run(panel,people,full,tmp,exe,dest):
    source=tmp/"source"
    emit_inputs(panel,people,source)
    raw=tmp/"scores"
    print(panel,len(people),"scanning",flush=True)
    with source.open("rb") as f,raw.open("wb") as out:
        subprocess.run([exe],stdin=f,stdout=out,check=True)
    print(panel,len(people),"summing",flush=True)
    stats,checks,detail,report=counts(raw,panel,people,full)
    folder=dest/("controls" if full else "contrast")/panel
    folder.mkdir(parents=True)
    for key,table in (("observations",stats),("markers",checks),("selected",detail)):
        (folder/(key+".tsv")).write_text(tsv(table))
    meta=dict(panel=panel,input=check_file(source),left=check_file(PRIMARY/"topologies.tsv.gz"),
              right=check_file(path(panel)/"topologies.tsv.gz"),counts=report)
    (folder/"summary.json").write_text(dump(meta))
    print(panel,report,flush=True)


def make(exe,tmp,out,panels=METHODS):
    full,contrast,removed,multi=roster()
    out.mkdir(exist_ok=True,parents=True)
    for k,table in (("controls",full),("contrast",contrast),("removed",removed),("nonunique",multi)):
        (out/(k+".tsv")).write_text(tsv(table))
    for p in panels:
        run(p,full,True,tmp,exe,out)
        run(p,contrast,False,tmp,exe,out)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path)
    p.add_argument("--verify",type=Path,default=DATA/"transfer")
    p.add_argument("--panel",action="append",choices=METHODS)
    a=p.parse_args()
    with TemporaryDirectory() as d:
        tmp=Path(d)
        exe=tmp/"count"
        check_binary(exe)
        dest=a.output or tmp/"results"
        make(exe,tmp,dest,a.panel or METHODS)
        if not a.output:
            for f in sorted(dest.rglob("*")):
                if f.is_file():
                    ensure(check_file(f)==check_file(a.verify/f.relative_to(dest)),"different "+str(f))
            print("verified")
