"""G58. Count all visible four-leaf distance comparisons before and after reference removal."""
import argparse
import gzip
import json
import re
import subprocess
import sys
from collections import Counter,defaultdict
from hashlib import sha256
from math import prod
from pathlib import Path
from tempfile import TemporaryDirectory

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[2]
STUDY=ROOT/"study"
sys.path.insert(0,str(ROOT))
from tibo.early_decisions import source
from tibo.published_panels import numerical
from tibo.systematics import ensure,rows
from tibo.kew3 import release_rows

OLD=STUDY/"g27/g23/inputs"
K3=STUDY/"kew3_pair"
PANELS={"nuclear":("z24-loci","z24-raw","z24-contracted","z24-retained"),
        "chen":("chen-loci","chen-contracted"),"onekp":("onekp-loci","onekp-uncontracted")}
LIMIT={"nuclear":9524,"chen":95,"onekp":1178}
QUESTIONS=(("00092","I",43,(56,55)),("00114","I",55,(47,44,46,45)),("00124","O",55,(47,44,46,45)))
KEYS="anchor node panel unit question position locus role present n1 n2 n3 n4 A B C U m1 m2 m3 m4 a b c u".split()
NAMES={"ledger":None,"kew3":"scope","common":"alternate"}


def bridge():
    audit={(r["release"],r["row"]):r for r in rows(K3/"audit.tsv.gz")}
    ensure(len(audit)==31194,"incomplete Kew crosswalk")
    selected={}
    for (k,i),r in audit.items():
        if k!="3" or r["status"]!="single":continue
        other=audit["4",r["peer_rows"]]
        ensure(r["identifier"]==other["identifier"] and other["peer_rows"]==i and
          all(x["terminal"]=="unique" and x["type"]=="Read" and x["repository"]=="INSDC" and x["reused"]=="0" and
              x["status"]=="single" for x in (r,other)) and other["left"]==r["left"],"non-unique occurrence")
        selected[int(r["left"])]=int(i)
    ensure(len(selected)==len(set(selected.values()))==7239 and selected[55]==7723 and
        audit["3","7723"]["identifier"]=="SRR18139167","K3 t does not match")
    e,=[r for (k,i),r in audit.items() if k=="3" and "ERR4180097" in r["identifier"].split("_")]
    ensure(e["identifier"]=="ERR4180097" and e["row"]=="10693" and e["type"]=="Read" and e["terminal"]=="unique"
           and e["status"]=="absent" and not e["left"],"ambiguous e")
    return selected,int(e["row"])


def original():
    parent={}
    children=defaultdict(list)
    code={}
    for r in rows(source(OLD,"scaffold.tsv.gz")):
        k=r["node"]
        parent[k]=r["parent"]
        children[r["parent"]].append(k)
        if r["sample"]:code[k]=int(r["left"])
    ensure(len(code)==len(set(code.values()))==20475,"incomplete G10 tree")
    units={}
    for r in rows(source(STUDY/"g28/results","units.tsv.gz")):
        for m in r["records"].split(","):
            ensure(m not in units,"two G28 units")
            units[m]=r["unit"]
    records={(r["study"],int(r["tip"])):r["record"] for r in rows(STUDY/"voucher2/incidence.tsv.gz")}
    at={k:units[m] for k,m in records.items()}
    catalog={r[0]:r[10] for r in json.loads(gzip.decompress((ROOT/"site/data/catalog.json.gz").read_bytes()))["rows"]}
    ensure(catalog[records["nuclear",9252]]=="ERR4180097" and
           {catalog[records[s,v]] for s,v in [("kew4",55),("chen",48),("nuclear",9253)]}=={"SRR18139167"},"incorrect run")
    links=defaultdict(dict)
    for r in rows(source(OLD,"matching.tsv.gz")):
        l=int(r["left"]);z=int(r["right"]);s=r["peer"]
        if r["policy"]=="same_unit":
            ensure(at["kew4",l]==at[s,z],"mismatched units")
            links[s][l]=z
        elif r["policy"]=="literal_runs" and s=="nuclear":links["literal"][l]=z
    ensure(len(links["literal"])==7273 and links["literal"].items()<=links["nuclear"].items(),"wrong overlap")
    def group(k):
        if k in code:return {code[k]}
        a,b=children[k]
        return group(a)|group(b)
    out={}
    for suffix,q,t,samples in QUESTIONS:
        n="i10-n"+suffix
        left,right=children[n]
        sister,=(c for c in children[parent[n]] if c!=n)
        arms={i:role for node,role in zip((left,right,sister),"LRC",strict=True) for i in group(node)}
        fields=defaultdict(list)
        for sample in samples:
            u=at["chen",sample]
            for (s,v),entry in at.items():
                if u==entry:
                    ensure(s in PANELS and v not in links[s].values(),"e and reference pool overlap")
                    fields[s].append((u,v))
        if t==55:fields["nuclear"].append((at["nuclear",9252],9252))
        out[n]=(arms,q,t,at["kew4",t],fields)
    return out,links


def mask(count,arms,q,t,e,bindings):
    table=bytearray(b"0"*count)
    names={"O":{"L":2,"R":2,"C":3,"D":4},"I":{"L":1,"R":2,"C":4,"D":0}}[q]
    for k,z in bindings.items():
        ensure(1<=z<=count and table[z-1]==48 and z!=e,"non-disjoint groups")
        table[z-1]=48+names[arms.get(k,"D")]
    table[e-1]=49 if q=="O" else 51
    a=bindings.get(t,0)
    return (arms.get(t,"D") if a else "-"),a,bytes(table)


def compile_worker(exe):
    subprocess.run(["c++","-std=c++17","-O3","-Wall","-Wextra","-pedantic",str(HERE/"distance.cpp"),"-o",str(exe)],check=True)


def execute(exe,iterator):
    with TemporaryDirectory() as temp,(Path(temp)/"batch").open("w+b") as f:
        todo=[]
        for count,tree,jobs in iterator:
            f.write(str(count).encode()+b" "+tree+b" "+str(len(jobs)).encode()+b"\n")
            for info,anchor,bands in jobs:
                f.write(str(anchor).encode()+b" "+bands+b"\n")
                todo.append(info)
        f.seek(0)
        reply=subprocess.run([str(exe)],stdin=f,check=True,stdout=subprocess.PIPE).stdout.splitlines()
    for (name,key),data in zip(todo,reply,strict=True):
        counts=tuple(map(int,data.split()))
        ensure(len(counts)==17 and min(counts)>=0 and counts[0]<=1 and
            all(prod(counts[j:j+4])==sum(counts[j+4:j+8]) for j in (1,9)) and
            all(a>=b for a,b in zip(counts[1:9],counts[9:],strict=True)),"bad enumeration")
        yield name,key+counts


def pair_masks(raw,pairs,limit):
    keys={int(v) for v in re.findall(rb"[0-9]+",raw)}
    return bytes(255 if pairs.get(z) in keys else 0 for z in range(1,limit+1))


def limit_to(job,allowed):
    info,anchor,raw=job
    n=len(raw)
    clipped=(int.from_bytes(raw,"little") & int.from_bytes(allowed,"little")).to_bytes(n,"little")
    return info,(anchor if anchor and allowed[anchor-1] else 0),clipped.replace(b"\x00",b"0")


def panel_job(panel,source,pos,gene,option,jobs,common):
    for n,(zones,q,t,a,focus) in jobs.items():
        for u,e in focus[source]:
            role,v,sides=option[n,u]
            yield (("common" if common else "ledger",common+(a,n,panel,u,q,pos,gene,role)),v,sides)


def primary(jobs,links,s,trees):
    size=LIMIT[s]
    masks={(n,u):mask(size,r,q,t,e,links[s]) for n,(r,q,t,a,d) in jobs.items() for u,e in d[s]}
    old=PANELS[s][0]
    lookup={p:list(numerical(trees,p)) for p in PANELS[s]}
    for i,(gene,raw) in enumerate(lookup[old]):
        line=list(panel_job(old,s,i,gene,masks,jobs,()))
        for panel in PANELS[s][1:]:
            test,tree=lookup[panel][i]
            ensure(test==gene,"nonidentical locus")
            joint=set(re.findall(rb"[0-9]+",raw))&set(re.findall(rb"[0-9]+",tree))
            allowed=bytearray(size)
            for item in joint:allowed[int(item)-1]=255
            line.extend(limit_to(job,allowed) for job in panel_job(old,s,i,gene,masks,jobs,(panel,)))
            alt=list(panel_job(panel,s,i,gene,masks,jobs,()))
            alt.extend(limit_to(job,allowed) for job in panel_job(panel,s,i,gene,masks,jobs,(panel,)))
            yield size,tree,alt
        yield size,raw,line


def kew(jobs,links,trees):
    k3,e3=bridge()
    z24=links["literal"]
    common=k3.keys()&z24.keys()
    cross={k3[k]:z24[k] for k in common}
    cross[e3]=9252
    ensure(len(cross)==len(set(cross.values()))==len(common)+1 and cross[k3[55]]==9253,"Kew pairs overlap")
    rev={z:k for k,z in cross.items()}
    current=list(numerical(trees,"z24-loci"))
    for ordinal,gene,raw in release_rows(STUDY/"kew3/numeric"):
        pair=None
        if ordinal:
            test,pair=current[ordinal-1]
            ensure(gene==test,"different Kew order")
            allow=[pair_masks(pair,cross,10710),pair_masks(raw,rev,9524)]
        for j,(panel,visible,size,e,tree) in enumerate([("kew3",k3,10710,e3,raw),("z24-loci",z24,9524,9252,pair)]):
            if tree is None:continue
            rows_to_do=[]
            for n,(r,q,t,a,d) in jobs.items():
                if t!=55:continue
                (u,i),=d["nuclear"]
                ensure(i==9252,"non-matching e")
                for scope in (["full"] if not j else [])+(["runs","paired"] if ordinal else []):
                    role,x,m=mask(size,r,q,t,e,visible if scope=="full" else {k:visible[k] for k in common})
                    job=(("kew3",(scope,a,n,panel,u,q,ordinal-1,gene,role)),x,m)
                    rows_to_do.append(limit_to(job,allow[j]) if scope=="paired" else job)
            yield size,tree,rows_to_do


def compare(got,folder):
    for name,ex in NAMES.items():
        header=([ex] if ex else [])+KEYS
        keyed={tuple(map(str,r[:-18])):tuple(map(str,r[-18:])) for r in got[name]}
        ensure(len(keyed)==len(got[name]),"nonunique independent input")
        for r in rows(folder/(name+".tsv.gz")):
            ensure(list(r)==header,"different numerical fields")
            data=tuple(r.values())
            orig=keyed.pop(data[:-18])
            ensure(data[-18:]==orig,("different counts",name,data,orig))
        ensure(not keyed,"missing cohort "+name)
        print("verified",name,len(got[name]))


def run(trees):
    jobs,links=original()
    got=defaultdict(list)
    with TemporaryDirectory() as tmp:
        exe=Path(tmp)/"distances"
        compile_worker(exe)
        for kind in (*PANELS,"kew3"):
            tasks=kew(jobs,links,trees) if kind=="kew3" else primary(jobs,links,kind,trees)
            for name,row in execute(exe,tasks):got[name].append(row)
            print(kind,{k:len(t) for k,t in got.items()},flush=True)
    return got


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--trees",type=Path)
    cli.add_argument("--output",type=Path)
    cli.add_argument("--from-dir",type=Path)
    cli.add_argument("--counts",type=Path,default=HERE.parent/"counts")
    args=cli.parse_args()
    ensure(bool(args.trees)!=bool(args.from_dir),"choose fresh calculation or read-back")
    got=run(args.trees) if args.trees else {k:[tuple(r.values()) for r in rows(args.from_dir/(k+".tsv.gz"))] for k in NAMES}
    if args.output:
        args.output.mkdir(parents=True,exist_ok=False)
        for k,f in NAMES.items():
            head=([f] if f else [])+KEYS
            data=("\t".join(head)+"\n"+"".join("\t".join(map(str,item))+"\n" for item in got[k])).encode()
            (args.output/(k+".tsv.gz")).write_bytes(gzip.compress(data,mtime=0))
            print(k,sha256(data).hexdigest())
    else:compare(got,args.counts)
