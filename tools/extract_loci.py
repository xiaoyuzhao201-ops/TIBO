"""Publish name-free Kew 4.0 gene-tree topologies for offline comparison.

Source: Board of Trustees of the Royal Botanic Gardens, Kew. CC BY 4.0.
No sequence or alignment input. The original edge labels and lengths
are neither interpreted nor used for these unweighted calculations.
"""
import argparse
from collections import Counter
from gzip import GzipFile
from hashlib import sha256
from pathlib import Path
import re
import sys
from tempfile import TemporaryDirectory

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from tibo.systematics import DATA, rows, ensure, tsv, check_file

LOCI=DATA/"loci"
SPECIES="ff2cdf88a6f46da1f4155b36a4d9a96a838d415f9d609b8c8a284019f6e11b20"
TOPOLOGY=re.compile(rb"[(,]([^(),:;]+)(?=[),])")
TOKEN=re.compile(rb"[(),;]|(?<=[(,])[^(),:;]+|:[-+.0-9eE]+|(?<=\))[-+.0-9eE]+")
NUM=re.compile(rb"[0-9]+")
DECIMAL=re.compile(rb"\)([^:,);]*):")


def labels(species):
    ensure(check_file(species)==SPECIES,"wrong Kew species tree")
    full=TOPOLOGY.findall(species.read_bytes())
    reference={r["label"].encode():int(r["sample"][4:]) for r in rows(DATA/"kew4/kew4_samples.tsv.gz")}
    ensure(len(set(full))==len(full)==20485 and sorted(reference.values())==list(range(1,20476)),
           "invalid published tip universe")
    ensure(full[10:]==list(reference),"species tree order drift")
    out=sorted(full[:10])
    ensure(len(set(out)-reference.keys())==10,"wrong outgroup scope")
    return {**reference,**{key:i for i,key in enumerate(out,20476)}}


def topology(data, lookup):
    """Validate full Newick syntax before dropping edge annotations and numbering terminals."""
    s=data.strip()
    pieces=[]
    active=[]
    seen=set()
    position=0
    expect=True
    leaf=False
    after_edge=False
    for m in TOKEN.finditer(s):
        ensure(position==m.start(), "unparsed input bytes")
        position=m.end()
        t=m[0]
        if expect:
            if t==b"(":
                active.append(0)
                pieces.append(t)
                continue
            ensure(t in lookup and active, "unknown original label: "+repr(t[:120]))
            sid=lookup[t]
            ensure(sid not in seen, "duplicate gene label")
            seen.add(sid)
            pieces.append(str(sid).encode())
            leaf=True
            expect=False
            after_edge=False
        elif t==b",":
            ensure(active,"misplaced comma")
            active[-1]+=1
            pieces.append(t)
            expect=True
        elif t==b")":
            ensure(active,"unexpected closing parenthesis")
            commas=active.pop()
            ensure(commas==(1 if active else 2),"expected binary unrooted tree")
            pieces.append(t)
            leaf=False
            after_edge=False
        elif t==b";":
            ensure(not active and position==len(s),"misplaced terminator")
            pieces.append(t)
        elif t.startswith(b":"):
            ensure(not after_edge and float(t[1:])==float(t[1:]), "invalid branch length")
            after_edge=True
        else:
            ensure(not leaf and not after_edge and float(t)==float(t), "invalid internal annotation")
            leaf=True
    ensure(position==len(s) and pieces[-1]==b";" and not active,"incomplete tree")
    return b"".join(pieces), seen


def extract(folder,species,dest,limit=None):
    ids=(LOCI/"genes.txt").read_text().splitlines()
    ensure(len(set(ids))==len(ids)==353 and all(x.isdecimal() for x in ids),"locus list drift")
    lookup=labels(species)
    external=[dict(tip=i,label=s.decode()) for s,i in lookup.items() if i>20475]
    (dest/"outgroups.tsv").write_text(tsv(external),encoding="utf-8")
    frozen={r["locus"]:r["sha256"] for r in rows(LOCI/"manifest.tsv")} if (LOCI/"manifest.tsv").is_file() else {}
    results=[]
    with (dest/"topologies.tsv.gz").open("xb") as f,GzipFile(fileobj=f,filename="",mode="wb",compresslevel=6,mtime=0) as z:
        z.write(b"locus\ttree\n")
        for locus in ids[:limit]:
            data=(folder/(locus+".tree")).read_bytes()
            digest=sha256(data).hexdigest()
            ensure(not frozen or frozen[locus]==digest,"source mismatch "+locus)
            try:
                text,observed=topology(data,lookup)
            except Exception as e:
                raise ValueError("bad gene tree "+locus) from e
            z.write(locus.encode()+b"\t"+text+b"\n")
            annotations=Counter("blank" if not v else "integer" if NUM.fullmatch(v) else "decimal"
                                for v in DECIMAL.findall(data))
            ensure(sum(annotations.values())==len(observed)-3,"incomplete edge accounting")
            ingroup=sum(x<=20475 for x in observed)
            results.append(dict(locus=locus,file=locus+".tree",bytes=len(data),sha256=digest,
                           tips=len(observed),flowering=ingroup,external=len(observed)-ingroup,
                           integer=annotations["integer"],decimal=annotations["decimal"],blank=annotations["blank"]))
            if len(results)%25==0:
                print("checked",len(results),flush=True)
    (dest/"manifest.tsv").write_text(tsv(results),encoding="utf-8")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder",type=Path,help="353 public .tree files")
    p.add_argument("species",type=Path,help="treeoflife.4.0.tree")
    p.add_argument("--output",type=Path,help="new verification folder, otherwise compare frozen artifacts")
    p.add_argument("--limit",type=int,help="diagnostic subset, requires --output")
    a=p.parse_args()
    if a.limit is not None and (not a.output or not 1<=a.limit<=353):
        p.error("limit requires a new diagnostic folder, 1..353")
    with TemporaryDirectory() as tmp:
        dest=a.output or Path(tmp)
        if a.output:
            dest.mkdir()
        extract(a.folder,a.species,dest,a.limit)
        for name in ("topologies.tsv.gz","manifest.tsv","outgroups.tsv"):
            got=check_file(dest/name)
            if not a.output:
                ensure(got==check_file(LOCI/name),"locus extraction changed: "+name)
            print(name,got)
