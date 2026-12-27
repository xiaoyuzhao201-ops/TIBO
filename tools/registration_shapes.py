"""Matched fourth-terminal analysis for three registered counterexamples."""
import argparse
from collections import Counter
from fractions import Fraction
from pathlib import Path
from tempfile import TemporaryDirectory
import sys
HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE.parent),str(HERE)]
from registration_moves import witnesses,resolution
from tibo.systematics import DATA,GEN,rows,ensure,tsv,check_file
from tibo.systematics.extent import _write
from tibo.systematics.insertion import register
from tibo.systematics.compare import study
from tibo.systematics.flank import away_from_a,destinations
from tibo.systematics.tree import Index
from tibo.systematics.panels import path
from tibo.locus_science import content

LABELS=("xy","xz","yz","u")
NAMES=[k+"_"+z for k in LABELS for z in LABELS]


def matrices(first,second,focal,background):
    a,b,c=focal
    common=first[0]&second[0]
    if not all(common&x for x in focal):
        return None
    d=common&background
    ensure(not d&(a|b|c),"focal in background")
    v=destinations(first[1],b,c,d)
    w=destinations(second[1],b,c,d)
    result=[(i&j).bit_count() for i in v for j in w]
    ensure(sum(result)==d.bit_count() and not sum(result[12:]),"mismatched fourth tip or non-binary Kew")
    return result


def summarize(data):
    seen=[x for x in data if x is not None]
    available=[x for x in seen if sum(x)]
    score=[sum(column) for column in zip(*available,strict=True)]
    ensure(len(score)==16,"unobserved case")
    n=len(available)
    results=dict(seen=len(seen),observed=n,opportunities=sum(score),
                 same=sum(score[i] for i in (0,5,10)),
                 conflict=sum(score[i] for i in (1,2,4,6,8,9)),
                 unresolved=sum(score[i] for i in (3,7,11)))
    for name,keys in (("kew4",(slice(i*4,(i+1)*4) for i in range(4))),
                      ("nuclear",(slice(i,None,4) for i in range(4)))):
        keys=list(keys)
        for i,key in enumerate(keys):
            metrics=[Fraction(sum(row[key]),sum(row)) for row in available]
            results[name+"_"+LABELS[i]]=format(float(sum(metrics)/n),".10f")
            results[name+"_"+LABELS[i]+"_count"]=sum(score[key])
        delta=[Fraction(sum(row[keys[0]])-sum(row[keys[1]]),sum(row)) for row in available]
        total=sum(delta)
        results.update({name+"_positive":sum(d>0 for d in delta),name+"_negative":sum(d<0 for d in delta),
                        name+"_min":format(float((total-max(delta))/(n-1)),".10f"),
                        name+"_max":format(float((total-min(delta))/(n-1)),".10f")})
    return results


def observed(k,z,triples,bits,masks,dest):
    files=[content(p/"topologies.tsv.gz","locus\ttree") for p in (DATA/"loci",path("z24"))]
    hist={(k,p):[] for k in triples for p in masks[k]}
    table=[]
    for (g,s),(h,t) in zip(*files,strict=True):
        ensure(g==h,"locus alignment mismatch")
        for code in triples:
            f=bits[code]
            left=away_from_a(s,k,f)
            right=away_from_a(t,z,f)
            for panel,background in masks[code].items():
                result=matrices(left,right,f,background)
                hist[code,panel].append(result)
                table.append(dict(id=code,panel=panel,locus=g,seen=int(result is not None),
                             **dict(zip(NAMES,result if result is not None else [""]*16,strict=True))))
    ensure(len(table)==len(hist)*353,"incomplete definitions")
    _write(dest/"cells.tsv.gz",tsv(table))
    (dest/"opportunities.tsv").write_text(tsv(dict(id=k,panel=p,n_background=masks[k][p].bit_count(),
                                            **summarize(v)) for (k,p),v in hist.items()))


def run(extent,base,dest):
    dest.mkdir(parents=True)
    triples=witnesses()
    units,records=register(extent)
    original,_=register()
    by={r["nuclear"]:r for r in units.values() if r["nuclear"]}
    old={r["nuclear"]:r for r in original.values() if r["nuclear"]}
    old_tree=Index(rows(DATA/"extensions/g10/hierarchy.tsv.gz"))
    raw=Index(rows(DATA/"inference/scores/candidate.tsv.gz"))
    first=Index(rows(DATA/"inference/hierarchy.tsv.gz"))
    selected=Index(rows(base/"hierarchy.tsv.gz"))
    K,left=study("kew4")
    Z,right=study("nuclear")
    common=sorted(k for k in by if by[k]["kew4"])
    number={s:1<<i for i,s in enumerate(common)}
    k={K.position[by[s]["kew4"]]+1:number[s] for s in common}
    z={Z.position[s]+1:number[s] for s in common}
    ensure(len(k)==len(z)==8123,"different matched scope")
    def key(s):
        return by[s]["kew4"]
    def shape(t,group):
        return resolution(*(t.path(t.leaf[x]) for x in group))
    bits,masks={},{}
    summaries=[]
    links=[]
    for code,triple in triples.items():
        counterparts=[key(s) for s in triple]
        x,y,w=triple
        bits[code]=tuple(number[s] for s in triple)
        others=set(common)-set(triple)
        families={right[s]["family"] for s in triple}|{left[s]["family"] for s in counterparts}
        ensure(len(families)==1,"inconsistent reference labels")
        family,=families
        low=set(Z.descendants(Z.mrca(triple)))
        low2=set(K.descendants(K.mrca(counterparts)))
        masks[code]={"all":sum(number[s] for s in others),
                     "outside_family":sum(number[s] for s in others if right[s]["family"] and
                         left[key(s)]["family"] and right[s]["family"]!=family and left[key(s)]["family"]!=family),
                     "outside_mrca":sum(number[s] for s in others if s not in low and key(s) not in low2)}
        oldtips=[old[s]["sample"] for s in triple]
        recs=[next(v for v in by[s]["materials"].split(",")
                  if records[v]["genealogy"]=="gen.kew4") for s in triple]
        ids={t for u in old_tree.descendants(code) for t in original[u]["materials"].split(",")}
        broken={records[t]["unit"] for t in ids if not set(units[records[t]["unit"]]["materials"].split(","))<=ids}
        summaries.append(dict(id=code,x=x,y=y,z=w,family=family,old_units=old_tree.n(code),
                         old_occurrences=len(ids),split_units=len(broken),
                         split=",".join(sorted(broken)),g12=shape(old_tree,oldtips),
                         kew4=shape(K,counterparts),nuclear=shape(Z,triple),numeric=shape(raw,counterparts),
                         g10=shape(first,recs),expanded=shape(selected,recs)))
        for label,s in zip("xyz",triple):
            a=key(s)
            links.append(dict(id=code,role=label,nuclear=s,kew4=a,kew_name=left[a]["scientific_name"],
                        z24_name=right[s]["scientific_name"],kew_id=left[a]["accession"],
                        z24_id=right[s]["accession"],old_unit=old[s]["sample"],new_unit=by[s]["sample"]))
    (dest/"shapes.tsv").write_text(tsv(summaries))
    (dest/"labels.tsv").write_text(tsv(links))
    print(summaries,flush=True)
    observed(k,z,triples,bits,masks,dest)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--extent",type=Path,default=DATA/"registrations/expanded/extent")
    p.add_argument("--base",type=Path,default=DATA/"registrations/expanded/base")
    p.add_argument("--output",type=Path)
    p.add_argument("--verify",type=Path,default=DATA/"registrations/shapes")
    args=p.parse_args()
    with TemporaryDirectory() as d:
        dest=args.output or Path(d)/"compare"
        run(args.extent,args.base,dest)
        if not args.output:
            key=lambda p:{f.name:check_file(f) for f in p.iterdir()}
            ensure(key(dest)==key(args.verify),"changed witness diagnosis")
            print("verified")
