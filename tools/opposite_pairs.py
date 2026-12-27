"""Joint quartet matrices, retaining the individual matched identities.

For the nominated edges one of A/B/C has exactly one study-matched tip.
Orient about that tip, undo the permutation, then compare fourth-tip masks.
The original branch orientation is fixed across all samples and loci.
"""
import argparse
from collections import Counter
from math import prod
from pathlib import Path
from tempfile import TemporaryDirectory
import sys

HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE.parent),str(HERE)]
from matched_arms import K,Z
from peer_loci import robust_alternative
from tibo.systematics import ensure,tsv,rows,DATA,check_file
from tibo.systematics.extent import _write
from tibo.systematics.flank import masks,away_from_a,destinations
from tibo.systematics.insertion import register
from tibo.systematics.inferred import numeric
from tibo.systematics.corroboration import FOLDER
from tibo.systematics.registrations import DIR
from tibo.systematics.compare import study
from tibo.systematics.panels import path,summary
from tibo.locus_science import content

SYMBOL=("ab","ac","bc","u")
KEYS=tuple(a+"_"+b for a in SYMBOL for b in SYMBOL)
LEVELS=("expanded","literal")


def definitions(old):
    data=[r for r in rows(old/"summary.tsv.gz") if r["direct"]=="1" and
          r["kew4"] and r["nuclear"] and r["kew4"]!=r["nuclear"]]
    return data


def group_projection(t,k,number):
    def inside(v):
        return sum(number.get(s,0) for s in t.descendants(v))
    a,b=t.children[k]
    sides=[inside(a),inside(b),inside(t.parent[k])^inside(k)]
    i=min(range(3),key=lambda j:sides[j].bit_count())
    ensure(sides[i].bit_count()==1,"nominated source lacks a single-tip side")
    order=[i]+[j for j in range(3) if j!=i]
    reverse=[order.index(j) for j in range(3)]
    names=["".join(sorted("abc"[reverse[n]] for n in pos)) for pos in [(0,1),(0,2),(1,2)]]
    layout=[SYMBOL.index(name) for name in names]+[3]
    return tuple(sides[j] for j in order),reverse,layout


def paired(first,second,mask,arms,reverse,layout):
    common=first[0]&second[0]&mask
    a,b,c=[side&common for side in arms]
    d=common&~(a|b|c)
    sizes=[(a,b,c)[j].bit_count() for j in reverse]+[d.bit_count()]
    cells=[0]*16
    if prod(sizes):
        for y in masks(b):
            for z in masks(c):
                left=destinations(first[1],y,z,d)
                right=destinations(second[1],y,z,d)
                for i in range(4):
                    for j in range(4):
                        cells[4*i+j]+=(left[layout[i]]&right[layout[j]]).bit_count()
    ensure(sum(cells)==prod(sizes),"incomplete matrix")
    return tuple(sizes),tuple(cells)


def marginal(cell):
    sizes,c=cell
    a=tuple(sum(c[i:i+4]) for i in (0,4,8,12))
    b=tuple(sum(c[j::4]) for j in range(4))
    return sizes+a,sizes+b


def sources(dest,raw,projection,extent):
    t=numeric()
    base=register(extent)[0]
    Ktree,Knames=study("kew4")
    Ztree,Znames=study("nuclear")
    matches={r["kew4"]:r["nuclear"] for r in base.values() if r["kew4"] and r["nuclear"]}
    number={k:1<<i for i,k in enumerate(sorted(matches))}
    kmap={Ktree.position[k]+1:n for k,n in number.items()}
    zmap={Ztree.position[matches[k]]+1:n for k,n in number.items()}
    reduced={r["kew4"]:r["nuclear"] for r in rows(projection/"pairs.tsv.gz")}
    ensure(all(matches[k]==x for k,x in reduced.items()),"changed literal register")
    masks_by={"expanded":sum(number.values()),"literal":sum(number[k] for k in reduced)}
    lines=[]
    cases={}
    for r in raw:
        k=r["node"]
        f=group_projection(t,k,number)
        cases[k]=f
        for i,j in enumerate(f[1]):
            for s in sorted(matches):
                if number[s]&f[0][j]:
                    lines.append(dict(node=k,side="abc"[i],kew4=s,nuclear=matches[s],
                         literal=int(s in reduced),kew_label=Knames[s]["scientific_name"],
                         nuclear_label=Znames[matches[s]]["scientific_name"],
                         kew_accession=Knames[s]["accession"],nuclear_accession=Znames[matches[s]]["accession"]))
    (dest/"arms.tsv").write_text(tsv(lines))
    return cases,masks_by,kmap,zmap


def checked(dir,nodes):
    allowed={r["node"] for r in rows(dir/"summary.tsv.gz") if r["direct"]=="1"}
    found={}
    for r in rows(dir/"cells.tsv.gz"):
        if r["node"] in nodes and r["node"] in allowed:
            found[r["node"]]=[tuple(map(int,u.split(","))) for u in r["ordered_counts"].split(";")]
    return found


def summarize(k,scope,panel,cells):
    columns=list(zip(*(marginal(c) for c in cells),strict=True))
    total=[sum(col) for col in zip(*(c[1] for c in cells),strict=True)]
    denominator=sum(total)
    same=sum(total[i] for i in (0,5,10))
    unres=sum(total[3::4])
    minimum=sum(sum(abs(x-y) for x,y in zip(a[4:],b[4:]))//2 for a,b in zip(*columns,strict=True))
    ensure(minimum<=denominator-same,"difference bound exceeds actual")
    result=dict(node=k,scope=scope,panel=panel,opportunities=denominator,same=same,
                different=denominator-unres-same,unresolved=unres,lower_bound=minimum,
                **dict(zip(KEYS,total,strict=True)))
    for prefix,vector in zip(("k","z"),columns):
        stats=summary(k,vector)
        result.update({prefix+"_"+x:stats[x] for x in ("decisive","q_ab","q_ac","q_bc","q_u","min_without_one",
                        "max_without_one","pooled_q_ab","quartets_ab","quartets_ac","quartets_bc")})
        result[prefix+"_vote"]=robust_alternative(vector)
        for j in (0,1):
            result[prefix+"_half"+str(j)]=robust_alternative(vector[j::2])
    result["opposed"]=int(bool(result["k_vote"] and result["z_vote"] and result["k_vote"]!=result["z_vote"]))
    return result


def run(dest,extent,expanded,projection):
    dest.mkdir(parents=True)
    raw=definitions(expanded)
    ensure(len(raw)==13,"different opposed set")
    cases,ids,kmap,zmap=sources(dest,raw,projection,extent)
    expect={"expanded":checked(expanded,cases),"literal":checked(projection/"matched",cases)}
    lineage={(k,s,p):[] for k in cases for s in LEVELS for p in ("main","raw_common","raw_full")}
    audit=[]
    files=[content(p,"locus\ttree") for p in (K,Z,path("z24raw")/"topologies.tsv.gz")]
    for i,((gene,t),(z,t2),(rawgene,original)) in enumerate(zip(*files,strict=True)):
        ensure(gene==z==rawgene,"locus order mismatch")
        if i%25==0:
            print(i,gene,flush=True)
        for k,side in cases.items():
            arms=side[0]
            a=away_from_a(t,kmap,arms)
            b=away_from_a(t2,zmap,arms)
            c=away_from_a(original,zmap,arms)
            ensure(b[0]&~c[0]==0,"original Z24 panel lacks a retained label")
            for s in LEVELS:
                q=ids[s]
                cut=paired(a,b,q,*side)
                before=paired(a,c,q&b[0],*side)
                full=paired(a,c,q,*side)
                ensure(cut[0]==before[0] and all(x==y for x,y in zip(marginal(cut)[0],marginal(before)[0]))
                       and all(n<=m for j,(n,m) in enumerate(zip(cut[1],before[1])) if j%4!=3)
                       and all(n<=m for n,m in zip(before[1],full[1])),"wrong contraction")
                u,v=marginal(cut)
                ensure(not u[7],"unresolved source quartet")
                if k in expect[s]:
                    ensure(u[:7]+v[4:]==expect[s][k][i],f"marginal mismatch {k} {s} {gene}")
                else:
                    ensure(sum(cut[1])==0,"missing direct comparison")
                for tag,g in (("main",cut),("raw_common",before),("raw_full",full)):
                    lineage[k,s,tag].append(g)
                    audit.append(dict(node=k,scope=s,panel=tag,locus=gene,
                         **dict(zip("abcd",g[0])),**dict(zip(KEYS,g[1]))))
    summary_table=[summarize(k,s,p,data) for (k,s,p),data in lineage.items()]
    ensure(all(len(v)==353 for v in lineage.values()) and
           sum(r["opposed"] for r in summary_table if r["scope"]=="expanded" and r["panel"]=="main")==13,
           "wrong result on common tips")
    _write(dest/"matrices.tsv.gz",tsv(audit))
    (dest/"summary.tsv").write_text(tsv(summary_table))
    print(Counter((r["scope"],r["panel"],r["opposed"]) for r in summary_table))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--extent",type=Path,default=DIR/"expanded/extent")
    p.add_argument("--expanded",type=Path,default=FOLDER/"matched")
    p.add_argument("--runs",type=Path,default=FOLDER/"runs")
    p.add_argument("--output",type=Path)
    p.add_argument("--verify",type=Path,default=FOLDER/"opposed")
    args=p.parse_args()
    with TemporaryDirectory() as tmp:
        out=args.output or Path(tmp)/"replay"
        run(out,args.extent,args.expanded,args.runs)
        if not args.output:
            hashes=lambda p:{x.name:check_file(x) for x in p.iterdir()}
            ensure(hashes(out)==hashes(args.verify),"recount changed")
            print("verified")
