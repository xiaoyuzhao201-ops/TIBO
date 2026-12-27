"""Hold the Kew/Z24 locus and all four identities constant for the focal edge."""
from argparse import ArgumentParser
from fractions import Fraction
from pathlib import Path
from tempfile import TemporaryDirectory
import sys

HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE),str(HERE.parent)]
from tibo.locus_science import content
from tibo.systematics import DATA,ensure,rows,tsv,check_file
from tibo.systematics.panels import PANELS
from tibo.systematics.flank import away_from_a,compare
from focal_quartets import BRANCH

TREATMENTS=("z24","z24raw","z24cut","z24retained")
LABELS=("ab","ac","bc","u")
NAMES=[k+"_"+z for k in LABELS for z in LABELS]


def registry(table):
    sides={r["kew4"]:r for r in rows(table) if r["kew4"]}
    links=list(rows(DATA/"paired-loci/materials.tsv"))
    k={int(r["k"]):1<<(int(r["pair"])-1) for r in links}
    z={int(r["z"]):1<<(int(r["pair"])-1) for r in links}
    marked=[0]*3
    for r in links:
        m=sides.get(r["kew"])
        if m:
            ensure(m["nuclear"]==r["nuclear"],"different source link")
            marked["ABC".index(m["flank"])]|=k[int(r["k"])]
    ensure(len(k)==len(z)==7401 and set(k.values())==set(z.values()) and
           [v.bit_count() for v in marked]==[1,7,8],"changed flank mapping")
    return k,z,tuple(marked)


def reduce(cells):
    votes=[r for r in cells if sum(r)]
    n=len(votes)
    total=list(map(sum,zip(*votes)))
    metrics={}
    for sample in ["k","z","change","same"]:
        for i,col in enumerate(LABELS):
            def value(row):
                first=sum(row[4*i:4*i+4])
                second=sum(row[i::4])
                return {"k":first,"z":second,"change":second-first,"same":row[5*i]}[sample]
            score=[Fraction(value(row),sum(row)) for row in votes]
            key=sample+"_"+col
            aggregate=sum(score)
            metrics[key]=format(float(aggregate/n),".12g")
            metrics[key+"_lower"]=format(float((aggregate-max(score))/(n-1)),".12g")
            metrics[key+"_upper"]=format(float((aggregate-min(score))/(n-1)),".12g")
    return dict(observed=n,opportunities=sum(total),**dict(zip(NAMES,total,strict=True)),**metrics)


def compute(table,out):
    k,z,flanks=registry(table)
    cards=[]
    matrix={name:[] for name in TREATMENTS}
    files=[content(DATA/"loci/topologies.tsv.gz","locus\ttree")]
    files.extend(content(DATA/PANELS[x][0]/"topologies.tsv.gz","locus\ttree") for x in TREATMENTS)
    for (locus,tree),*others in zip(*files,strict=True):
        first=away_from_a(tree,k,flanks)
        observation={}
        for study,(gene,other) in zip(TREATMENTS,others,strict=True):
            ensure(gene==locus,"wrong locus order")
            second=away_from_a(other,z,flanks)
            sides,cell=compare(first,second,flanks)
            ensure(not sum(cell[12:]),"missing resolution in Kew")
            cards.append(dict(panel=study,locus=locus,**dict(zip("abcd",sides,strict=True)),
                              **dict(zip(NAMES,cell,strict=True))))
            matrix[study].append(cell)
            observation[study]=first[0]&second[0],cell
        for small,large in (("z24","z24retained"),("z24cut","z24raw")):
            same,a=observation[small]
            origin,b=observation[large]
            ensure(same==origin and all(a[i]<=b[i] if i%4!=3 else a[i]>=b[i] for i in range(16))
                   and all(sum(a[i:i+4])==sum(b[i:i+4]) for i in range(0,16,4)),"contraction broke shared quartet")
        for narrow,wide in (("z24","z24cut"),("z24retained","z24raw")):
            same,a=observation[narrow]
            origin,b=observation[wide]
            ensure(not same&~origin and all(x<=y for x,y in zip(a,b,strict=True)),"pruning changed quartet")
        if len(cards)%200==0:
            print("paired",len(cards)//4,flush=True)
    ensure(len(cards)==353*4,"incomplete matched flanks")
    totals=[dict(panel=key,node=BRANCH,**reduce(v)) for key,v in matrix.items()]
    (out/"paired.tsv").write_text(tsv(cards))
    (out/"pairs-summary.tsv").write_text(tsv(totals))
    for r in totals:
        print(*(r[k] for k in ("panel","observed","opportunities","k_ab","k_ac","k_bc","z_ab","z_ac","z_bc","z_u")),flush=True)


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    p.add_argument("--source",type=Path,default=DATA/"diagnoses/stratiotes")
    p.add_argument("--write",action="store_true")
    a=p.parse_args()
    with TemporaryDirectory() as d:
        out=a.source if a.write else Path(d)
        compute(a.source/"sides.tsv",out)
        if not a.write:
            for f in out.iterdir():
                ensure(check_file(f)==check_file(a.source/f.name),"changed "+f.name)
            print("verified")
