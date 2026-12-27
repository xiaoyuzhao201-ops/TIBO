"""Regenerate the G14 reference, evidence manifest and IDs from the completed dense fits."""
from argparse import ArgumentParser
import sys
from pathlib import Path
from tempfile import TemporaryDirectory
HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE.parent),str(HERE)]
from extend_roster import stores
from tibo.locus_science import content
from tibo.subset_science import manifest
from tibo.systematics import rows,tsv,check_file,dump,ensure,DATA
from tibo.systematics.observed import selected,screen,hierarchy,SIZE,DIR


def input_files(src,dest):
    index=selected(src)
    def records():
        for (k,tree),r in zip(content(src/"full-external.tsv.gz","locus\ttree"),rows(src/"manifest.tsv"),strict=True):
            rec=manifest(k,tree,SIZE)
            ensure(rec["locus"]==r["locus"] and rec["flowering"]==int(r["internal"]) and rec["external"]==int(r["external"]),
                   "different subset coverage")
            yield rec
    (dest/"manifest.tsv").write_text(tsv(records()))
    other=list(rows(DATA/"loci/outgroups.tsv"))
    ensure(len(other)==10,"external samples changed")
    (dest/"outgroups.tsv").write_text(tsv(dict(tip=SIZE+i,label=r["label"]) for i,r in enumerate(other,1)))
    stores(dest/"samples.tsv.gz",(dict(sample=s,ordinal=v) for s,v in index.items()))
    aliases={r["sample"]:r["id"] for r in rows(DATA/"reference/registry4.tsv.gz")}
    stores(dest/"register.tsv.gz",(dict(sample=aliases[s],source=s) for s in index))


def solve(src,dest):
    tree,nodes,results,summary=screen(src)
    stores(dest/"hierarchy.tsv.gz",hierarchy(tree,nodes))
    stores(dest/"decisions.tsv.gz",results)
    (dest/"summary.json").write_text(dump(summary))
    print(summary,flush=True)


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    p.add_argument("--archive",type=Path,default=DIR)
    p.add_argument("--inputs-only",action="store_true")
    p.add_argument("--output",type=Path)
    a=p.parse_args()
    with TemporaryDirectory() as td:
        base=a.output or Path(td)/"classification"
        base.mkdir()
        input_files(a.archive,base)
        if not a.inputs_only:
            solve(a.archive,base)
        if not a.output:
            ensure(all(check_file(a.archive/"classification"/f.name)==check_file(f) for f in base.iterdir()),
                   "classifier file mismatch")
            print("verified")
