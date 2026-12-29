"""G41. Repeat the predeclared G40 questions on five alternate panel treatments."""
import argparse
from pathlib import Path
from hashlib import sha256

from .benchmark import deliver
from .boundary_input import FOCUS, G39, HOME as PRIOR, QUESTIONS, SOURCES, STUDY, Design
from .boundary_counts import CELL,COUNTS as ORIGINAL,build_tape,walk
from .early_decisions import source
from .systematics import dump,ensure,rows

HOME=STUDY/"g41"
COUNTS=HOME/"counts"
VERSION="g20261227.41"
REPLACE={"z24-retained":"z24-loci", "z24-contracted":"z24-loci", "z24-raw":"z24-loci",
         "onekp-uncontracted":"onekp-loci","chen-contracted":"chen-loci"}
TOTAL=96116958*3+17548820+4395870


class Alternate(Design):
    panel_map={k:SOURCES[v] for k,v in REPLACE.items()}
    version=VERSION

    def summary(self):
        return {**super().summary(),"version":self.version,"replacements":REPLACE}


def build(trees,directory):
    ref={(r["panel"],r["question"]):r for r in rows(source(G39,"all.tsv"))
         if r["panel"] in REPLACE and r["question"] in QUESTIONS}
    ensure(len(ref)==8,"wrong G39 control set")
    return build_tape(trees,directory,Alternate(),ref,TOTAL)


def verify(directory,out=None):
    d=Alternate()
    reference={(r["panel"],int(r["position"])):r["locus"] for r in rows(source(ORIGINAL,"markers.tsv.gz"))}
    blocks=[]
    counts={}
    for panel,base in REPLACE.items():
        n=0
        first=True
        for record,samples,genes,data in walk(directory,d,panel):
            if first:
                ensure(all(reference[base,i]==gene for i,gene in enumerate(genes)) and len(set(genes))==len(genes),
                       "marker identity or order differs")
                first=False
            blocks.append(record)
            n+=len(data)//CELL.size
        counts[panel]=n
    ensure(sum(counts.values())==TOTAL and len(blocks)==2*len(d.candidates)*len(REPLACE),"incomplete alternate treatments")
    order={k:i for i,k in enumerate(REPLACE)}
    blocks.sort(key=lambda r:(r["node"],order[r["panel"]],QUESTIONS.index(r["question"])))
    return deliver(out or COUNTS,{"ledger":blocks,"summary.json":dump({"version":VERSION,"by_panel":counts,
                   "replacements":REPLACE,"cells":TOTAL,"blocks":len(blocks)})},out is None)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cells",type=Path, required=True)
    p.add_argument("--trees",type=Path,help="build new cells from numerical trees first")
    p.add_argument("--out",type=Path,help="new directory, default verifies")
    a=p.parse_args()
    if a.trees:
        print(build(a.trees,a.cells))
    print(verify(a.cells,a.out))
