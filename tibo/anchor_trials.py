"""G50. Temporarily remove one registered Kew anchor from all reference roles."""
import argparse
from collections import Counter
from pathlib import Path

from .benchmark import deliver
from .boundary_input import Design,SOURCES,STUDY,QUESTIONS
from .boundary_counts import CELL,build_tape,walk
from .published_panels import PANELS
from .systematics import dump,ensure

VERSION="g20261227.50"
HOME=STUDY/"g50"
COUNTS=HOME/"counts"
EXPECTED={"z24-loci":286349364,"onekp-loci":13814540,"chen-loci":3101430}


class AnchorDesign(Design):
    version=VERSION
    counter_options=("--withhold-anchor",)
    expected=EXPECTED

    def target_nodes(self):
        return self.candidates

    def __init__(self):
        super().__init__()
        self.candidates=self.target_nodes()
        self.groups={}
        self.roles={}
        self.panel_stats={}
        tree=self.tree
        for p,(s,limit) in SOURCES.items():
            registered=self.registered[s]
            members=Counter()
            for n in self.candidates:
                parent=tree.parent[n]
                grand=tree.parent[parent]
                sister,=(v for v in tree.children[parent] if v!=n)
                arms=[*tree.children[n],sister]
                if grand:
                    other,=(v for v in tree.children[grand] if v!=parent)
                    arms.append(other)
                roles={}
                for letter,v in zip("LRCD",arms):
                    for m in tree.descendants(v):
                        if m in registered:
                            u=self.unit[m]
                            ensure(u not in roles and self.anchor[u]==m,"repeated anchor arm")
                            roles[u]=letter
                members.update(roles.values())
                self.roles[n,p]=roles
                self.groups[n,p]={u:self.samples[u][s] for u in sorted(roles)}
            amount=sum(members.values())
            ensure(2*amount*PANELS[p]["loci"]==self.expected[p],"unregistered trial size")
            self.panel_stats[p]=dict(roles=dict(members),pairs=amount,cells=self.expected[p])

    def available(self,node,panel):
        return self.groups[node,panel]

    def summary(self):
        return dict(version=self.version,targets=len(self.candidates),cells=sum(self.expected.values()),
                    by_panel=self.panel_stats,format=CELL.format,mode="withhold-anchor")


def verify(cells,d,out=None,*,reference=COUNTS):
    records=[]
    for p in SOURCES:
        total=0
        for r,samples,genes,data in walk(cells,d,p):
            records.append(r)
            total+=len(data)//CELL.size
        ensure(total==d.expected[p],"wrong integer tape length")
    rank={p:i for i,p in enumerate(SOURCES)}
    records.sort(key=lambda r:(r["node"],rank[r["panel"]],QUESTIONS.index(r["question"])))
    return deliver(out or reference,{"ledger":records,"summary.json":dump(d.summary())},out is None)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--trees",type=Path)
    p.add_argument("--cells",type=Path,required=True)
    p.add_argument("--out",type=Path)
    a=p.parse_args()
    d=AnchorDesign()
    if a.trees:
        build_tape(a.trees,a.cells,d,None,sum(EXPECTED.values()))
    print(verify(a.cells,d,a.out))
