"""G55. Same temporary anchor tests on the complement of the G50 position set."""
import argparse
from pathlib import Path

from .anchor_trials import AnchorDesign,build_tape,verify
from .anchor_scores import encode
from .boundary_input import STUDY
from .systematics import ensure

VERSION="g20261227.55"
HOME=STUDY/"g55"
COUNTS=HOME/"counts"
SCORES=HOME/"scores"


class Background(AnchorDesign):
    version=VERSION
    expected={"z24-loci":406650352,"onekp-loci":18472960,"chen-loci":2484360}

    def target_nodes(self):
        included=set(self.candidates)
        self.focal=included
        all_nodes={n for n in self.tree.pre if self.tree.children[n] and self.tree.parent[n]}
        ensure(included<=all_nodes and len(all_nodes-included)==14478,"not the G50 complement")
        return dict.fromkeys(sorted(all_nodes-included),())


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--trees",type=Path)
    p.add_argument("--cells",type=Path,required=True)
    p.add_argument("--out",type=Path)
    p.add_argument("--scores",action="store_true")
    a=p.parse_args()
    d=Background()
    if a.scores:
        ensure(a.trees is None,"score an existing tape")
        print(encode(a.cells,a.out,design=d,ledger=COUNTS,reference=SCORES))
    else:
        if a.trees:
            build_tape(a.trees,a.cells,d,None,sum(d.expected.values()))
        print(verify(a.cells,d,a.out,reference=COUNTS))
