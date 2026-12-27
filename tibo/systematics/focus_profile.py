"""Extract the original constraints on the full, stable Alismatales occurrence group."""
from . import DATA, ensure, rows, tsv
from .common import Profile
from .extent import CONDITIONS, DIR, STUDIES, _write
from .synthesis import MODES, identifiers, profile, source_trees
from .tree import Index

FOCUS = "tbg9001cf3c9c7a34b7321b"
FILE = DATA/"ecology-joint"/"constraints.tsv.gz"


def restrict(tree, labels):
    """Prune absent tips, suppress unary paths and retain the lowest branching ID."""
    tops, parent = {}, {}
    for k in reversed(tree.pre):
        if not tree.children[k]:
            if tree.records[k]["sample"] in labels:
                tops[k] = k
        else:
            children = [tops[x] for x in tree.children[k] if x in tops]
            if len(children)==1:
                tops[k] = children[0]
            elif children:
                tops[k] = k
                parent.update({x:k for x in children})
    ensure(tree.root in tops, "empty restriction")
    parent[tops[tree.root]] = ""
    return Index(dict(id=k,parent=parent[k],sample=tree.records[k]["sample"]) for k in tree.pre if k in parent)


def compute():
    from .registry import Registered,registered_inputs
    full = Index(rows(DIR/"hierarchy.tsv.gz"))
    tips = set(full.descendants(FOCUS))
    occurrence = {r["record"] for r in rows(DIR/"roster.tsv.gz") if r["unit"] in tips}
    ensure((len(tips),len(occurrence)) == (388,576), "changed Alismatales coverage")
    g = Registered(*registered_inputs())
    ids = identifiers()
    trees = source_trees()
    start = Index(trees["kew4"].contraction(trees["kew4"].screen()))
    for label in CONDITIONS:
        rule, mode = label.split("_",1)
        exact, screen = MODES[mode]
        p, units, _, _ = profile(g, trees, ids, exact, screen, start=None if rule=="prior" else start)
        selected = {u["unit"]: u for u in units if set(u["materials"].split(",")) & occurrence}
        ensure(occurrence == {m for u in selected.values() for m in u["materials"].split(",")},
               "conditional unit split across focal boundary")
        chosen = {s:restrict(t,selected.keys()) for s,t in p.trees.items()}
        focus = Profile(chosen)
        focus.verify(Index(focus.build()))
        for s in STUDIES:
            t = chosen[s]
            for k in t.pre:
                r = t.records[k]
                sample = selected[r["sample"]][s] if r["sample"] else ""
                yield dict(mode=label,genealogy="gen."+s,**r,record=ids[s].get(sample,""))


def extract(path):
    _write(path, tsv(compute()))
