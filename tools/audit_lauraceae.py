"""Read-only replay of the G4/G5 Lauraceae boundary, with separate label controls."""
from pathlib import Path
import json
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from tibo.systematics import DATA, GEN, ensure, rows
from tibo.systematics.materials import Materials
from tibo.systematics.registry import Registered, registered_inputs
from tibo.systematics.tree import Index

FOCUS = "k4-n08958"
KAYP = "k4-s04481"
Z = "s17607"


def inspect(base, peer, links):
    """Enumerate every crossing of the target, not only the first witness."""
    group = {links[x] for x in base.descendants(FOCUS) if x in links}
    common = set(links.values())
    result = dict(mapped=sorted(group), equal=[], crossings=[])
    if not 1 < len(group) < len(common):
        return result
    node = peer.mrca(group)
    result.update(mrca=node, tips=peer.n(node))
    # A crossing is an ancestor of a mapped tip, strictly below the MRCA.
    for n in sorted({p for x in group for p in peer.path(peer.leaf[x])}):
        if not peer.children[n]:
            continue
        other = set(peer.descendants(n)) & common
        if group == other:
            result["equal"].append(n)
        if group & other and group-other and other-group:
            result["crossings"].append(dict(node=n, tips=peer.n(n), projected=len(other),
                support=peer.confidence(n), shared=sorted(group & other),
                kew_only=sorted(group-other), peer_only=sorted(other-group)))
    result["crossings"].sort(key=lambda r:r["tips"])
    return result


def reduced(tree, mapping):
    return [dict(closer=sorted(group), path=[dict(node=k, tips=tree.n(k),
                 support=tree.confidence(k)) for k in path])
            for group, path in tree.projected_splits(mapping).items()]


def main():
    trees, keys, register, literal, catalog = registered_inputs()
    old = Materials(trees, literal, register)
    new = Registered(trees, keys, register, literal, catalog)
    old.verify()
    new.verify()
    ensure(old.keep-new.keep == {FOCUS} and not new.keep-old.keep, "snapshot changes")
    moved = sorted(k for k in new.keep if new.tree.parent[k] != old.tree.parent[k])
    parent = old.tree.parent[FOCUS]
    ensure(set(moved) == set(old.tree.children[FOCUS]) and
           all(new.tree.parent[k] == parent for k in moved), "unexpected reassignment")
    report = dict(id=old.identifiers[FOCUS], moved=moved, retained_parent=parent,
                  degree=[len(g.tree.children[parent]) for g in (old,new)])
    ensure(catalog.by_sample["ERS1829193"] == "KAYP", "OneKP table")
    report["archive"] = catalog.entry["ERS1829193"]
    ensure(report["archive"]["run_accession"] == "ERR2040131" and
           report["archive"]["sample_accession"] == "SAMEA104170175", "ENA row")
    report["links"] = [r for r in new.pairs if r["sample"] == KAYP]
    for s in (*trees, "plastid"):
        folder = DATA/"kew4" if s == "kew4" else GEN
        trees[s] = Index(rows(folder / (s+".tsv.gz")))
    base, peer = trees["kew4"], trees["nuclear"]
    report["support"] = base.confidence(FOCUS)
    report["size"] = base.n(FOCUS)
    for name, g in (("G4",old),("G5",new)):
        report[name] = dict(decision=next(r for r in g.decisions if r["node"] == FOCUS),
            samples={s:inspect(base, trees[s], m) for s,m in g.links.items()})
    initial, final = old.links["nuclear"], new.links["nuclear"]
    ensure(KAYP not in initial and Z not in initial.values() and final[KAYP] == Z, "bridge")
    add = inspect(base, peer, {**initial,KAYP:Z})
    remove = inspect(base, peer, {k:v for k,v in final.items() if k != KAYP})
    ensure(add == report["G5"]["samples"]["nuclear"] and
           remove == report["G4"]["samples"]["nuclear"], "other local changes")
    report.update(only_bridge_restores_G5=True, without_bridge_restores_G4=True)
    report["direct_pairs"] = {k:[v,sorted(literal["kew4"][k])] for k,v in initial.items()
                              if k in base.descendants(FOCUS)}
    report["three_tip_witness"] = {s:reduced(trees[s],dict(zip(ids, ("K","L","D"))))
        for s, ids in [("kew4",(KAYP,"k4-s04484","k4-s04518")),
                       ("nuclear",(Z,"s20561","s11537"))]}
    ensure(final["k4-s04484"]=="s20561" and final["k4-s04518"]=="s11537", "witness")
    # This second comparison concerns a wider node, not the veto of the 24 tips.
    report["wider"] = {}
    for s in ("kew4","nuclear","onekp"):
        m = {sample:catalog.by_sample[k[7:]] for sample, ids in keys[s].items()
             for k in ids if k.startswith("sample:") and
             catalog.by_sample.get(k[7:]) in {"KAYP","WIGA","BCGB"}}
        ensure(len(m)==3 and len(set(m.values()))==3, "code scope")
        report["wider"][s] = dict(codes=m, projections=reduced(trees[s],m))
    # Deliberately downstream of all identifier checks. These names never create a link.
    report["label_control"] = {}
    for s, tree in trees.items():
        folder = DATA/"kew4" if s == "kew4" else GEN
        named = {r["sample"]:r["scientific_name"] for r in rows(folder/(s+"_samples.tsv.gz"))
                 if r["scientific_name"] in {"Lindera benzoin","Laurus nobilis",
                                            "Alseodaphne semecarpifolia"}}
        report["label_control"][s] = dict(names=named, projections=reduced(tree,named))
    print(json.dumps(report, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
