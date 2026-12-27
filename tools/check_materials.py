"""Independent g20261226.4 reconstruction from IDs, tree structure and anchor q1."""
from collections import Counter
from hashlib import sha256
from pathlib import Path
import argparse
import re
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from check_genetic import DATA, GEN, Tree, join, projected, read, run_ids, scope, single

PEERS = ("nuclear", "chen", "onekp")


def keys(study, path):
    if study == "onekp":
        result = {}
        for s, code in read(path, "sample", "accession"):
            assert s.startswith("1kp-") and s not in result
            short = s.removeprefix("1kp-")
            if re.fullmatch("[A-Z]{4}", short):
                assert all(re.fullmatch("ERS[0-9]+", entry) for entry in code.split(","))
                result[s] = {"onekp:"+short}
            else:
                assert not code
                result[s] = set()
        return result
    result = {s:{"run:"+v for v in runs} for s,runs in run_ids(path.parent,study).items()}
    if study == "chen":
        return result
    for s, source, value in read(path, "sample", "source", "accession"):
        if result[s]:
            continue
        if value.startswith(("GCA_", "GCF_")):
            assert re.fullmatch(r"GC[AF]_[0-9]{9}\.[1-9][0-9]*", value)
            result[s] = {"assembly:"+value}
        elif re.fullmatch("[A-Z]{4}", value):
            assert source.lower() == "onekp"
            result[s] = {"onekp:"+value}
        else:
            assert source.lower() != "onekp"
    return result


def kind(codes):
    if not codes:
        return "none"
    label, = {v.split(":")[0] for v in codes}
    return label


def audit(compare):
    paths = {"kew4":DATA/"kew4", **{s:GEN for s in PEERS}}
    trees = {s:Tree(path/(s+".tsv.gz")) for s,path in paths.items()}
    catalog = {s:keys(s,path/(s+"_samples.tsv.gz")) for s,path in paths.items()}
    for s, table in catalog.items():
        assert table.keys() == trees[s].rank.keys()
        print(s, "source rows", Counter(map(kind, table.values())))
        duplicates = {v:n for v,n in Counter(v for codes in table.values() for v in codes).items() if n>1}
        if duplicates:
            print("reused identifiers", duplicates)
    base = trees["kew4"]
    ids = catalog["kew4"]
    q = {k:float(x) for k,x in read(paths["kew4"]/"kew4.tsv.gz","id","q1") if x}
    assert all(0 <= x <= 1 for x in q.values())
    majority = {k for k,x in q.items() if x > .5 and k != base.root and k not in base.tip}
    links, full, probes, blocked = {}, {}, {}, {}
    for s in PEERS:
        links[s], full[s] = join(ids, catalog[s])
        common = [ids[a] & catalog[s][b] for a,b in links[s].items()]
        assert all(len(code) == 1 for code in common)
        print(s, "common prefixes", Counter("onekp" if kind(code)=="onekp" else
              next(iter(code)).split(":")[1][:3] for code in common))
        probes[s] = projected(base, trees[s], links[s])
        blocked[s] = {k for k,state in probes[s].items() if state == "conflict"} & majority
        print(s, "any, complete, majority conflicts",len(links[s]),len(full[s]),len(blocked[s]),
              Counter(kind(ids[a]) for a in links[s]), Counter(probes[s].values()))
    pooled = set().union(*(v.keys() for v in links.values()))
    ers = {s:code.split(",") for s,code in read(GEN/"onekp_samples.tsv.gz","sample","accession") if code}
    print("OneKP ERS fields",Counter(len(v) for v in ers.values()))
    print("in paired OneKP",Counter(len(ers[v]) for v in links["onekp"].values()))
    reuse = Counter(accession for codes in ers.values() for accession in codes)
    print("ERS in multiple rows", sorted(e for e,n in reuse.items() if n>1))
    assert all(reuse[e] == 1 for s in links["onekp"].values() for e in ers[s])
    print("Kew codes absent from OneKP tree", sorted(next(iter(codes)) for x,codes in ids.items()
                                                   if kind(codes)=="onekp" and x not in links["onekp"]))
    print("OneKP codes matching Z24", sorted(next(iter(ids[a])) for a in links["nuclear"]
                                            if kind(ids[a])=="onekp"))
    print("multi-ERS among paired codes",sorted(v for v in links["onekp"].values() if len(ers[v])>1))
    print("distinct linked tips", len(pooled))
    print("reused endpoints", Counter(tuple(s for s in PEERS if a in links[s]) for a in pooled))
    err = {s for s,source,x in read(GEN/"nuclear_samples.tsv.gz","sample","source","accession")
           if source.lower() == "onekp" and x.startswith("ERR")}
    print("OneKP source ERR rows / recovered",len(err),len(err.intersection(links["nuclear"].values())))
    def assemblies(s):
        return {v.split(".")[0]:v for codes in catalog[s].values() for v in codes if v.startswith("assembly:")}
    left, right = assemblies("kew4"), assemblies("nuclear")
    print("common assembly stems but different versions", sorted(k for k in left.keys() & right.keys() if left[k]!=right[k]))
    kept = majority - set().union(*blocked.values())
    print("nonroot retained", len(kept), Counter(tuple(s for s in PEERS if k in probes[s]) for k in kept))
    old = single((k,(uid,p)) for k,uid,p in read(GEN/"run_hierarchy.tsv.gz","source","id","parent"))
    new = single((k,(uid,p,t)) for k,uid,p,t in read(GEN/"material_hierarchy.tsv.gz","source","id","parent","sample"))
    registry = single(read(DATA/"reference/registry4.tsv.gz","sample","id"))
    assert registry.keys() == base.rank.keys() and len(set(registry.values())) == len(registry)
    internal = kept | {base.root}
    assert new.keys() == internal | base.tip.keys()
    assert new.keys() <= old.keys()
    assert len(new) == len({r[0] for r in new.values()})
    for k,(uid,p,t) in new.items():
        a = base.parent[k]
        while a and a not in new:
            a = base.parent[a]
        assert p == (new[a][0] if a else "") and uid == old[k][0]
        if k in base.tip:
            assert t == uid == registry[base.tip[k]]
        else:
            lo, hi, _ = base.bounds[k]
            source = "\0".join(sorted(registry[s] for s in base.samples[lo:hi+1]))
            assert not t and uid == "tbc"+sha256(source.encode()).hexdigest()[:20]
    delta = old.keys() - new.keys()
    print("G3 removed", sorted(delta), "surviving nodes reparented", sum(p!=old[k][1] for k,(_,p,t) in new.items()))
    print("frozen IDs and parents OK",len(new))

    def veto(pairs):
        return {k for k,state in projected(base,trees["nuclear"],pairs).items()
                if state == "conflict" and k in majority}

    z = links["nuclear"]
    run_only = {a:b for a,b in z.items() if kind(ids[a]) == "run"}
    old_veto = veto(run_only)
    assert majority-old_veto-blocked["chen"] == old.keys()-base.tip.keys()-{base.root}
    for omitted in ("assembly","onekp"):
        other = veto({a:b for a,b in z.items() if kind(ids[a]) != omitted})
        print("extra Z24 exclusions without", omitted, sorted(other-old_veto))
    # A specific three-tip witness identifies assembly candidates for leave-one-out testing.
    for key in ("GCA_001735685.1","GCA_006871305.1","GCA_000441915.1"):
        sample, = [a for a in z if ids[a] == {"assembly:"+key}]
        other = veto({a:b for a,b in z.items() if a != sample})
        print("restored after omitting",key,sample,z[sample],sorted(delta-other-blocked["chen"]-blocked["onekp"]))

    status, exact = {}, {}
    for s in PEERS:
        code, exact[s] = scope(base,trees[s],full[s],internal)
        status[s] = {k:("same_identifier_sets" if v=="same_run_sets" else v) for k,v in code.items()}
        unique = {a for k in exact[s] for a in base.samples[base.bounds[k][0]:base.bounds[k][1]+1]}
        print(s, Counter(status[s].values()), "distinct tips in exact matches", len(unique))
    _,old_exact = scope(base,trees["nuclear"],{a:b for a,b in full["nuclear"].items() if a in run_only},
                        old.keys()-base.tip.keys())
    print("added complete matches", sorted(exact["nuclear"].keys()-old_exact.keys()),
          "lost", sorted(old_exact.keys()-exact["nuclear"].keys()))
    path = DATA/"dates/tree.tsv.gz"
    _,direct = scope(base,Tree(path),full["nuclear"],internal)
    source = single(read(path,"id","source_node"))
    assert {k:source[d] for k,d in direct.items()} == exact["nuclear"]
    print("dated membership OK", len(direct))

    if compare:
        sys.path.insert(0, str(DATA.parent))
        from tibo.systematics.materials import Materials, inputs
        args = inputs()
        assert args[1] == catalog
        g = Materials(*args)
        assert g.keep == new.keys() and g.verify()
        assert g.links == links and g.complete == full and g.status == status and g.exact == exact
        for s in PEERS:
            assert {k:r[0] for k,r in g.probes[s].items()} == probes[s]
        # Check each reported witness against full-tree positions on both sides.
        paired = {s:single((",".join(sorted(ids[a]&catalog[s][b])),(a,b)) for a,b in pairs.items())
                  for s,pairs in links.items()}
        def inside(tree, k, sample):
            x, y, n = tree.bounds[k]
            return x <= tree.rank[sample] <= y
        assert Counter((r["peer"], r["node"]) for r in g.crossings) == Counter(
            (s,k) for s in PEERS for k,state in probes[s].items() if state == "conflict")
        for r in g.crossings:
            s = r["peer"]
            for col, expected in (("shared",(True,True)), ("kew_only",(True,False)), ("peer_only",(False,True))):
                a,b = paired[s][r[col]]
                for peer in r["opposing"].split(","):
                    assert (inside(base,r["node"],a), inside(trees[s],peer,b)) == expected
        print("Materials matches independent results. Verified conflict witnesses",len(g.crossings))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("run without -O")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--compare", action="store_true")
    audit(parser.parse_args().compare)

