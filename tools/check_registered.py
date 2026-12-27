"""Independent G5 reconstruction: frozen metadata, induced topology and single-endpoint checks."""
from collections import Counter, defaultdict
from hashlib import sha256
from pathlib import Path
import argparse
import json
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from check_genetic import DATA, GEN, Tree, join, projected, read, scope, single
from check_materials import PEERS, keys

DIR = DATA / "registry"


def aliases():
    meta = json.loads((DIR/"source.json").read_text())
    assert sha256((DIR/"ena.tsv").read_bytes()).hexdigest() == meta["sha256"]
    reports = defaultdict(list)
    index = {}
    for run,project,bio,secondary in read(DIR/"ena.tsv","run_accession","study_accession",
                                         "sample_accession","secondary_sample_accession"):
        reports[project].append("\t".join((run,project,bio,secondary))+"\n")
        for code in (run,bio,secondary):
            assert code and code not in index
            index[code] = secondary
    assert len(index) == 3*meta["rows"]
    assert reports.keys() == {x["project"] for x in meta["sources"]}
    for record in meta["sources"]:
        lines = reports[record["project"]]
        assert len(lines) == record["rows"]
        assert sha256("".join(sorted(lines)).encode()).hexdigest() == record["sorted_rows_sha256"]

    codes = {s[4:]:v.split(",") for s,v in read(GEN/"onekp_samples.tsv.gz","sample","accession") if v}
    multiplicity = Counter(x for values in codes.values() for x in values)
    assert all(index[k] == k for k in multiplicity)
    eligible = {code:v[0] for code,v in codes.items() if len(v)==1 and multiplicity[v[0]]==1}
    assert len(eligible) == len(set(eligible.values()))
    print("ENA rows / OneKP codes eligible, multiple, reused singleton", len(index)//3,len(eligible),
          sum(len(v)>1 for v in codes.values()),sum(len(v)==1 for v in codes.values())-len(eligible))
    return index, eligible


def normalize(table, study, path, index, codes):
    resolved = {}
    archive = {} if study == "chen" else single(read(path,"sample","accession"))
    for sample, raw in table.items():
        out = set()
        for token in raw:
            kind, code = token.split(":")
            match = (index.get(code) if kind=="run" else codes.get(code) if kind=="onekp" else None)
            out.add("sample:"+match if match else token)
        if not raw and archive.get(sample) in index:
            code = archive[sample]
            assert code.startswith(("ERS","SRS","SAM"))
            out.add("sample:"+index[code])
        resolved[sample] = out
    return resolved


def singles_check(trees, links, opposed):
    """Single masks by Hamming distance to a surviving binary cluster, not crossing regions."""
    base = trees["kew4"]
    solutions = {}
    informative = {}
    counts = defaultdict(dict)
    for s, pairs in links.items():
        peer = trees[s]
        rev = {b:a for a,b in pairs.items()}
        pos = {rev[x]:i for i,x in enumerate(v for v in peer.samples if v in rev)}
        y = peer.intervals({b:pos[a] for a,b in pairs.items()})
        # Distinct nontrivial clusters are exactly these contiguous rank intervals.
        masks = {((1<<n)-1)<<lo for lo,hi,n in y.values() if 1<n<len(pos)}
        assert len(masks) == len(pos)-2
        samples = list(pos)
        full_mask = (1<<len(pos))-1
        for k in opposed[s]:
            lo,hi,_ = base.bounds[k]
            x = sum(1<<pos[a] for a in base.samples[lo:hi+1] if a in pos)
            assert x not in masks and 1 < x.bit_count() < len(pos)
            counts[k][s] = sum((x & v) not in (0,x,v) for v in masks)
            # A one-bit difference necessarily cuts the larger side to the smaller one.
            viable = {samples[diff.bit_length()-1] for v in masks if (diff:=x^v).bit_count()==1}
            all_solutions = set(viable)
            if x.bit_count()==2:
                all_solutions.update(a for a,i in pos.items() if x & (1<<i))
            if x.bit_count()==len(pos)-1:
                all_solutions.add(samples[(x^full_mask).bit_length()-1])
            # A mask outside this study leaves its conflict in force.
            solutions[k] = solutions.get(k,all_solutions) & all_solutions
            informative[k] = informative.get(k,viable) & viable
    rows = single((k,(a,b,p,n)) for k,a,b,p,n in read(
        DIR/"influence.tsv","node","single_all","single_testable","peer","crossings"))
    assert rows.keys() == solutions.keys()
    for k,(a,b,p,n) in rows.items():
        assert a == ",".join(sorted(solutions[k])) and b == ",".join(sorted(informative[k])), k
        assert dict(zip(p.split(","), map(int,n.split(",")), strict=True)) == counts[k]
    print("distinct projected crossing witnesses",sum(sum(v.values()) for v in counts.values()))
    print("all G5 single masks checked", len(rows), sum(map(bool,solutions.values())),sum(map(bool,informative.values())))


def audit(compare):
    index, codes = aliases()
    folders = {"kew4":DATA/"kew4", **{s:GEN for s in PEERS}}
    trees = {s:Tree(folder/(s+".tsv.gz")) for s,folder in folders.items()}
    literal, norm = {}, {}
    for s,folder in folders.items():
        path = folder/(s+"_samples.tsv.gz")
        literal[s] = keys(s,path)
        assert literal[s].keys()==trees[s].rank.keys()
        norm[s] = normalize(literal[s],s,path,index,codes)
    base = trees["kew4"]
    q = {k:float(x) for k,x in read(DATA/"kew4/kew4.tsv.gz","id","q1") if x}
    assert all(0<=x<=1 for x in q.values())
    majority = {k for k,x in q.items() if x>.5 and k != base.root and k not in base.tip}
    old_keep = set(majority)
    links, full, projected_state, opposed = {}, {}, {}, {}
    for s in PEERS:
        old,_ = join(literal["kew4"],literal[s])
        links[s],full[s] = join(norm["kew4"],norm[s])
        new = links[s]
        added, lost = new.items()-old.items(), old.items()-new.items()
        assert all(not literal["kew4"][x]&literal[s][y] for x,y in added)
        assert all(norm["kew4"][x]&norm[s][y] for x,y in lost)
        raw_same = sum(literal["kew4"][a] == literal[s][b] and bool(literal[s][b]) for a,b in new.items())
        print(s,"common / gained / lost / count / normalized identical / literal identical",
              len(old.items() & new.items()), len(added),len(lost),len(new),len(full[s]),raw_same)
        print("lost",sorted(lost))
        print("gained origin",Counter((next(iter(literal["kew4"][a]),"-").split(":")[0],
                                      next(iter(literal[s][b]),"-").split(":")[0]) for a,b in added))
        before = projected(base,trees[s],old)
        old_keep -= {k for k,v in before.items() if v=="conflict"}
        projected_state[s] = projected(base,trees[s],new)
        opposed[s] = {k for k,v in projected_state[s].items() if v=="conflict"} & majority
        print("opposed",len(opposed[s]),"newly opposed", sorted(k for k in opposed[s] if before.get(k)!="conflict"))
    print("unique linked tips",len(set().union(*(m.keys() for m in links.values()))))
    print("linked studies per Kew tip",Counter(tuple(s for s in PEERS if a in links[s]) for a in base.samples))
    print("reused Kew identifiers",sorted(k for k,n in Counter(
        x for ids in norm["kew4"].values() for x in ids).items() if n>1))
    kept = majority-set().union(*opposed.values())
    print("newly held out", sorted(old_keep-kept), "newly retained", sorted(kept-old_keep))
    print("retained",len(kept),Counter(tuple(s for s in PEERS if k in projected_state[s]) for k in kept))
    registry = single(read(DATA/"reference/registry4.tsv.gz","sample","id"))
    assert registry.keys()==base.rank.keys() and len(set(registry.values()))==len(registry)
    old = single((k,(uid,p)) for k,uid,p in read(GEN/"material_hierarchy.tsv.gz","source","id","parent"))
    assert old.keys()==old_keep|base.tip.keys()|{base.root}
    fixed = single((k,(uid,p,t)) for k,uid,p,t in read(DIR/"hierarchy.tsv.gz","source","id","parent","sample"))
    internal = kept | {base.root}
    assert fixed.keys()==internal|base.tip.keys()
    assert len({v[0] for v in fixed.values()}) == len(fixed)
    for k,(uid,p,tip) in fixed.items():
        parent = base.parent[k]
        while parent and parent not in fixed:
            parent = base.parent[parent]
        assert p == (fixed[parent][0] if parent else "")
        if k in old:
            assert uid == old[k][0]
        if k in base.tip:
            assert uid==tip==registry[base.tip[k]]
        else:
            lo,hi,_ = base.bounds[k]
            raw = "\0".join(sorted(registry[s] for s in base.samples[lo:hi+1]))
            assert not tip and uid=="tbc"+sha256(raw.encode()).hexdigest()[:20]
    print("frozen hierarchy OK", len(fixed),"reparented",sum(old[k][1]!=fixed[k][1] for k in old.keys() & fixed.keys()))
    status, exact = {}, {}
    for s in PEERS:
        raw,exact[s] = scope(base,trees[s],full[s],internal)
        status[s] = {k:("same_identifier_sets" if v=="same_run_sets" else v) for k,v in raw.items()}
        native = {a:b for a,b in full[s].items() if literal["kew4"][a] and literal["kew4"][a]==literal[s][b]}
        _, native_nodes = scope(base,trees[s],native,internal)
        print(s,Counter(status[s].values()),"identical literal nodes",len(native_nodes))
    path = DATA/"dates/tree.tsv.gz"
    _, direct = scope(base,Tree(path),full["nuclear"],internal)
    source = single(read(path,"id","source_node"))
    assert {k:source[d] for k,d in direct.items()} == exact["nuclear"]
    print("same scope on date tree",len(direct))
    singles_check(trees,links,opposed)
    if compare:
        sys.path.insert(0,str(DATA.parent))
        from tibo.systematics.registry import Registered, registered_inputs
        args = registered_inputs()
        assert args[1]==norm and args[3]==literal
        actual = Registered(*args)
        assert actual.links == links and actual.complete == full and actual.keep == fixed.keys()
        assert actual.status == status and actual.exact == exact
        for s in PEERS:
            assert {k:v[0] for k,v in actual.probes[s].items()}==projected_state[s]
        assert actual.verify()
        print("Registered agrees")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("run without -O")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--compare",action="store_true")
    audit(parser.parse_args().compare)

