"""Independent per-occurrence bounds for G7 groups under eight G8 treatments.

Read frozen data only. Use --compute for an in-memory run before publication.
"""
import argparse
from collections import Counter, defaultdict
import csv
import gzip
from hashlib import sha256
from itertools import combinations
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from check_balanced import condition
from check_synthesis import Source, Witness, data, units, DATA, GEN, PEERS, read, single


def bounds(witness, queries, hidden, *, all_units=False):
    """Return extra units only. The requested projected clades must be necessary."""
    smallest, largest = {}, {}
    locations = witness.locations
    split = lambda c: witness.split(c,witness.paths)
    # For each witness clade, index the queried groups contained in it.
    under = defaultdict(list)
    for k,x in queries.items():
        if len(x)==1:
            smallest[k],largest[k] = frozenset(),set()
            continue
        chain = locations[next(iter(x))]
        i = next(i for i,c in enumerate(chain) if x<=c)
        start = chain[i]
        assert (start if all_units else start-hidden) == x
        largest[k] = set(start-x)
        for component in chain[i:]:
            under[component].append(k)
        current = start
        while len(current)>len(x):
            # Start at the MRCA in a known solution. Drop all root children
            # disjoint from X and solve again within the remaining domain.
            spare = frozenset().union(*(c for c in split(current) if x.isdisjoint(c)))
            if not spare:
                break
            current = current-spare
        smallest[k] = current-x

    children = defaultdict(list)
    for items in witness.clusters:
        if items!=witness.domain:
            parent = next(c for c in locations[next(iter(items))] if len(c)>len(items))
            children[parent].append(items)
    for y in witness.domain:
        children[locations[y][0]].append(frozenset((y,)))

    def consider(left,right,subset):
        # To bring y from right inside MRCA(X), the other siblings can
        # first be set aside. If X splits at this stage, the root fan
        # itself contains y. Otherwise keep the parts meeting X and y.
        stack = [(left,right,subset)]
        while stack:
            a,b,targets = stack.pop()
            parts = split(a|b)
            if len(parts)==2:
                assert set(parts)=={a,b}
                continue
            assert len(parts)>2
            owner = {}
            opponents = []
            for piece in parts:
                if piece<=a:
                    if len(piece)>1:
                        owner.update(dict.fromkeys(piece,piece))
                else:
                    assert piece<=b
                    if not piece.isdisjoint(hidden):
                        opponents.append(piece)
            retained = defaultdict(list)
            possible = b & hidden
            for k in targets:
                if all_units and largest[k]:
                    continue
                x = queries[k]
                part = owner.get(next(iter(x)))
                if part and x<=part:
                    retained[part].append(k)
                else:
                    if all_units:
                        largest[k].add(next(iter(possible)))
                    else:
                        largest[k].update(possible)
            for part,nested in retained.items():
                stack.extend((part,other,nested) for other in opponents)

    for siblings in children.values():
        if len(siblings)>2:
            for a in siblings:
                if a in under:
                    for b in siblings:
                        if a!=b and not hidden.isdisjoint(b):
                            consider(a,b,under[a])
    return smallest, largest


def setup():
    trees,refs,gates,_,register = data()
    g5 = trees["kew4"]
    rawpath = DATA/"kew4/kew4.tsv.gz"
    raw = trees["kew4"] = Source(rawpath)
    by_group = {raw.below[k]:k for k in raw.edges}
    fixed = {by_group[g5.below[k]] for k in g5.edges}
    majority = {k for k,v in read(rawpath,"id","q1") if k in raw.edges and v and float(v)>.5}
    assert fixed<=majority
    g7 = Source(DATA/"balanced/hierarchy.tsv.gz",register)
    peers = sorted((uid,s,a) for uid,s,a in read(GEN/"registry.tsv.gz","id","study","sample") if s in PEERS)
    assert len(peers)==len({uid for uid,s,a in peers})==sum(len(trees[s].tips) for s in PEERS)
    return trees,refs,gates,fixed,majority,g7,peers


def masks(members,bits):
    return sum(bits.get(u,0) for u in members)


def run_mode(edges, mapping, bits, queries, visible):
    witness = Witness(edges,mapping)
    hidden = witness.domain-visible
    lower,upper = bounds(witness,queries,hidden)
    result = {}
    for k,x in queries.items():
        common = masks(x,bits)
        assert lower[k] <= upper[k] <= hidden
        result[k] = (common|masks(lower[k],bits), common|masks(upper[k],bits))
    return result


def reconstruct():
    trees,refs,gates,fixed,majority,g7,peers = setup()
    merged = {}
    packed = {}
    for exact in (False,True):
        mapping = units(refs,exact)
        bits = defaultdict(int)
        for i,(_,s,a) in enumerate(peers):
            bits[mapping[s][a]] |= 1<<i
        visible = frozenset(mapping["kew4"].values())
        queries = {k:frozenset(mapping["kew4"][a] for a in x) for k,x in g7.below.items()}
        packed[exact] = mapping,bits,visible,queries
    for balanced in (False,True):
        for screen in (True,False):
            for exact in (False,True):
                mapping,bits,visible,queries = packed[exact]
                mode = ("simultaneous_" if balanced else "prior_")+("screen_" if screen else "raw_")+(
                    "exact" if exact else "overlap")
                selected = {s:gates[s] if screen else trees[s].edges for s in PEERS}
                selected["kew4"] = majority if balanced else fixed
                edges,_,_ = condition(trees,selected,mapping)
                assert fixed <= edges["kew4"].keys()
                result = run_mode(edges,mapping,bits,queries,visible)
                for k,(l,u) in result.items():
                    old_l,old_u = merged.get(k,(l,u))
                    merged[k] = old_l&l,old_u|u
                yield mode,result,g7,peers
    yield "all",merged,g7,peers


def summary(mode,result,g7):
    root = result[g7.root]
    inner = [result[k] for k in g7.edges]
    print(mode,"root",tuple(m.bit_count() for m in root),
          "nonroot internal: equal / zero-must / zero-may / must pairs / may pairs",
          sum(l==u for l,u in inner),sum(not l for l,u in inner),sum(not u for l,u in inner),
          sum(l.bit_count() for l,u in inner),sum(u.bit_count() for l,u in inner),
          "leaf must/may",sum(result[k][0].bit_count() for k in g7.tip),
          sum(result[k][1].bit_count() for k in g7.tip),flush=True)

def small_trees():
    """Exhaust all rooted hierarchies, including unresolved ones, on five terminals."""
    leaves = frozenset(range(5))
    def binary(group):
        if len(group)==1:
            yield frozenset()
            return
        for n in range(len(group)-1):
            for rest in combinations(sorted(group-{min(group)}),n):
                left = frozenset(rest)|{min(group)}
                for a in binary(left):
                    for b in binary(group-left):
                        yield a|b|{group}
    families = {frozenset(s)|{leaves} for b in binary(leaves) for n in range(4)
                for s in combinations(b-{leaves},n)}
    assert len(families)==236
    available = {}
    for x,y in combinations(leaves,2):
        for z in leaves-{x,y}:
            available[x,y,z] = {t for t in families if any(x in c and y in c and z not in c for c in t)}
    checked = 0
    not_joint = 0
    # All compatible systems of up to three distinct triplets, and all
    # projected clades forced on the first three of the five terminals.
    visible = frozenset((0,1,2))
    hidden = leaves-visible
    for n in range(4):
        for triples in combinations(available,n):
            solutions = families.copy()
            for t in triples:
                solutions &= available[t]
            if not solutions:
                continue
            mapping = {"kew4":{x:x for x in visible},"neutral":{x:x for x in leaves}}
            edges = {"kew4":{},"neutral":{}}
            for i,(x,y,z) in enumerate(triples):
                mapping[i] = {x:x,y:y,z:z}
                edges[i] = {0:frozenset((x,y))}
            w = Witness(edges,mapping)
            required = set.intersection(*({c&visible for c in tree if len(c&visible)>1} for tree in solutions))
            queries = {x:x for x in required} | {x:frozenset([x]) for x in visible}
            lower,upper = bounds(w,queries,hidden)
            for x in required:
                mrcas = [min((c for c in tree if x<=c),key=len) for tree in solutions]
                assert lower[x] == frozenset.intersection(*mrcas)-x, triples
                assert upper[x] == frozenset.union(*mrcas)-x, triples
                if x|upper[x] not in mrcas:
                    if not not_joint:
                        print("example of unattainable union",triples,x,upper[x])
                    not_joint += 1
            assert all(not lower[x] and not upper[x] for x in visible)
            checked += 1
    print("all rooted trees",len(families),"compatible triple profiles",checked,
          "unattainable unions",not_joint,flush=True)


def rows_by_mode(folder):
    csv.field_size_limit(1_000_000)
    with gzip.open(folder/"bounds.tsv.gz","rt",encoding="utf8",newline="") as stream:
        reader = csv.reader(stream,delimiter="\t")
        assert next(reader)==["mode","group","kew_n","must_n","may_n","must","may_only"]
        yield from reader


def run(compare,folder):
    table = rows_by_mode(folder) if compare else None
    rows_checked = 0
    for mode,result,tree,peers in reconstruct():
        summary(mode,result,tree)
        bits = {uid:1<<i for i,(uid,_,_) in enumerate(peers)}
        assert result.keys()==tree.parent.keys()
        for k,(lower,upper) in result.items():
            assert lower & ~upper == 0
            if k!=tree.root:
                pl,pu = result[tree.parent[k]]
                assert not lower & ~pl and not upper & ~pu
            if k in tree.tip and mode!="all":
                assert lower==upper
        if mode=="all":
            print("pooled root uncertain", [s for i,(s,_,_) in enumerate(peers)
                  if (result[tree.root][0]^result[tree.root][1]) & (1<<i)])
            print("pooled leaves with variable links",sum(result[k][0]!=result[k][1] for k in tree.tip))
            print("widest nonroot intervals",sorted(((hi^lo).bit_count(),k,len(tree.below[k]))
                  for k,(lo,hi) in result.items() if k in tree.edges)[-3:])
        if not compare:
            continue
        seen = set()
        for _ in result:
            m,k,n,l,u,a,b = next(table)
            assert m==mode and k not in seen and int(n)==len(tree.below[k]),(mode,m,k)
            seen.add(k)
            target_l,target_u = result[k]
            assert int(l)==target_l.bit_count() and int(u)==target_u.bit_count(),(m,k,l,u)
            for field,expected in ((a,target_l),(b,target_l^target_u)):
                ids = field.split(",") if field else []
                assert ids==sorted(set(ids)) and sum(bits[t] for t in ids)==expected,(m,k)
            rows_checked += 1
        assert seen==result.keys()
    if compare:
        assert next(table,None) is None
        print("verified all bounds rows",rows_checked)


def identifier(prefix,items):
    return prefix+sha256("\0".join(sorted(items)).encode()).hexdigest()[:20]


def joint(folder):
    """Full-scope clades common to all eight models in publication-record space."""
    trees,refs,gates,fixed,majority,g7,peers = setup()
    register = {(s,a):v for v,s,a in peers}
    register.update({("kew4",s):v for s,v in read(DATA/"reference/registry4.tsv.gz","sample","id")})
    assert len(register)==len(set(register.values()))
    coords = defaultdict(dict)
    common = None
    for exact in (True,False):
        mapping = units(refs,exact)
        records = defaultdict(set)
        for s,d in mapping.items():
            for sample,u in d.items():
                records[u].add(register[s,sample])
        for group in records.values():
            code = identifier("tbu",group)
            for record in group:
                coords[record][exact] = code
        for screen in (True,False):
            for balanced in (False,True):
                chosen = {s:gates[s] if screen else trees[s].edges for s in PEERS}
                chosen["kew4"] = majority if balanced else fixed
                edges,_,_ = condition(trees,chosen,mapping)
                witness = Witness(edges,mapping)
                # The only candidates on the full set are nonroot internal
                # clades of this solution. Seek one feasible outsider per
                # candidate, never projecting off non-Kew units.
                queries = {i:c for i,c in enumerate(witness.clusters) if c!=witness.domain}
                _,outsiders = bounds(witness,queries,witness.domain,all_units=True)
                mandatory = {frozenset(r for u in group for r in records[u])
                             for i,group in queries.items() if not outsiders[i]}
                common = mandatory if common is None else common & mandatory
                print("exact,screen,simultaneous",exact,screen,balanced,"strict/cumulative",
                      len(mandatory),len(common),flush=True)
                del witness, queries, outsiders, mandatory
    partition = defaultdict(set)
    for r,keys in coords.items():
        partition[keys[True],keys[False]].add(r)
    groups = {identifier("tbu",v):frozenset(v) for v in partition.values()}
    assert len(groups)==len(partition)
    path = folder/"units.tsv.gz"
    with gzip.open(path,"rt",encoding="utf-8-sig") as stream:
        header = stream.readline().split("\t")[0]
    assert header in ("unit","sample")
    seen = set()
    for u,e,o,materials,*labels in read(path,header,"exact","overlap","materials","kew4",*PEERS):
        assert u not in seen and (e,o) in partition
        seen.add(u)
        assert materials.split(",")==sorted(groups[u]) and groups[u]==partition[e,o]
        assert groups[u]=={register[s,a] for s,a in zip(("kew4",*PEERS),labels) if a}
    assert seen==groups.keys()
    path = folder/"hierarchy.tsv.gz"
    tree = Source(path)
    assert tree.tips==seen and len(tree.edges)==len(common)
    expected = common | {frozenset(register.values())}
    for node,n,occ in read(path,"id","units","occurrences"):
        members = tree.below[node]
        recs = frozenset(r for u in members for r in groups[u])
        assert len(members)==int(n) and len(recs)==int(occ)
        if node in tree.tip:
            assert node==tree.tip[node]
        else:
            assert node==identifier("tbg",recs)
            expected.remove(recs)
    assert not expected
    print("verified units / occurrences / all nodes / strict nonroot",len(groups),len(register),len(tree.parent),len(common))
    kw = single(read(path.parent/"units.tsv.gz",header,"kew4"))
    projections = Counter(frozenset(kw[u] for u in tree.below[k] if kw[u]) for k in tree.edges)
    focused = {g7.below[k]:k for k in g7.edges}
    proper = {g7_id:n for group,n in projections.items() if len(group)>1
              for g7_id in (focused[group],)}
    exact_mrcas = {k for mode,k,_,l,u,_,_ in rows_by_mode(folder)
                   if mode=="all" and l==u and k in g7.edges}
    assert exact_mrcas <= proper.keys()
    print("empty/singleton/chain frequencies", projections[frozenset()],
          sum(n for g,n in projections.items() if len(g)==1),Counter(proper.values()))
    print("constant MRCA / projected with variable MRCA / other Kew groups",
          len(exact_mrcas),len(proper)-len(exact_mrcas),len(focused)-len(proper))


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("run without -O")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--compute",action="store_true",help="compute independently, without opening the bounds file")
    parser.add_argument("--toy-only",action="store_true",help="exhaustive five-tip check only")
    parser.add_argument("--folder",type=Path,default=DATA/"extent")
    parser.add_argument("--joint-only",action="store_true",help="check the full common unit hierarchy instead of the bounds table")
    opts = parser.parse_args()
    small_trees()
    if opts.joint_only:
        joint(opts.folder)
    elif not opts.toy_only:
        run(not opts.compute,opts.folder)
