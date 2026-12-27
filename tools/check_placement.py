"""Independent whole-bundle audit. No imports from tibo or use of taxonomic name fields."""
from collections import defaultdict, Counter
import argparse
from itertools import combinations
import json
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parent))
from check_materials import PEERS, keys
from check_genetic import Tree, DATA, GEN, read, join


def core(ena=False):
    material = dict(read(DATA/"reference/registry4.tsv.gz","id","sample"))
    order, parent, tips, known, children = [], {}, {}, {"":""}, defaultdict(list)
    path=DATA/"registry/hierarchy.tsv.gz" if ena else GEN/"material_hierarchy.tsv.gz"
    for identifier,p,x,v in read(path,"id","parent","sample","source"):
        assert identifier not in known and v not in parent
        known[identifier] = v
        children[known[p]].append(v)
        order.append(v)
        parent[v] = known[p]
        if x:
            tips[v] = material[x]
    return order, parent, tips, children


def retained(study, mode, tree):
    if mode != "screened":
        return set(tree.order)
    field = {"nuclear":"q1","chen":"LPP","onekp":"lpp_percent"}[study]
    data = read(GEN/(study+".tsv.gz"),"id",field)
    keep = set(tree.tip) | {tree.root}
    for k,s in data:
        if s and (float(s) > .5 if study == "nuclear" else float(s) >= (95 if study=="onekp" else .95)):
            keep.add(k)
    return keep


def combine(items):
    total = 0
    for v in items:
        total |= v
    return total


def obligations(peer, anchors, extra, keep):
    """For each cluster B of the original restricted peer, infer which tips MUST or MUST NOT
    enter B from all its strict subclusters, strict superclusters and disjoint clusters."""
    children = defaultdict(list)
    for x,p in peer.parent.items():
        children[p].append(x)
    group, orphans, hits, proper = {},{}, {},{}
    for v in reversed(peer.order):
        sample = peer.tip.get(v)
        ch = children[v]
        group[v] = anchors.get(sample,0) | combine(group[k] for k in ch)
        orphans[v] = extra.get(sample,0) | combine(orphans[k] for k in ch)
        proper[v] = combine(hits[k] for k in ch)
        hits[v] = orphans[v] if v in keep and group[v] else proper[v]
    outside = {"":0}
    enclosing = {"":orphans[peer.root]}
    required, excluded = {0:0}, {0:0}
    for v in peer.order:
        p = peer.parent[v]
        outside[v] = outside[p] | combine(hits[s] for s in children[p] if s!=v)
        enclosing[v] = orphans[v] if v in keep else enclosing[p]
        b = group[v]
        if b:
            # Topmost equal cluster fixes the strict upper and disjoint constraints.
            excluded.setdefault(b,outside[v] | (orphans[peer.root] ^ enclosing[p]))
            # Last equal cluster fixes the proper descendants.
            required[b] = proper[v]
    return required, excluded


def check_ranges(graph, peer, study, mode, pairs, unpaired, published, bounds):
    order,parent,tips,ch = graph
    units = {s:1<<i for i,s in enumerate(sorted(unpaired))}
    universe = (1<<len(units))-1
    anchors = {s:1<<i for i,s in enumerate(sorted(pairs.values()))}
    required, excluded = obligations(peer,anchors,units,retained(study,mode,peer))
    starts, barriers, no_edge = defaultdict(int),defaultdict(int),defaultdict(int)
    assert set(units) == published.keys()
    for x,(top,stem,blocked) in published.items():
        starts[top] |= units[x]
        no_edge[top] |= 0 if int(stem) else units[x]
        for node in blocked.split(","):
            if node:
                barriers[node] |= units[x]
    groups, below, sub = {},{},{}
    for v in reversed(order):
        groups[v] = anchors.get(pairs.get(tips.get(v)),0) | combine(groups[k] for k in ch[v])
        sub[v] = combine(below[k] for k in ch[v])
        below[v] = required[groups[v]] | sub[v]
    permitted, declared = {"":universe}, {"":0}
    checks = seats = count = 0
    for v in order:
        p = parent[v]
        # A zero-anchor subtree cannot see a constraint of its own. It must
        # still respect all off-path obligations imposed on its siblings.
        competing = sub.get(p,0) & ~below[v]
        permitted[v] = permitted[p] & ~excluded[groups[v]] & ~competing
        assert (permitted[v] & below[v]) == below[v]
        declared[v] = (declared[p] | starts[v]) & ~barriers[v]
        edges = permitted[v] & ~below[v]
        assert edges == declared[v] & ~no_edge[v], (study,mode,v,"edge")
        checks += len(unpaired)
        seats += edges.bit_count()
        if ch[v]:
            forks = permitted[v] & ~sub[v]
            assert forks == declared[v], (study,mode,v,"fork")
            checks += len(unpaired)
            seats += forks.bit_count()
            expected = (below[v].bit_count(),edges.bit_count(),len(units)-permitted[v].bit_count())
            assert expected == bounds[v], (study,mode,v,expected,bounds[v])
            count += 1
    assert count == len(bounds)
    print(study,mode,"tips",len(units),"decisions",checks,"compatible",seats,"bounds",count)
    return checks


def rooted(tree, labels, keep):
    """An outgroup lies outside the subtree containing the other two tips."""
    below, pair_clade = {},{}
    children = defaultdict(list)
    for v,p in tree.parent.items():
        children[p].append(v)
    for k in reversed(tree.order):
        x = tree.tip.get(k)
        g = set().union(*(below[v] for v in children[k]))
        if x in labels:
            g.add(labels[x])
        below[k] = g
        if k in keep:
            for a,b in combinations(sorted(g),2):
                pair_clade.setdefault((a,b),g)
    calls = {}
    for triple in combinations(sorted(labels.values()),3):
        for pair,other,answer in (((0,1),2,"ab|c"),((0,2),1,"ac|b"),((1,2),0,"bc|a")):
            i,j=pair
            if triple[other] not in pair_clade[triple[i],triple[j]]:
                assert triple not in calls
                calls[triple] = answer
    return calls


def check_triples(folder,peers,identifiers):
    meta = json.loads((folder/"placements.json").read_text())["triples"]
    declarations = set(read(folder/"peer-triples.tsv","left","right","scheme","abc","peer_abc","left_pair","right_pair"))
    total = 0
    for s,t in combinations(PEERS,2):
        d, complete = join(identifiers[s],identifiers[t])
        assert d==complete
        if len(d)<3:
            continue
        for mode in ("full","screened"):
            a = rooted(peers[s],{k:k for k in d},retained(s,mode,peers[s]))
            b = rooted(peers[t],{v:k for k,v in d.items()},retained(t,mode,peers[t]))
            counts=Counter()
            for tri in combinations(sorted(d),3):
                total += 1
                if tri in a and tri in b and a[tri] != b[tri]:
                    counts["conflict"] += 1
                    declarations.remove((s,t,mode,",".join(tri),",".join(d[k] for k in tri),a[tri],b[tri]))
                else:
                    counts["same" if tri in a and tri in b else "unresolved"] += 1
            recorded = meta["-".join((s,t,mode))]
            assert all(recorded.get(k,0)==counts[k] for k in ("same","unresolved","conflict"))
            print(s,t,mode,dict(counts))
    assert not declarations
    return total


def heights(tree, labels, keep):
    """Depth of the retained MRCA for each pair, computed by intersecting paths."""
    depth={"":0}
    path={}
    ordered={v:i for i,v in enumerate(labels)}
    for v in tree.order:
        depth[v]=depth[tree.parent[v]]+int(v in keep)
        if tree.tip.get(v) in ordered:
            ancestor=v
            visited=set()
            while ancestor:
                if ancestor in keep:
                    visited.add(ancestor)
                ancestor=tree.parent[ancestor]
            path[ordered[tree.tip[v]]]=visited
    return [[max(depth[node] for node in path[i] & path[j]) for j in range(len(labels))]
            for i in range(len(labels))]


def check_packed(folder,peers,identifiers):
    """Explicitly enumerate each triplet by retained ancestor depths, including unresolved ties."""
    meta = json.loads((folder/"placements.json").read_text())["triples"]
    saved={}
    for s,t,mode,i,j,mask in read(folder/"conflict-sets.tsv","left","right","scheme","i","j","k_hex"):
        coord=s,t,mode,int(i),int(j)
        assert coord not in saved and int(mask,16)>0
        saved[coord]=int(mask,16)
    sample_index = set(read(folder/"peer-index.tsv","left","right","ordinal","sample","peer","keys"))
    examples = set(read(folder/"peer-triples.tsv","left","right","scheme","abc","peer_abc","left_pair","right_pair"))
    count = 0
    for s,t in combinations(PEERS,2):
        d,complete = join(identifiers[s],identifiers[t])
        assert d==complete
        a=sorted(d)
        b=[d[x] for x in a]
        n=len(a)
        for i,x in enumerate(a):
            sample_index.remove((s,t,str(i),x,b[i],",".join(sorted(identifiers[s][x]))))
        for mode in ("full","screened"):
            u=heights(peers[s],a,retained(s,mode,peers[s]))
            v=heights(peers[t],b,retained(t,mode,peers[t]))
            conflict=unknown=same=0
            for i in range(n):
                p,q=u[i],v[i]
                for j in range(i+1,n):
                    r,h=u[j],v[j]
                    x,y=p[j],q[j]
                    mask=0
                    for k in range(j+1,n):
                        # A unique deepest pair, or all at the same retained ancestor.
                        first=1 if x>p[k] else (2 if p[k]>x else (3 if r[k]>x else 0))
                        other=1 if y>q[k] else (2 if q[k]>y else (3 if h[k]>y else 0))
                        if not first or not other:
                            unknown+=1
                        elif first==other:
                            same+=1
                        else:
                            conflict+=1
                            mask |= 1<<k
                    assert mask==saved.pop((s,t,mode,i,j),0), (s,t,mode,i,j)
            result=meta["-".join((s,t,mode))]
            assert (same,conflict,unknown)==tuple(result[key] for key in ("same","conflict","unresolved"))
            assert same+conflict+unknown==result["triples"]==n*(n-1)*(n-2)//6
            count+=result["triples"]
            subset=[row for row in examples if row[:3]==(s,t,mode)]
            assert len(subset)==result["listed_conflicts"]
            for row in subset:
                i,j,k=[a.index(x) for x in row[3].split(",")]
                assert i<j<k and row[4]==",".join(b[z] for z in (i,j,k))
                for tree,expected in ((u,row[5]),(v,row[6])):
                    depths=(tree[i][j],tree[i][k],tree[j][k])
                    assert depths.count(max(depths))==1
                    assert ("ab|c","ac|b","bc|a")[depths.index(max(depths))]==expected
                assert row[5]!=row[6]
                examples.remove(row)
            print(s,t,mode,same,conflict,unknown,flush=True)
    assert not saved and not sample_index and not examples
    return count


def main(folder,ena=False):
    assert __debug__
    graph=core(ena)
    candidates,bounds=defaultdict(dict),defaultdict(dict)
    for s,m,x,t,st,b in read(folder/"placements.tsv","study","scheme","sample","upper","stem","blocked"):
        assert x not in candidates[s,m]
        candidates[s,m][x] = t,st,b
    for s,m,v,i,o,u in read(folder/"placement-bounds.tsv","study","scheme","node","inside","open","outside"):
        assert v not in bounds[s,m]
        bounds[s,m][v] = int(i),int(o),int(u)
    assert len(candidates)==len(bounds)==9
    ids = keys("kew4",DATA/"kew4/kew4_samples.tsv.gz")
    peers = {s:Tree(GEN/(s+".tsv.gz")) for s in PEERS}
    identifiers = {s:keys(s,GEN/(s+"_samples.tsv.gz")) for s in PEERS}
    if ena:
        from check_registered import aliases,normalize
        registry,codes=aliases()
        ids=normalize(ids,"kew4",DATA/"kew4/kew4_samples.tsv.gz",registry,codes)
        identifiers={s:normalize(original,s,GEN/(s+"_samples.tsv.gz"),registry,codes)
                     for s,original in identifiers.items()}
    total=0
    for s,tree in peers.items():
        pairs,complete = join(ids,identifiers[s])
        unpaired = set(tree.samples) - set(pairs.values())
        for mode in ("full","exact","screened"):
            total+=check_ranges(graph,tree,s,mode,complete if mode=="exact" else pairs,
                                unpaired,candidates[s,mode],bounds[s,mode])
    triples=(check_packed if ena else check_triples)(folder,peers,identifiers)
    print("OK",total,"tip-cell decisions and",triples,"triple comparisons")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--folder",type=Path)
    p.add_argument("--ena",action="store_true")
    if not __debug__:
        raise SystemExit("requires Python assertions")
    args=p.parse_args()
    main(args.folder or DATA.parent/"build/angiosperms"/("ena" if args.ena else "core"),args.ena)
