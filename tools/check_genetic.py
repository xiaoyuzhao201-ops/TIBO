"""Reconstruct g20261226.3 and audit sampling and ages. No taxonomic fields used."""
from collections import Counter, defaultdict
from hashlib import sha256
from pathlib import Path
import argparse
import csv
import gzip
import re
import sys


DATA = Path(__file__).resolve().parents[1] / "data"
GEN = DATA / "genetic"
PEERS = ("nuclear", "chen")


def read(path, *columns):
    with (gzip.open if path.suffix == ".gz" else open)(path, "rt", encoding="utf-8-sig", newline="") as f:
        records = csv.reader(f, delimiter="\t")
        keys = next(records)
        assert len(keys) == len(set(keys))
        indices = [keys.index(k) for k in columns]
        for row in records:
            assert len(row) == len(keys)
            yield tuple(row[i] for i in indices)


def single(rows):
    out = {}
    for key, value in rows:
        assert key and key not in out
        out[key] = value
    return out


class Tree:
    """Represent a binary source tree, without retaining any tip label other than its ID."""
    def __init__(self, path):
        self.parent, self.tip = {}, {}
        children = defaultdict(list)
        for k, p, s in read(path, "id", "parent", "sample"):
            assert k and k not in self.parent
            self.parent[k] = p
            children[p].append(k)
            if s:
                self.tip[k] = s
        self.root, = children[""]
        self.order = []
        stack = [self.root]
        while stack:
            k = stack.pop()
            self.order.append(k)
            assert len(children[k]) == (0 if k in self.tip else 2)
            stack.extend(children[k])
        assert len(self.order) == len(self.parent)
        self.samples = [self.tip[k] for k in self.order if k in self.tip]
        assert len(self.samples) == len(set(self.samples))
        self.rank = {s:i for i,s in enumerate(self.samples)}
        self.bounds = self.intervals(self.rank)
        self.node = {v:k for k,v in self.bounds.items()}
        assert len(self.node) == len(self.order)
        assert all(b-a+1 == n for a,b,n in self.node)

    def intervals(self, ranks):
        """Aggregate target sample ranks bottom up without storing descendant sets."""
        spans = {}
        for k in reversed(self.order):
            if k in self.tip:
                x = ranks.get(self.tip[k])
                if x is None:
                    continue
                spans[k] = (x, x, 1)
            if k in spans and k != self.root:
                p = self.parent[k]
                a, b, n = spans[k]
                lo, hi, m = spans.get(p, (a, b, 0))
                spans[p] = min(a, lo), max(b, hi), n+m
        return spans


def run_ids(folder, study):
    field = "data_source" if study == "chen" else "accession"
    runs = {}
    for sample, text in read(folder / (study+"_samples.tsv.gz"), "sample", field):
        assert sample and sample not in runs
        codes = re.findall(r"[DES]RR[0-9]+", text)
        if codes:
            assert "_".join(codes) == text.removeprefix("$") and len(set(codes)) == len(codes)
        runs[sample] = frozenset(codes)
    return runs


def join(left, right):
    def owners(group):
        index = defaultdict(set)
        for sample, codes in group.items():
            for code in codes:
                index[code].add(sample)
        return index
    a, b = owners(left), owners(right)
    edges = {(s,t) for uid in a.keys() & b.keys() for s in a[uid] for t in b[uid]}
    da, db = Counter(s for s,t in edges), Counter(t for s,t in edges)
    any_run = {s:t for s,t in edges if da[s] == db[t] == 1}
    full = {s:t for s,t in any_run.items() if left[s] == right[t]}
    return any_run, full


def projected(base, peer, links):
    selected = set(links.values())
    assert len(selected) == len(links)
    ranks = {s:i for i,s in enumerate(s for s in peer.samples if s in selected)}
    x = base.intervals({s:ranks[t] for s,t in links.items()})
    y = peer.intervals(ranks)
    a = {k:v for k,v in x.items() if 1 < v[2] < len(links)}
    b = {v for v in y.values() if 1 < v[2] < len(links)}
    # The induced comparison tree is binary, so absence implies an incompatible cluster.
    assert all(hi-lo+1 == n for lo,hi,n in b)
    assert len(set(a.values())) == len(b) == len(links)-2
    return {k:("shared" if v in b else "conflict") for k,v in a.items()}


def scope(base, peer, full, internal):
    # Use the *unpruned* peer tree: a matched endpoint subset cannot mask extra samples.
    spans = base.intervals({s:peer.rank[t] for s,t in full.items() if t in peer.rank})
    status, exact = {}, {}
    for k in internal:
        if k not in spans:
            status[k] = "no_identical_set"
        elif spans[k][2] != base.bounds[k][2]:
            status[k] = "partial"
        elif spans[k] not in peer.node:
            status[k] = "external_samples"
        else:
            status[k] = "same_run_sets"
            exact[k] = peer.node[spans[k]]
    return status, exact


def audit(compare):
    paths = {"kew4":DATA / "kew4", "nuclear":GEN, "chen":GEN}
    trees = {s:Tree(folder / (s+".tsv.gz")) for s,folder in paths.items()}
    runs = {s:run_ids(folder,s) for s,folder in paths.items()}
    for s in paths:
        assert runs[s].keys() == trees[s].rank.keys()
    base = trees["kew4"]
    q = single(read(paths["kew4"] / "kew4.tsv.gz", "id", "q1"))
    assert all(0 <= float(x) <= 1 for x in q.values() if x)
    majority = {k for k,x in q.items() if k not in base.tip and k != base.root and x and float(x) > .5}
    links, full, states, blocked = {}, {}, {}, {}
    for s in PEERS:
        links[s], full[s] = join(runs["kew4"], runs[s])
        states[s] = projected(base, trees[s], links[s])
        blocked[s] = {k for k,x in states[s].items() if x == "conflict"} & majority
        print(s, "links, identical run sets, majority exclusions", len(links[s]), len(full[s]), len(blocked[s]))
    retained = majority - blocked["nuclear"] - blocked["chen"]
    print("majority, excluded by both, retained", len(majority), len(blocked["nuclear"] & blocked["chen"]), len(retained))
    print("retained shared with", Counter(tuple(s for s in PEERS if k in states[s]) for k in retained))
    internal = retained | {base.root}
    keep = internal | base.tip.keys()
    register = single(read(DATA/"reference/registry4.tsv.gz", "sample", "id"))
    assert register.keys() == base.rank.keys() and all(register.values())
    assert len(set(register.values())) == len(register)
    frozen = single((k, (uid,p,s)) for k,uid,p,s in read(GEN/"run_hierarchy.tsv.gz", "source","id","parent","sample"))
    assert keep == frozen.keys()
    assert len({uid for uid,p,s in frozen.values()}) == len(frozen)
    for k,(uid,p,s) in frozen.items():
        ancestor = base.parent[k]
        while ancestor and ancestor not in keep:
            ancestor = base.parent[ancestor]
        assert p == (frozen[ancestor][0] if ancestor else ""), k
        if k in base.tip:
            assert uid == s == register[base.tip[k]]
        else:
            lo, hi, n = base.bounds[k]
            payload = "\0".join(sorted(register[x] for x in base.samples[lo:hi+1]))
            assert not s and uid == "tbc" + sha256(payload.encode()).hexdigest()[:20]
    print("frozen IDs and parents OK", len(keep))
    status, exact = {}, {}
    for s in PEERS:
        status[s], exact[s] = scope(base, trees[s], full[s], internal)
        any_counts = base.intervals({x:trees[s].rank[y] for x,y in links[s].items()})
        none = {k for k,val in status[s].items() if val == "no_identical_set"}
        sizes = Counter(base.bounds[k][2] for k in exact[s])
        covered = {x for k in exact[s] for x in base.samples[base.bounds[k][0]:base.bounds[k][1]+1]}
        print(s, Counter(status[s].values()), "sizes", sorted(sizes.items()), "distinct tips", len(covered))
        print(s, "no full match yet some overlap / shared", len(none & any_counts.keys()), len(none & states[s].keys()))
    # Only now read the published date tree and test its membership directly.
    path = DATA/"dates/tree.tsv.gz"
    dates = Tree(path)
    assert dates.rank.keys() < trees["nuclear"].rank.keys()
    _, direct = scope(base, dates, full["nuclear"], internal)
    origin = single(read(path, "id", "source_node"))
    assert direct.keys() == exact["nuclear"].keys()
    assert {k:origin[d] for k,d in direct.items()} == exact["nuclear"]
    values = single((d,(a,b)) for d,a,b in read(path, "id", "age154","age247"))
    times = single((k,(a,b)) for k,a,b,x in read(GEN/"nuclear_ages.tsv.gz","id","age154","age247","status")
                   if x == "exact")
    assert all(values[d] == times[origin[d]] for d in direct.values())
    print("date membership and both age fields OK", len(direct))
    if compare:
        sys.path.insert(0, str(DATA.parent))
        from tibo.systematics.genetic import Genetic, inputs
        g = Genetic(*inputs())
        assert g.keep == keep and g.links == links and g.complete == full
        assert g.status == status and g.exact == exact
        for s in PEERS:
            assert {k:v[0] for k,v in g.probes[s].items()} == states[s]
        assert g.verify()
        print("Genetic and frozen hierarchy agree")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("run without -O")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--compare", action="store_true")
    audit(parser.parse_args().compare)

