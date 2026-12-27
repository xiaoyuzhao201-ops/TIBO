"""Independent local certificates for Kew-only refinements of G5. No tibo imports."""
from collections import Counter, defaultdict
from hashlib import sha256
from itertools import combinations
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parent))
from check_registered import aliases, normalize
from check_genetic import DATA, GEN, read, single, join
from check_materials import PEERS, keys


class Source:
    def __init__(self,path,tips=None):
        self.parent, self.children, self.tip = {}, defaultdict(list), {}
        for k,p,x in read(path,"id","parent","sample"):
            assert k and k not in self.parent
            self.parent[k] = p
            self.children[p].append(k)
            if x:
                self.tip[k] = tips[x] if tips else x
        self.root, = self.children[""]
        queue = [self.root]
        order = []
        while queue:
            k = queue.pop()
            order.append(k)
            kids = self.children[k]
            assert not kids if k in self.tip else len(kids)>=2
            queue.extend(kids)
        assert len(order) == len(self.parent)
        self.below = {}
        for k in reversed(order):
            self.below[k] = (frozenset([self.tip[k]]) if k in self.tip else
                             frozenset().union(*(self.below[v] for v in self.children[k])))
        self.tips = self.below[self.root]
        assert len(self.tips) == len(self.tip)
        self.edges = set(self.parent) - self.tip.keys() - {self.root}


def data():
    folders = {"kew4":DATA/"kew4", **{s:GEN for s in PEERS}}
    index,codes = aliases()
    refs = {}
    for s,folder in folders.items():
        path = folder/(s+"_samples.tsv.gz")
        refs[s] = normalize(keys(s,path),s,path,index,codes)
    register = single(read(DATA/"reference/registry4.tsv.gz","id","sample"))
    trees = {"kew4":Source(DATA/"registry/hierarchy.tsv.gz",register),
             **{s:Source(GEN/(s+".tsv.gz")) for s in PEERS}}
    gates, values = {},{}
    for s,t in trees.items():
        assert t.tips==refs[s].keys()
        if s=="kew4":
            gates[s] = t.edges
        else:
            field = {"nuclear":"q1","chen":"LPP","onekp":"lpp_percent"}[s]
            values[s] = {k:float(x) for k,x in read(GEN/(s+".tsv.gz"),"id",field) if x}
            gates[s] = {k for k,x in values[s].items()
                        if (x>.5 if s=="nuclear" else x>=(95 if s=="onekp" else .95))} & t.edges
    return trees,refs,gates,values,register


def units(refs,exact):
    graph = {(s,k):set() for s in refs for k in refs[s]}
    for a,b in combinations(refs,2):
        pairs = join(refs[a],refs[b])[int(exact)]
        for x,y in pairs.items():
            graph[a,x].add((b,y))
            graph[b,y].add((a,x))
    seen = set()
    mapped = {s:{} for s in refs}
    count = Counter()
    for root in graph:
        if root in seen:
            continue
        todo = [root]
        block = set()
        while todo:
            x = todo.pop()
            if x not in block:
                block.add(x)
                todo.extend(graph[x]-block)
        seen.update(block)
        assert len({s for s,x in block}) == len(block)
        assert all(graph[x]==block-{x} for x in block)
        if len(block)>1:
            shared = set.intersection(*(set(refs[s][k]) for s,k in block))
            assert shared and (not exact or all(refs[s][k]==shared for s,k in block))
        name = min(block)
        for s,x in block:
            mapped[s][x] = name
        count[len(block)] += 1
    print("exact", exact, "units",sum(count.values()), "sizes",dict(count))
    return mapped


def restrict(groups,domain):
    result = defaultdict(list)
    for k,group in groups.items():
        subset = group & domain
        if 1 < len(subset) < len(domain):
            result[subset].append(k)
    return result


def prune(trees,mapping,gates,screen):
    edges = {s:{k:frozenset(mapping[s][x] for x in tree.below[k])
                for k in (gates[s] if screen else tree.edges)} for s,tree in trees.items()}
    universe = {s:frozenset(t.values()) for s,t in mapping.items()}
    lost = defaultdict(set)
    collisions = 0
    for s,t in combinations(edges,2):
        common = universe[s] & universe[t]
        a,b = restrict(edges[s],common),restrict(edges[t],common)
        inverted = defaultdict(list)
        for y in b.keys()-a.keys():
            for x in y:
                inverted[x].append(y)
        # Shared clusters are laminar on either tree. Only private ones may cross.
        for x in a.keys()-b.keys():
            for y in {other for tip in x for other in inverted[tip]}:
                if not x<=y and not y<=x:
                    collisions += 1
                    lost[s].update(a[x])
                    lost[t].update(b[y])
    assert not lost["kew4"]
    print("screen",screen,"crossing pairs",collisions,"removed", {s:len(lost[s]) for s in PEERS})
    return {s:{k:v for k,v in table.items() if k not in lost[s]} for s,table in edges.items()}


def certify(base, mapping, edges):
    proof = defaultdict(dict)
    # For each G5 polytomy, a source representing every immediate child
    # can force a union of children by separating their representatives.
    set_units = {s:set(t.values()) for s,t in mapping.items()}
    for s in PEERS:
        reverse = {key:x for x,key in mapping["kew4"].items() if key in set_units[s]}
        selected = frozenset(reverse.values())
        projected = defaultdict(list)
        for k,units_here in edges[s].items():
            subset = frozenset(reverse[y] for y in units_here if y in reverse)
            if len(subset)>1:
                projected[subset].append(k)
        incident = defaultdict(list)
        for subset in projected:
            for r in subset:
                incident[r].append(subset)
        for p,kids in base.children.items():
            if not p or len(kids)<3:
                continue
            parts = [base.below[c] & selected for c in kids]
            if not all(parts):
                continue
            inside = frozenset().union(*parts)
            for x in {subset for r in parts for subset in incident[next(iter(r))] if subset < inside}:
                included = [c for c,r in zip(kids,parts) if r<=x]
                if len(included)<2 or len(included)>=len(kids):
                    continue
                group = frozenset().union(*(base.below[c] for c in included))
                assert (group & selected) == x
                proof[group][s] = (p,len(included),len(kids),len(x),sorted(projected[x]))
    return proof

class Witness:
    """Try counterfactual resolved triples; no enumeration of full alternative trees."""
    def __init__(self,edges,mapping):
        self.domain = frozenset(x for m in mapping.values() for x in m.values())
        self.paths = {}
        for s,table in edges.items():
            d = {x:[] for x in mapping[s].values()}
            for k,v in sorted(table.items(),key=lambda kv:-len(kv[1])):
                for x in v:
                    d[x].append(k)
            self.paths[s] = d
        self.clusters = []
        todo = [self.domain]
        while todo:
            current = todo.pop()
            self.clusters.append(current)
            parts = self.split(current, self.paths)
            assert len(parts)>1
            todo.extend(part for part in parts if len(part)>1)
        self.locations = defaultdict(list)
        for c in reversed(self.clusters):
            for x in c:
                self.locations[x].append(c)
        # Verify this is a feasible supertree before using its projections.
        for s in edges:
            covered = frozenset(mapping[s].values())
            assert set(edges[s].values()) <= {x & covered for x in self.clusters}
        back = {v:k for k,v in mapping["kew4"].items()}
        self.kew = {frozenset(back[x] for x in group if x in back) for group in self.clusters
                    if 1<len(group & back.keys())<len(back)}

    def split(self,current,active,extra=()):
        adjacency = defaultdict(set)
        for s in active:
            d = self.paths[s]
            tips = [x for x in current if x in d]
            if len(tips)<3:
                continue
            n = 0
            first = d[tips[0]]
            while n<len(first) and all(len(d[x])>n and d[x][n]==first[n] for x in tips):
                n += 1
            reps = {}
            for x in tips:
                if n<len(d[x]):
                    y = reps.setdefault(d[x][n],x)
                    if x!=y:
                        adjacency[x].add(y)
                        adjacency[y].add(x)
        if extra:
            x,y = extra
            adjacency[x].add(y)
            adjacency[y].add(x)
        left = set(current)
        parts = []
        while left:
            start=left.pop()
            stack=[start]
            component={start}
            while stack:
                x=stack.pop()
                for y in adjacency[x]:
                    if y in left:
                        stack.append(y)
                        component.add(y)
                        left.remove(y)
            parts.append(frozenset(component))
        return parts

    def alternative(self,x,z,y,active,omit):
        # Does a witness showing xz|y exist? Outside the witness MRCA
        # no split needs changing. Only recurse where all three remain.
        current = next(c for c in self.locations[x] if z in c and y in c) - omit
        while True:
            parts = self.split(current,active,(x,z))
            if len(parts)==1:
                return False
            current = next(c for c in parts if x in c)
            assert z in current
            if y not in current:
                return True

    def necessary(self,base,mapping,group,parent,peers,omit=frozenset()):
        active = ("kew4",)+tuple(peers)
        visible = set().union(*(self.paths[s].keys() for s in peers))
        inside,outside = [],[]
        for child in base.children[parent]:
            tip = mapping["kew4"][min(base.below[child])]
            if not any(mapping["kew4"][x] in visible for x in base.below[child]):
                return False
            (inside if base.below[child]<=group else outside).append(tip)
        assert len(inside)>=2 and outside
        x = inside[0]
        for z in outside:
            for y in inside[1:]:
                if self.alternative(x,z,y,active,omit) or self.alternative(y,z,x,active,omit):
                    return False
        return True


def upper(base,mapping,possible):
    # A G5 child with no matched descendants can be moved at will within
    # its parent, without changing the projection onto any other study.
    represented = set().union(*(mapping[s].values() for s in PEERS))
    covered = frozenset(x for x,z in mapping["kew4"].items() if z in represented)
    parents = {x:[] for x in base.tips}
    for k in sorted(base.edges | {base.root}, key=lambda k:len(base.below[k])):
        for x in base.below[k]:
            parents[x].append(k)
    eligible = {}
    for x in possible:
        p = next(k for k in parents[next(iter(x))] if x<=base.below[k])
        kids = base.children[p]
        assert len(kids)>2 and base.below[p]!=x and all(base.below[c]<=x or base.below[c].isdisjoint(x) for c in kids)
        if all(not base.below[c].isdisjoint(covered) for c in kids):
            eligible[x] = p
    return eligible

def bridges(witness,mapping,base,possible,extra,refs):
    # Private tips impose no extra constraints on the other sources. Removing
    # a unit from all profiles is equivalent here to making its copies private.
    visible = set(mapping["kew4"].values())
    hidden = defaultdict(list)
    for s in PEERS:
        for sample,u in mapping[s].items():
            if u not in visible:
                hidden[u].append((s,sample))
    shared = [u for u,v in hidden.items() if len(v)>1]
    print("non-Kew shared units by source count",Counter(len(hidden[u]) for u in shared))
    for x in sorted(extra,key=len):
        p = possible[x]
        kids = sorted(base.children[p],key=lambda c:(not base.below[c]<=x,min(base.below[c])))
        print("joint group size",len(x),"children", [len(base.below[c]) for c in kids])
        for s in ("nuclear","onekp"):
            print(s,"represented", [sum(mapping["kew4"][y] in witness.paths[s] for y in base.below[c]) for c in kids])
        all_hidden = frozenset(shared)
        if witness.necessary(base,mapping,x,p,PEERS,all_hidden):
            continue
        keep_blocks = [shared]
        singles = set()
        while keep_blocks:
            block = keep_blocks.pop()
            if not witness.necessary(base,mapping,x,p,PEERS,all_hidden.difference(block)):
                continue
            if len(block)==1:
                singles.add(block[0])
                members = hidden[block[0]]
                print("sufficient single hidden link",len(x),members,[sorted(refs[s][v]) for s,v in members])
            else:
                mid = len(block)//2
                keep_blocks.extend([block[:mid],block[mid:]])
        print("necessary with all singly sufficient links detached",len(x),
              witness.necessary(base,mapping,x,p,PEERS,singles))
        stack = [shared]
        while stack:
            block = stack.pop()
            if witness.necessary(base,mapping,x,p,PEERS,frozenset(block)):
                continue  # Relaxing fewer equalities cannot make it optional.
            if len(block)==1:
                members = hidden[block[0]]
                print("single-unit dependence",len(x),members,[sorted(refs[s][v]) for s,v in members])
            else:
                if block is shared:
                    print("not necessary with unseen units detached",len(x))
                mid = len(block)//2
                stack.extend([block[:mid],block[mid:]])


def reconstruct():
    trees,refs,gates,values,register = data()
    base = trees["kew4"]
    old = {base.below[k] for k in base.edges}
    all_cases = []
    certificates = []
    minimal = {}
    distances = {}
    for exact in (True,False):
        mapping = units(refs,exact)
        for screen in (True,False):
            edges = prune(trees,mapping,gates,screen)
            direct = certify(base,mapping,edges)
            witness = Witness(edges,mapping)
            assert old <= witness.kew
            candidates = witness.kew-old
            possible = upper(base,mapping,candidates)
            assert direct.keys()<=possible.keys()
            extra = {x for x in possible.keys()-direct.keys()
                     if witness.necessary(base,mapping,x,possible[x],PEERS)}
            necessary = set(direct)|extra
            print("witness / covered / single-source / joint-only / necessary:",
                  len(candidates),len(possible),len(direct),len(extra),len(necessary))
            all_cases.append(necessary)
            certificates.append(direct)
            if exact and screen:
                bridges(witness,mapping,base,possible,extra,refs)
                for x in necessary:
                    reasons = {(s,) for s in direct.get(x,{})}
                    for size in (1,2):
                        for p in combinations(PEERS,size):
                            if any(set(h)<=set(p) for h in reasons):
                                continue
                            if witness.necessary(base,mapping,x,possible[x],p):
                                reasons.add(p)
                    minimal[x] = reasons or {PEERS}
                    distances[x] = (possible[x],len(base.children[possible[x]]),
                                    sum(base.below[c]<=x for c in base.children[possible[x]]))
    required = set.intersection(*all_cases)
    print("union / intersection / direct throughout",len(set.union(*all_cases)),len(required),
          len(set.intersection(*(set(d) for d in certificates))))
    print("minimal screened exact sources",Counter(tuple(sorted(minimal[x])) for x in required))
    return base,old,required,minimal,distances,certificates,values,register


def audit():
    base,old,required,minimal,distances,certificates,values,register = reconstruct()
    path = DATA/"synthesis"
    frozen = Source(path/"hierarchy.tsv.gz",register)
    rawpath = DATA/"kew4/kew4.tsv.gz"
    raw = Source(rawpath)
    assert raw.tips == frozen.tips == base.tips
    assert {frozen.below[k] for k in frozen.edges} == old|required
    source = single(read(path/"hierarchy.tsv.gz","id","source"))
    original = {raw.below[k]:k for k in raw.parent}
    q = single(read(rawpath,"id","q1"))
    qnum = {k:float(v) for k,v in q.items() if v}
    registry = {v:k for k,v in register.items()}
    for k,members in frozen.below.items():
        if k in frozen.tip:
            assert registry[frozen.tip[k]]==k
        else:
            text = "\0".join(sorted(registry[x] for x in members))
            assert k == "tbc"+sha256(text.encode()).hexdigest()[:20]
        assert source[k] == original.get(members,"syn-"+k[3:])
    fields = ("id","node","tips","retained","treatments","in_g5","g5_tips","source_node","source_status",
              "source_q1","crossings","highest_opposing_q1","opposing","minimum_sources","members")
    rows = list(read(path/"additions.tsv",*fields))
    assert len(rows)==len(required)==len({r[0] for r in rows})
    assert {frozen.below[r[0]] for r in rows} == required
    crossed, rawlow, counter, inside_n = set(),[],Counter(),[]
    for row in rows:
        r = dict(zip(fields,row))
        k = r["id"]
        x = frozen.below[k]
        p,m,j = distances[x]
        assert r["node"] == source[k] and len(x)==int(r["tips"]) and r["retained"]=="1"
        assert set(r["treatments"].split(","))=={"screen_exact","screen_overlap","raw_exact","raw_overlap"}
        assert x==set(r["members"].split(",")) and r["in_g5"]==original[base.below[p]]
        assert int(r["g5_tips"])==len(base.below[p])
        assert r["source_node"]==original.get(x,"") and r["source_q1"]==q.get(original.get(x),"")
        assert {tuple(v.split("+")) for v in r["minimum_sources"].split(",")} == minimal[x]
        opposing = {v for v in raw.edges if not x.isdisjoint(raw.below[v])
                    and not x<=raw.below[v] and not raw.below[v]<=x}
        assert sorted(opposing)==sorted(filter(None,r["opposing"].split(",")))
        assert int(r["crossings"]) == len(opposing)
        if x in original:
            assert r["source_status"]=="no_majority" and qnum[original[x]]<=.5 and not opposing
            rawlow.append(qnum[original[x]])
        else:
            assert r["source_status"]=="different_group" and opposing
        highest = max((qnum[v] for v in opposing if v in qnum), default=None)
        assert highest == (float(r["highest_opposing_q1"]) if r["highest_opposing_q1"] else None)
        if highest and highest>.5:
            crossed.update(v for v in opposing if qnum.get(v,0)>.5)
        counter["opposed by majority" if highest and highest>.5 else r["source_status"]] += 1
        inside_n.append((len(x),int(r["crossings"]),highest or 0,r["node"]))
        if x not in certificates[0]:
            print("joint",source[k],"target/total children",j,m,"q1",r["source_q1"])
    print("original membership",counter,"low-q1 range",min(rawlow),max(rawlow))
    print("crossed distinct original majority branches", len(crossed))
    print("largest opposing q1",max(inside_n,key=lambda r:r[2]), "most crossings",max(inside_n,key=lambda r:r[1]))
    peer_tips = {s:Source(GEN/(s+".tsv.gz")) for s in PEERS}
    exact_sets = set()
    for s in PEERS:
        records = [certificates[0][x][s] for x in required if s in certificates[0].get(x,{})]
        matches = {x for x in required if s in certificates[0].get(x,{})
                   for p,j,m,n,chain in [certificates[0][x][s]]
                   if len(x)==n and any(len(taxon_group)==n for taxon_group in
                                        (peer_tips[s].below[v] for v in chain))}
        exact_sets.update(matches)
        levels = [values[s][k] for _,_,_,_,chain in records for k in chain]
        counts = Counter("partial" if n<len(x) else "full" for x in required
                         if s in certificates[0].get(x,{}) for n in [certificates[0][x][s][3]])
        print(s,len(records),"source paths / lengths",counts,Counter(len(r[-1]) for r in records),
              "identical samples",len(matches),"raw source support range", min(levels),max(levels))
    print("full endpoint agreement in at least one direct certificate",len(exact_sets))
    print("verified",len(frozen.parent),"frozen nodes;",len(rows),"necessary additions")


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("run without -O")
    audit()

