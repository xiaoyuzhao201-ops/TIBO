"""Independent G10 insertion-envelope audit. Offline, read-only, standard library."""
import argparse
from collections import Counter, defaultdict
import csv
import gzip
from hashlib import sha256
from itertools import combinations
import json
import os
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
STUDIES = ("nuclear", "chen", "onekp", "kew4")
PANELS = {"chen": ("chen", "chen50"), "onekp": ("onekp", "onekpraw"),
          "nuclear": ("z24raw", "z24cut", "z24retained", "z24")}
PRIMARY = ("z24", "onekp", "chen")
FIELDS = ("primary", "shared", "all_fits", "core", "hull")


def require(ok, message):
    if not ok:
        raise ValueError(message)


def rows(path):
    with (gzip.open if path.suffix == ".gz" else open)(path, "rt", encoding="utf8", newline="") as f:
        yield from csv.DictReader(f, delimiter="\t")


def keyed(path, field):
    table = {}
    for row in rows(path):
        v = row[field]
        require(v and v not in table, f"{path}: repeated or blank {field}={v}")
        table[v] = row
    return table


def digest(keys):
    return sha256("\0".join(sorted(keys)).encode()).hexdigest()[:20]


def parse(text):
    answer = set()
    prev = 0
    for interval in text.split(",") if text else ():
        terms = list(map(int, interval.split("-")))
        start, end = terms[0], terms[-1]
        require(len(terms) <= 2 and prev < start <= end <= 40949, f"bad range {interval}")
        answer.update(range(start, end+1))
        prev = end
    return answer


def registry():
    units = keyed(DATA/"extent/units.tsv.gz", "sample")
    by_study = {s:{} for s in STUDIES}
    permanent = {}
    for r in rows(DATA/"extent/roster.tsv.gz"):
        study, sample, unit, record = r["genealogy"].removeprefix("gen."), r["sample"], r["unit"], r["record"]
        require(sample not in by_study[study] and record not in permanent, "duplicate record")
        require(units[unit][study] == sample, "different roster and unit assignments")
        by_study[study][sample] = (unit,record)
        permanent[record] = unit
    require((len(units),len(permanent))==(22729,30770), "universe drift")
    for u,r in units.items():
        members = [by_study[s][r[s]][1] for s in STUDIES if r[s]]
        require(sorted(members)==r["materials"].split(",") and u=="tbu"+digest(members), u)
    return units, by_study


class Tree:
    def __init__(self, path):
        self.kids = defaultdict(list)
        self.leaf, self.parent, self.tip = {}, {}, {}
        for r in rows(path):
            v, p, s = r["id"], r["parent"], r["sample"]
            require(v and v not in self.parent, "duplicate vertex")
            self.kids[p].append(v)
            self.parent[v] = p
            if s:
                require(s not in self.leaf, "duplicate terminal")
                self.leaf[s] = v
                self.tip[v] = s
        self.root, = self.kids[""]
        self.order, self.samples, self.first, self.pos = [], [], {}, {}
        stack = [self.root]
        while stack:
            v = stack.pop()
            self.first[v] = len(self.samples)
            self.order.append(v)
            self.pos[v] = len(self.order)
            if v in self.tip:
                require(not self.kids[v], "terminal with children")
                self.samples.append(self.tip[v])
            else:
                require(len(self.kids[v])>=2, "bad branching")
                stack.extend(reversed(self.kids[v]))
        require(len(self.order)==len(self.parent), "cycle or orphan")
        self.end, self.last = {}, {}
        for v in reversed(self.order):
            self.end[v] = self.end[self.kids[v][-1]] if self.kids[v] else self.pos[v]
            self.last[v] = self.last[self.kids[v][-1]] if self.kids[v] else self.first[v]+1

    def projected(self, present):
        """Compare by bottom-up counts on source branches above the selected leaves."""
        n = len(present)
        if n < 2:
            return ("singleton" if n else "unseen"), n, "", ""
        if n == len(self.samples):
            return "no_context", n, "", ""
        # Follow one leaf to the first ancestor with all n members, then
        # count hits in each direct child. A partially occupied child crosses.
        indices = [self.first[self.leaf[s]] for s in present]
        lo, hi = min(indices), max(indices)
        v = self.leaf[self.samples[lo]]
        while self.last[v] <= hi:
            v = self.parent[v]
        if self.last[v]-self.first[v] == n:
            return "same", n, v, ""
        for c in self.kids[v]:
            hits = sum(self.first[c]<=i<self.last[c] for i in indices)
            if 0 < hits < self.last[c]-self.first[c]:
                return "crossing", n, v, c
        return "unresolved", n, v, ""


def projection(tree, shared, folder, study):
    """Restrict the anchor to the shared leaves. Branch vertices survive iff both sides present."""
    count = {}
    keep = {}
    for v in reversed(tree.order):
        if v in tree.tip:
            count[v] = int(tree.tip[v] in shared)
            keep[v] = bool(count[v])
        else:
            require(len(tree.kids[v])==2, "nonbinary anchor")
            l,r = tree.kids[v]
            count[v] = count[l]+count[r]
            keep[v] = bool(count[l] and count[r])
    projected = [v for v in tree.order if keep[v]]
    require(len(projected)==2*len(shared)-1, "projected coverage")
    serial = {v:i for i,v in enumerate(projected,1)}
    tipno = {s:i for i,s in enumerate((s for s in tree.samples if s in shared),1)}
    reported = list(rows(folder/f"{study}-tree.tsv"))
    for v,r in zip(projected,reported,strict=True):
        p = tree.parent[v]
        while p and not keep[p]:
            p = tree.parent[p]
        target = (serial[v],serial.get(p,0),tipno.get(tree.tip.get(v),0),v,tree.tip.get(v,""))
        require(tuple(map(str,target))==tuple(r[k] for k in ("edge","parent","tip","node","sample")), (v,r,target))
    # For every genuine projected fork or leaf walk up to (but not through)
    # the next survivor. All off-path empty side subtrees go to the same edge.
    inverse = defaultdict(set)
    for v in projected:
        x = v
        group = inverse[serial[v]]
        group.add(tree.pos[x])
        while tree.parent[x] and not keep[tree.parent[x]]:
            p = tree.parent[x]
            group.add(tree.pos[p])
            for c in tree.kids[p]:
                if c != x:
                    require(count[c]==0, "lost shared side")
                    group.update(range(tree.pos[c],tree.end[c]+1))
            x = p
    require(sum(map(len,inverse.values()))==len(tree.order), "inverse partition size")
    for v,r in zip(tree.order,rows(folder/f"{study}-positions.tsv.gz"),strict=True):
        require(v==r["node"] and tree.pos[v] in inverse[int(r["edge"])], f"inverse mismatch {study} {v}")
    print(study,"shared",len(shared),"edges",len(inverse),"stem inverse",len(inverse[1]),
          "largest",max(map(len,inverse.values())),"singletons",sum(len(s)==1 for s in inverse.values()))
    return inverse, tipno


def score(r, inverse, tree):
    names = ("optima","normalized","normalized_bound","even","odd","union","intersection")
    projected = {k:parse(r[k]) for k in names}
    require(projected["normalized"]<=projected["normalized_bound"], "normalized bound")
    best = projected["optima"]
    deletions = {}
    for item in filter(None,r["omissions"].split(";")):
        gene, coords = item.split("=")
        require(gene and gene not in deletions, "duplicated omission")
        deletions[gene] = parse(coords)
        require(deletions[gene] and deletions[gene]!=best, "invalid change")
    valid = int(r["valid"])
    require(len(deletions)==int(r["changed"])<=valid and
            sum(not (x&best) for x in deletions.values())==int(r["disjoint"]), "omission count")
    flags = dict(unique_projected=len(best)==1, fixed_deletion=not deletions,
                 agrees_half=best==projected["even"]==projected["odd"],
                 agrees_normalized=best==projected["normalized"], agrees_bound=best==projected["normalized_bound"])
    require(all(str(int(v))==r[k] for k,v in flags.items()), ("flags",r["panel"],r["sample"]))
    tested = list(deletions.values()) + ([best] if valid>len(deletions) else [])
    require(tested and projected["union"]==set.union(*tested) and
            projected["intersection"]==set.intersection(*tested), "omission envelope")
    expanded = {}
    for k, edges in projected.items():
        require(edges <= inverse.keys(), "unknown projected position")
        full = set().union(*(inverse[x] for x in edges))
        require(len(full)==int(r[k+"_positions"]) and len(edges)==int(r[k+"_edges"]), "reported inverse size")
        expanded[k] = full
    require(all(expanded[k] for k in names[:5]), "empty fit")
    require(r["exact_position"]==(tree.order[next(iter(expanded["optima"]))-1]
            if len(expanded["optima"])==1 else ""), "reported exact position")
    # All multiversion unions and intersections include the original optimum;
    # reintroducing repeated unchanged leave-one-out results is unnecessary.
    basic = [expanded[k] for k in ("optima","normalized","even","odd")]
    return expanded["optima"],set.union(*basic, expanded["union"]),set.intersection(*basic,expanded["intersection"])


def domains(tree, units, by_study, folder, check_path):
    reference = keyed(check_path, "unit")
    extras = {u for u,r in units.items() if not r["kew4"]}
    require(len(extras)==2254 and extras==reference.keys(), "missing queries")
    per_unit = defaultdict(dict)
    diagnostics = Counter()
    for study,panels in PANELS.items():
        shared = {r["kew4"] for r in units.values() if r[study] and r["kew4"]}
        inverse, tipno = projection(tree,shared,folder,study)
        roster = keyed(folder/f"{study}-registry.tsv","sample")
        require(roster.keys()==by_study[study].keys(), "panel roster")
        offsets = {"nuclear":12, "chen":4, "onekp":486}
        extra = {}
        for sample,r in roster.items():
            u,record = by_study[study][sample]
            anchor = units[u]["kew4"]
            require((r["record"],r["unit"],r["anchor"])==(record,u,anchor), "registration mismatch")
            if not anchor:
                extra[sample] = r["query"]
            local = tipno[anchor] if anchor else len(shared)+offsets[study]+int(r["query"])
            require(local==int(r["local"]) and bool(anchor)!=bool(r["query"]), "local coordinate")
        require(sorted(map(int,extra.values()))==list(range(1,len(extra)+1)), "query coverage")
        for panel in panels:
            seen = set()
            for r in rows(folder/f"{panel}.tsv"):
                s = r["sample"]
                u,record = by_study[study][s]
                require(s not in seen and r["panel"]==panel and r["query"]==extra[s]
                        and r["record"]==record and r["unit"]==u, "panel query")
                seen.add(s)
                per_unit[u][panel] = score(r,inverse,tree)
                diagnostics["rows"] += 1
                diagnostics["unique_projected"] += int(r["unique_projected"])
                diagnostics["unique_original"] += bool(r["exact_position"])
                diagnostics["refined"] += parse(r["normalized"])<parse(r["normalized_bound"])
                diagnostics["stem_in_hull"] += 1 in per_unit[u][panel][1]
            require(seen==extra.keys(), "missing scores")
    result = {}
    stats = Counter()
    for u in sorted(extras):
        parts = per_unit.pop(u)
        main = [k for k in PRIMARY if k in parts]
        names = [k for panels in PANELS.values() for k in panels if k in parts]
        all_main = [parts[k][0] for k in main]
        d = dict(primary=set.union(*all_main),shared=set.intersection(*all_main),
                 all_fits=set.union(*(v[0] for v in parts.values())),
                 hull=set.union(*(v[1] for v in parts.values())),core=set.intersection(*(v[2] for v in parts.values())))
        row = reference[u]
        require(main==row["studies"].split(",") and names==row["panels"].split(","), "treatment order")
        for k in FIELDS:
            require(len(d[k])==int(row[k+"_n"]) and d[k]==parse(row[k]), (u,k))
        only = tree.order[next(iter(d["hull"]))-1] if len(d["hull"])==1 else ""
        require(row["fixed_position"]==only, "reported hull singleton")
        tags = [len(main), len(d["shared"])==0, len(d["core"])==0, bool(only)]
        stats[tuple(tags)] += 1
        result[u]=d
    print("all panels",dict(diagnostics))
    print("source count, empty shared, empty core, singleton hull", sorted(stats.items()))
    for k in FIELDS:
        sizes=[len(d[k]) for d in result.values()]
        print(k,"empty",sizes.count(0),"singleton",sizes.count(1),"size",sum(sizes),"maximum",max(sizes))
    return result


def basis(tree, path, roster):
    basis_rows = keyed(path, "source")
    require(set(tree.tip) | {tree.root} <= basis_rows.keys() <= tree.parent.keys(), "anchor coverage")
    require(set(tree.samples)==roster.keys(), "anchor roster")
    keys = {}
    for v in tree.order:
        if v not in basis_rows:
            continue
        r = basis_rows[v]
        p = tree.parent[v]
        while p and p not in keys:
            p = tree.parent[p]
        records = [roster[s][1] for s in tree.samples[tree.first[v]:tree.last[v]]]
        tip = records[0] if len(records)==1 else ""
        keys[v] = tip or "tbc"+digest(records)
        require((keys[v],keys.get(p,""),tip)==(r["id"],r["parent"],r["sample"]), ("hierarchy", v))
    require(len(set(keys.values()))==len(keys), "nonunique basis")
    return keys


def previous(units):
    tree = Tree(DATA/"extent/hierarchy.tsv.gz")
    require(tree.leaf.keys()==units.keys(), "previous coverage")
    keys = set()
    for v in tree.order:
        if v not in tree.tip:
            group = tree.samples[tree.first[v]:tree.last[v]]
            require(v=="tbg"+digest(m for u in group for m in units[u]["materials"].split(",")), v)
            if v!=tree.root:
                keys.add(v)
    return keys


class Suffix:
    """Fenwick tree with reversed coordinates and XOR point updates."""
    def __init__(self, n):
        self.n = n
        self.data = [0]*(n+1)

    def flip(self, pos, bit):
        j = self.n+1-pos
        while j<=self.n:
            self.data[j] ^= bit
            j += j & -j

    def get(self, start):
        j = self.n+1-start
        mask = 0
        while j:
            mask ^= self.data[j]
            j -= j & -j
        return mask


def sweep(tree, keys, domains, archive, *, bounds=None):
    # At right endpoint b, each query keeps a mark at the last hit <= b.
    # As soon as all its hits have been seen, it also marks its first hit.
    n = len(tree.order)
    possible, forced = Suffix(n), Suffix(n)
    compare = bounds if bounds is not None else (archive/'solution-bounds.tsv.gz' if archive else None)
    bounds = [(min(d),max(d)) for d in domains]
    previous_hit = {}
    events, closing = defaultdict(list), defaultdict(list)
    if compare:
        checks = keyed(compare, "node")
        require(checks.keys()==tree.parent.keys(), "mask coverage")
    if archive:
        anchors = keyed(archive/"anchors.tsv.gz","anchor")
        require(anchors.keys()==keys.keys(),"anchor coverage")
    for v in tree.order:
        closing[tree.end[v]].append(v)
    for j,positions in enumerate(domains):
        require(positions and 1<=min(positions)<=max(positions)<=n, "empty or invalid domain")
        for p in positions:
            events[p].append(j)
    for b in range(1,n+1):
        for j in events.get(b,()):
            bit = 1<<j
            if j in previous_hit:
                possible.flip(previous_hit[j],bit)
            previous_hit[j] = b
            possible.flip(b,bit)
            if b==bounds[j][1]:
                forced.flip(bounds[j][0],bit)
        for v in closing.get(b,()):
            options = {}
            masks = []
            for side,start in (("D",tree.pos[v]+1),("I",tree.pos[v])):
                can, must = possible.get(start),forced.get(start)
                require(not must & ~can, "inconsistent bounds")
                masks.extend((must,can))
                if can==must:
                    options[can] = options.get(can,"")+side
            if compare:
                d,e,i,j = masks
                expected = dict(node=v,screened=keys.get(v,""),strict_min=d.bit_count(),strict_max=e.bit_count(),
                                incl_min=i.bit_count(),incl_max=j.bit_count(),d_min=hex(d),d_max=hex(e),
                                i_min=hex(i),i_max=hex(j))
                require(checks.pop(v)=={k:str(x) for k,x in expected.items()},("bounds",v))
            if v not in keys:
                continue
            if archive:
                expected = dict(anchor=v,anchor_id=keys[v],anchors=tree.last[v]-tree.first[v],
                                distinct_images=len(options),universal=",".join(map(hex,options)),
                                priority=";".join(options.values()),max_crossings_d=(e^d).bit_count(),
                                max_crossings_i=(j^i).bit_count())
                require(anchors.pop(v)=={k:str(x) for k,x in expected.items()},("endpoint",v))
            for mask,tag in options.items():
                if v in tree.tip and mask==0:
                    continue
                additions = []
                while mask:
                    bit = mask & -mask
                    additions.append(bit.bit_length()-1)
                    mask ^= bit
                yield v,tag,additions


def audit(tree, keys, units, roster, choices, peers, old, field, folder):
    path = folder/(field+"-decisions.tsv.gz")
    reference = keyed(path,"id")
    queries = sorted(choices)
    stats = Counter()
    statuses = {s:Counter() for s in STUDIES}
    vetoes = []
    archive = folder if field=="hull" else None
    chains = {u:[] for u in units}
    nodes = {u:dict(id=u,sample=u,units=1,occurrences=len(r["materials"].split(",")),anchor="",endpoint="")
             for u,r in units.items()}
    for v,tag,indices in sweep(tree,keys,[choices[q][field] for q in queries],archive):
        base = [roster[s][0] for s in tree.samples[tree.first[v]:tree.last[v]]]
        group = base+[queries[i] for i in indices]
        members = [m for u in group for m in units[u]["materials"].split(",")]
        gid = "tbg"+digest(members)
        result = dict(id=gid,anchor=v,anchor_id=keys[v],anchors=len(base),additions=len(indices),
                      units=len(group),occurrences=len(members),endpoint=tag,previous=int(gid in old))
        veto = False
        for study,peer in peers.items():
            present = [units[u][study] for u in group if units[u][study]]
            status,n,lca,mixed = peer.projected(present)
            statuses[study][status] += 1
            if status=="crossing" and study!="kew4":
                veto = True
                vetoes.append((v,study,mixed,present,base))
            result.update({study:status,study+"_tips":n,study+"_mrca":lca,study+"_crossing":mixed})
        result["decision"] = "root" if len(group)==len(units) else "peer_crossing" if veto else "retained"
        actual = reference.pop(gid)
        require({k:str(x) for k,x in result.items()}==actual, (gid,actual,result))
        if not veto:
            nodes[gid] = dict(id=gid,sample="",units=len(group),occurrences=len(members),anchor=v,endpoint=tag)
            for u in group:
                chains[u].append(gid)
            if result["decision"]=="retained":
                stats["with_queries"] += bool(indices)
                stats["extended"] += len(base)==1
                stats["old"] += gid in old
        stats[tag] += 1
        stats[result["decision"]] += 1
        stats["previous"] += result["previous"]
        stats["single_anchor"] += len(base)==1
        stats["rows"] += 1
    require(not reference, "extra preview rows")
    print(field,dict(stats))
    for s in STUDIES:
        print(s,dict(statuses[s]))
    # Each unit lists all its containing groups. Consecutive entries in the
    # size-ordered chain must yield the same parent from every descendant.
    for u,chain in chains.items():
        ordered = [u]+sorted(chain,key=lambda g:nodes[g]["units"])
        require(nodes[ordered[-1]]["units"]==len(units),"root coverage")
        for child,parent in zip(ordered,ordered[1:]+[""]):
            require(not parent or nodes[child]["units"]<nodes[parent]["units"],"nonnested groups")
            require(nodes[child].setdefault("parent",parent)==parent,"two parents")
    fans = Counter(r["parent"] for r in nodes.values() if r["parent"])
    require(min(fans.values())>=2 and len(fans)==len(nodes)-len(units),"nonbranching node")
    if archive:
        table = keyed(folder/"hierarchy.tsv.gz","id")
        require(table.keys()==nodes.keys(),"hierarchy coverage")
        for v,r in nodes.items():
            require(table[v]=={k:str(x) for k,x in r.items()},("hierarchy row",v))
    summary = dict(treatment=field,candidates=stats["rows"]-1,retained=stats["retained"],
                   omitted_crossing=stats["peer_crossing"],with_queries=stats["with_queries"],
                   terminal_extensions=stats["extended"],shared_g8=stats["old"],
                   new_vs_g8=stats["retained"]-stats["old"],nodes=len(nodes),
                   multifurcations=sum(n>2 for n in fans.values()),largest_fan=max(fans.values()))
    return vetoes,summary,set(nodes)-units.keys()


def diagnostics(units,roster,choices,peers,vetoes):
    # Raw published labels, no normalization or changes to the registry.
    labels = {}
    by_name = defaultdict(set)
    for s in STUDIES:
        folder = DATA/("kew4" if s=="kew4" else "genetic")
        labels[s] = {k:r["scientific_name"] for k,r in keyed(folder/(s+"_samples.tsv.gz"),"sample").items()}
        require(labels[s].keys()==roster[s].keys(), "metadata mismatch")
        for sample,name in labels[s].items():
            if name:
                by_name[name].add(roster[s][sample][0])
    repeats = [us for us in by_name.values() if len(us)>1]
    print("names shared among units",len(repeats),"across anchor/query",
          sum(any(u in choices for u in us) and any(u not in choices for u in us) for us in repeats))
    patterns = Counter()
    pairs = Counter()
    for u in sorted(units):
        r = units[u]
        names = {s:labels[s][r[s]] for s in STUDIES if r[s]}
        if len(names)<2:
            continue
        kind = "anchor" if u not in choices else "disjoint" if not choices[u]["shared"] else "overlap"
        agreement = "missing" if not all(names.values()) else "different" if len(set(names.values()))>1 else "equal"
        patterns[kind,agreement] += 1
        for a,b in combinations(names,2):
            pairs[a,b,names[a]==names[b]] += 1
        if kind=="disjoint" or (kind=="overlap" and agreement=="different" and patterns[kind,agreement]==1):
            print(kind,u,[(r[s],name) for s,name in names.items()])
    print("labels",sorted(patterns.items()),sorted(pairs.items()))
    for v,s,mixed,present,base in vetoes:
        peer = peers[s]
        # Detect partial overlap directly on all original source clades after
        # removal of nonanchor taxa, retaining their full anchor complement.
        active = {sample for sample,(u,_) in roster[s].items() if u not in choices}
        subset = {units[u][s] for u in base if units[u][s]}
        require(subset==active.intersection(present), "pruned projection")
        cross = False
        for w in peer.order:
            below = active.intersection(peer.samples[peer.first[w]:peer.last[w]])
            if below & subset and below-subset and subset-below:
                cross = True
                break
        side = set(peer.samples[peer.first[mixed]:peer.last[mixed]])
        group = set(present)
        witness = [min(side & group),min(side-group),min(group-side)]
        print("veto",v,s,"anchor tips",len(subset),"anchor crossing",cross,
              [(x,labels[s][x], "added" if roster[s][x][0] in choices else "anchor") for x in witness])


def main():
    if hasattr(os,"nice"):
        os.nice(max(0,19-os.nice(0)))
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--positions",type=Path,default=DATA/"positions/g10")
    ap.add_argument("--candidate",type=Path,default=DATA/"inference/scores/candidate.tsv.gz")
    ap.add_argument("--hierarchy",type=Path,default=DATA/"inference/hierarchy.tsv.gz")
    frozen = DATA/"extensions/g10"
    ap.add_argument("--archive",type=Path,default=frozen if frozen.exists() else ROOT/".work/insert/ext10")
    args = ap.parse_args()
    units,roster = registry()
    tree = Tree(args.candidate)
    keys = basis(tree,args.hierarchy,roster["kew4"])
    old = previous(units)
    for study,panels in PANELS.items():
        for panel in panels:
            info = json.loads((args.positions/(panel+".json")).read_text())
            require(info["panel"]==panel and info["reference"]==study, panel)
            for key,path in (("materials",DATA/"extent/roster.tsv.gz"),("reference_tree",args.candidate),
                             ("membership",args.positions/(study+"-registry.tsv"))):
                require(info[key]==sha256(path.read_bytes()).hexdigest(), (panel,key))
    choices = domains(tree,units,roster,args.positions,args.archive/"solution-choices.tsv.gz")
    peers = {}
    for s in STUDIES:
        folder = DATA/("kew4" if s=="kew4" else "genetic")
        peers[s] = Tree(folder/(s+".tsv.gz"))
        require(peers[s].leaf.keys()==roster[s].keys(), "study coverage")
    summaries = []
    prior = None
    for field in ("primary","all_fits","hull"):
        vetoes,summary,ids = audit(tree,keys,units,roster["kew4"],choices,peers,old,field,args.archive)
        require(prior is None or ids<=prior, "nonmonotone retained groups")
        prior = ids
        summaries.append(summary)
    ds = list(choices.values())
    solution = dict(label="solution",anchor=sha256(args.candidate.read_bytes()).hexdigest(),
                    units=len(ds),observations=sum(bool(units[u][s]) for u in choices for s in STUDIES),
                    primary_unique=sum(len(d["primary"])==1 for d in ds),
                    disagree_primary=sum(not d["shared"] for d in ds),
                    common_to_all=sum(bool(d["core"]) for d in ds),
                    unique_common_to_all=sum(len(d["core"])==1 for d in ds),
                    fixed=sum(len(d["hull"])==1 for d in ds),
                    widen_processing=sum(d["primary"]<d["all_fits"] for d in ds),
                    widen_perturbations=sum(d["all_fits"]<d["hull"] for d in ds),
                    total_positions=sum(len(d["hull"]) for d in ds),largest_range=max(len(d["hull"]) for d in ds))
    expected = dict(method="edge-domain-1",anchor_series=10,hierarchy=sha256(args.hierarchy.read_bytes()).hexdigest(),
                    terminal_order="unit_id_ascending",unit_table=sha256((DATA/"extent/units.tsv.gz").read_bytes()).hexdigest(),
                    representatives=[solution],sampled_units=len(units),observations=sum(map(len,roster.values())),
                    anchor_nodes=len(keys),treatments=summaries)
    require(json.loads((args.archive/"summary.json").read_text())==expected,("summary",expected))
    diagnostics(units,roster,choices,peers,vetoes)
    print("OK")


if __name__=="__main__":
    main()
