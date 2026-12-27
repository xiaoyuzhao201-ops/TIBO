"""All compatible positions of unpaired source tips on G4 or G5, using normalized genetic identifiers.

Each placement is marginal in one source tree. A node denotes an unresolved attachment
which may require a refinement. Its incident edges are separate, more specific hypotheses.
See docs/research/40-placement.md for the compatibility criterion and interpretation.
"""
from collections import Counter
from itertools import combinations
from statistics import median
from . import dump, ensure, tsv
from .genetic import match
from .materials import STUDIES, identities
from .tree import Index

SCHEMES = ("full", "exact", "screened")


def marked(tree, pairing):
    """Descendant sets in Kew sample coordinates. No taxonomy, names or labels."""
    ensure(pairing.keys() <= tree.leaf.keys() and len(pairing) == len(set(pairing.values())),
           "placement requires one-to-one identifiers")
    below = {}
    empty = frozenset()
    for k in reversed(tree.pre):
        sample = tree.records[k]["sample"]
        below[k] = (frozenset([pairing[sample]]) if sample in pairing else
                    empty.union(*(below[child] for child in tree.children[k])))
    return below


def span(first, end):
    return (1 << end) - (1 << first)


class Cells:
    """Preorder. Each subtree contains an interval of edges (including stem) and forks."""
    def __init__(self, tree):
        self.tree, self.labels, self.first, self.end = tree, [], {}, {}
        self.forks = 0
        for k in tree.pre:
            self.first[k] = len(self.labels)
            self.labels.append(("stem" if k == tree.root else "edge", k))
            if tree.children[k]:
                self.forks |= 1 << len(self.labels)
                self.labels.append(("fork", k))
        for k in reversed(tree.pre):
            self.end[k] = self.end[tree.children[k][-1]] if tree.children[k] else self.first[k] + 1

    def mask(self, top, stem, barriers):
        ensure(not stem or top == self.tree.root, "stem outside crown")
        possible = span(self.first[top] + int(not stem), self.end[top])
        for k in barriers:
            possible &= ~span(self.first[k], self.end[k])
        ensure(possible, "missing attachment position")
        return possible

    def first_hit(self, mask):
        if not mask:
            return ""
        return ":".join(self.labels[(mask & -mask).bit_length() - 1])


class Placement:
    """Precondition: on the fixed anchor set the two rooted trees have a common refinement."""
    def __init__(self, cells, peer, pairing):
        self.cells, self.target, self.peer = cells, cells.tree, peer
        self.common = marked(self.target, {s: s for s in pairing})
        self.other = marked(peer, {v: k for k, v in pairing.items()})
        self.size = len(pairing)
        self.cache = {}
        ensure(self.common[self.target.root] == self.other[peer.root] and self.size >= 2, "too few anchors")

    def locate(self, sample):
        # First joint fork with a paired descendant in a sibling. The path up to it has no anchors.
        a = self.peer.leaf[sample]
        ensure(not self.other[a], "already paired")
        while not self.other[a]:
            a = self.peer.parent[a]
        if a not in self.cache:
            self.cache[a] = self._range(a)
        return self.cache[a]

    def _range(self, a):
        target = self.target
        group = self.other[a]
        children = [self.other[k] for k in self.peer.children[a] if self.other[k]]
        # The deepest strict superset is the first cluster forced to include the tip.
        top = target.mrca(group)
        while top and self.common[top] == group:
            top = target.parent[top]
        stem = not top
        top = top or target.root
        blocked, todo = [], [top]
        while todo:
            k = todo.pop()
            b = self.common[k]
            if not b:
                continue  # Every position in this part of the tree is invisible to the peer.
            if b.isdisjoint(group) or any(b < part for part in children):
                blocked.append(k)
            else:
                todo.extend(reversed(target.children[k]))
        possible = self.cells.mask(top, stem, blocked)
        forks = (possible & self.cells.forks).bit_count()
        n = possible.bit_count()
        return dict(source_fork=a, anchors=self.size, nearby=len(group), components=len(children),
                    example=min(group), upper=top, upper_tips=target.n(top), stem=int(stem),
                    blocked=",".join(blocked), forks=forks, edges=n-forks-int(stem), cells=n,
                    unique_cell=self.cells.first_hit(possible) if n == 1 else ""), possible


def screened(study, tree):
    """Sensitivity comparison, not a claim of cross-method equivalence."""
    def keep(k):
        r = tree.records[k]
        if study == "nuclear":
            return bool(r["q1"]) and float(r["q1"]) > 0.5
        field, limit = ("LPP", 0.95) if study == "chen" else ("lpp_percent", 95)
        return bool(r[field]) and float(r[field]) >= limit
    return Index(tree.contraction({k for k in tree.pre if k == tree.root or not tree.children[k] or keep(k)}))


def describe(values):
    return dict(n=len(values), one=sum(n == 1 for n in values), up_to_10=sum(n <= 10 for n in values),
                up_to_100=sum(n <= 100 for n in values), median=median(values), maximum=max(values))


def assess(c,edition="core",extras=None):
    """Return ranges and compare pairs found outside Kew. x is always an original terminal occurrence."""
    g = getattr(c, edition)
    cells = Cells(g.tree)
    peers = STUDIES[1:]
    keys = g.keys if edition in ("ena","locus","inferred") else {s: {k: identities(s, r) for k, r in c.samples[s].items()} for s in STUDIES}
    kew_keys = set().union(*keys["kew4"].values())
    unpaired = {s: set(keys[s]) - set(g.links[s].values()) for s in peers}
    result, comparisons, masks = [], [], {}
    info = dict(release=g.release, cells=len(cells.labels), by_study={}, cross_study={})
    for study in peers:
        peer = c.trees[study]
        links = g.links[study]
        ensure(links == match(keys["kew4"], keys[study]), "anchor identity drift")
        # The input peers have binary induced trees. The following subset test is sufficient
        # for full-tree compatibility. The other schemes only remove links or collapse edges.
        a = g.tree.projected_splits(links)
        b = peer.projected_splits({y: y for y in links.values()})
        ensure(a.keys() <= b.keys(), "source incompatible with backbone before insertion")
        del a, b
        metrics = info["by_study"][study] = {"pairs": len(links), "unpaired": len(unpaired[study])}
        for mode in SCHEMES:
            reduced = screened(study, peer) if mode == "screened" else peer
            p = Placement(cells, reduced, g.complete[study] if mode == "exact" else links)
            counts = []
            changes = 0
            by_key = Counter()
            for x in sorted(unpaired[study]):
                labels = keys[study][x]
                relation = ("no_key" if not labels else
                            "nonunique" if labels & kew_keys else "no_shared_key")
                by_key[relation] += 1
                item, mask = p.locate(x)
                if mode != "full":
                    original = masks[study, x, "full"]
                    ensure(mask & original == original, "weakening evidence must not shrink the range")
                    changes += mask != original
                masks[study, x, mode] = mask
                counts.append(item["cells"])
                result.append(dict(study=study, sample=x, id=c.samples[study][x]["id"], scheme=mode,
                              relation=relation, **item))
            metrics[mode] = dict(**describe(counts), widened=changes, by_key=dict(by_key))
    for s, t in combinations(peers, 2):
        links = match(keys[s], keys[t])
        for x, y in sorted(links.items()):
            if x not in unpaired[s] or y not in unpaired[t]:
                continue
            for mode in SCHEMES:
                a, b = masks[s, x, mode], masks[t, y, mode]
                comparisons.append(dict(left=s, sample=x, right=t, peer=y, scheme=mode,
                    identifiers=",".join(sorted(keys[s][x] & keys[t][y])),
                    same_set=int(keys[s][x] == keys[t][y]), left_cells=a.bit_count(), right_cells=b.bit_count(),
                    overlap=(a & b).bit_count(), witness=cells.first_hit(a & b)))
    for mode in SCHEMES:
        records = [r for r in comparisons if r["scheme"] == mode]
        info["cross_study"][mode] = dict(total=len(records), same_set=sum(r["same_set"] for r in records),
            disjoint=sum(r["overlap"] == 0 for r in records), one=sum(r["overlap"] == 1 for r in records),
            tighter_than_both=sum(0 < r["overlap"] < min(r["left_cells"], r["right_cells"]) for r in records))
    if edition in ("ena","locus","inferred"):
        from .triple_sets import evaluate
    else:
        from .triples import evaluate
    conflicts, info["triples"] = evaluate(c, keys, comparisons, extras) if edition in ("ena","locus","inferred") else evaluate(c, keys, comparisons)
    return result, comparisons, conflicts, info


def products(c,edition="core"):
    extras={}
    regions, joint, conflicts, summary = assess(c,edition,extras)
    for path,records in extras.items():
        yield path,tsv(records)
    yield "placements.tsv", tsv(regions)
    yield "placement-pairs.tsv", tsv(joint)
    yield "peer-triples.tsv", tsv(conflicts)
    yield "placement-bounds.tsv", tsv(bounds(getattr(c,edition), regions))
    yield "placements.json", dump(summary)


def membership(tree, regions):
    """Count necessarily inside, possibly inside and excluded occurrences per internal clade."""
    entering, stop, required = Counter(), Counter(), Counter()
    for r in regions:
        entering[r["upper"]] += 1
        if not int(r["stem"]):
            required[r["upper"]] += 1
        if r["blocked"]:
            stop.update(r["blocked"].split(","))
    forced, active = required.copy(), {"":0}
    for k in reversed(tree.pre):
        forced[k] += sum(forced[v] for v in tree.children[k])
    for k in tree.pre:
        active[k] = active[tree.parent[k]] + entering[k] - stop[k]
        if not tree.children[k]:
            continue
        optional = active[k] - required[k]
        outside = len(regions) - forced[k] - optional
        ensure(min(forced[k],optional,outside)>=0, "bad placement totals")
        yield k, forced[k], optional, outside


def bounds(g, regions):
    from collections import defaultdict
    partitions = defaultdict(list)
    for r in regions:
        partitions[r["study"],r["scheme"]].append(r)
    for (study,scheme), group in partitions.items():
        for k, forced, optional, outside in membership(g.tree,group):
            yield dict(node=k,id=g.identifiers[k],study=study,scheme=scheme,unpaired=len(group),
                       inside=forced,open=optional,outside=outside)


def locate(q, term, scheme="full", offset=0, limit=40, edition=None):
    """Use IDs only. A search name can denote a different sample, even under the same spelling."""
    edition=edition or q.primary
    ensure(q.has_ranges and edition in ("core","ena","locus","inferred") and edition in q.info,
           "build the requested G4/G5/G9/G10 index to query placement ranges")
    prefix=edition+"_" if edition!="core" else ""
    ensure(scheme in SCHEMES and 0 <= offset and 0 < limit <= 500, "scheme or page bounds")
    rows = q.select("""SELECT study,sample,id,scientific_name FROM material
                    WHERE id=? OR sample=?""",term,term)
    ensure(len(rows) == 1, "use one tbm ID or exact study sample code from search")
    item, = rows
    s, x = item["study"], item["sample"]
    result = dict(release=q.version(edition), material=item, scheme=scheme, assigned=False)
    if s == "kew4":
        return dict(result, status="original", assigned=True, node=q.resolve(item["id"],edition))
    if s not in STUDIES:
        return dict(result, status="no_identifier_projection",
                    note="该来源没有可作此项核树投影的编号对应。")
    pair_source="ena" if edition in ("locus","inferred") else edition
    pairs = q.select(f"SELECT * FROM {pair_source}_pairs WHERE study=? AND peer=?",s,x)
    if pairs:
        p, = pairs
        return dict(result, status="archive_link" if p.get("basis")=="archive" else "direct_link", link=p, corresponding_node=q.resolve(p["sample"],edition),
                    usable_as_anchor=scheme!="exact" or bool(p["same_set"]),
                    note="两端为不同的资料记录。共享标识或档案登记不足以判定同株或同一取样范围。")
    row, = q.select(f"SELECT * FROM {prefix}placement_ranges WHERE study=? AND sample=? AND scheme=?",s,x,scheme)
    peers = q.select(f"""SELECT * FROM {prefix}placement_peers WHERE scheme=?
                        AND (([left]=? AND sample=?) OR ([right]=? AND peer=?))""",scheme,s,x,s,x)
    for p in peers:
        if not p["conflict"]:
            continue
        evidence = q.select(f"""SELECT * FROM {prefix}peer_triples WHERE [left]=? AND [right]=? AND scheme=?
            AND instr(','||abc||',', ','||?||',')>0 ORDER BY kew_anchors DESC,unflagged DESC,abc LIMIT 3""",
            p["left"],p["right"],"full" if scheme=="exact" else scheme,p["sample"])
        p["examples"] = evidence
    top = row["upper"]
    boundaries = [k for k in row["blocked"].split(",") if k]
    # Nested preorder bounds include the start and end leaf. Exclude whole forbidden subtrees.
    records = q.select(f"""WITH skipped AS (
        SELECT leaf_l, leaf_r FROM branches WHERE study='{edition}' AND node IN (SELECT value FROM json_each(?)))
        SELECT b.node,b.tibo_id,b.sample,b.tips FROM branches b JOIN branches root
        ON root.study='{edition}' AND root.node=? AND b.leaf_l>=root.leaf_l AND b.leaf_r<=root.leaf_r
        WHERE b.study='{edition}' AND NOT EXISTS (SELECT 1 FROM skipped s
            WHERE b.leaf_l>=s.leaf_l AND b.leaf_r<=s.leaf_r)
        ORDER BY b.leaf_l,b.depth""",dump(boundaries),top)
    positions = []
    for r in records:
        if r["node"] != top:
            positions.append(dict(r,kind="edge"))
        elif row["stem"]:
            positions.append(dict(r,kind="stem"))
        if not r["sample"]:
            positions.append(dict(r,kind="fork"))
    ensure(len(positions)==row["cells"], "failed to re-expand placement range")
    return dict(result,status="conditional_range", region=row, peer_comparisons=peers,
                positions=positions[offset:offset+limit],
                next_offset=offset+limit if offset+limit<len(positions) else None,
                note="每个位置单独检验。多分叉可再细分，位置相交仍可能存在相反三元关系。")
