"""Rooted trees of sampled organisms. Classification names never select a parent."""
from collections import Counter, defaultdict
from hashlib import sha256
from math import isclose, isfinite
import re
from . import ensure, rows, GEN

NUCLEAR = ("q1","q2","q3","pp1")


class Index:
    """One occurrence per sample. Inclusive preorder leaf intervals enable clade tests."""
    def __init__(self, records):
        self.records = {}
        self.parent, self.children, self.leaf = {}, defaultdict(list), {}
        roots = []
        for item in records:
            key, p, tip = item["id"], item["parent"], item["sample"]
            ensure(key and key not in self.parent, f"invalid or repeated node {key}")
            self.records[key] = item
            self.parent[key] = p
            if p:
                self.children[p].append(key)
            else:
                roots.append(key)
            if tip:
                ensure(tip not in self.leaf, f"reused sample {tip}")
                self.leaf[tip] = key
        ensure(len(roots)==1, "tree must have one root")
        self.root, = roots
        self.pre, self.bounds, self.depth, self.tips = [], {}, {self.root:0}, []
        todo = [self.root]
        while todo:
            k = todo.pop()
            self.pre.append(k)
            ch, tip = self.children[k], self.records[k]["sample"]
            ensure((len(ch)>=2 and not tip) or (not ch and tip), f"invalid child count {k}")
            for c in ch:
                self.depth[c] = self.depth[k]+1
            if tip:
                self.bounds[k] = (len(self.tips),len(self.tips))
                self.tips.append(tip)
            todo.extend(reversed(ch))
        ensure(len(self.pre)==len(self.records), "disconnected, cyclic, or missing tree parent")
        for k in reversed(self.pre):
            if ch := self.children[k]:
                self.bounds[k] = self.bounds[ch[0]][0],self.bounds[ch[-1]][1]
        self.position = {s:i for i,s in enumerate(self.tips)}

    def n(self, key):
        a,b = self.bounds[key]
        return b-a+1

    def descendants(self, key):
        a,b = self.bounds[key]
        return self.tips[a:b+1]

    def path(self, node):
        path = []
        while node:
            path.append(node)
            node = self.parent[node]
        return path[::-1]

    def mrca(self, samples):
        points = [self.position[x] for x in samples]
        ensure(points, "empty MRCA")
        a,b = min(points),max(points)
        node = self.leaf[self.tips[a]]
        while self.bounds[node][1] < b:
            node = self.parent[node]
        return node

    def test_group(self, samples):
        """Count maximal pure descendant blocks and intervening samples, without inferring losses."""
        group = set(samples)
        ensure(group <= self.leaf.keys(),"unsampled members")
        if not group:
            return dict(status="unsampled", n=0, mrca="", total=0, extra=0, blocks=0)
        k = self.mrca(group)
        gap = self.n(k)-len(group)
        if len(group)==1:
            status = "singleton"
        elif not gap:
            status = "clade"
        else:
            status = "interrupted"
        active = {self.leaf[s] for s in group}
        # Each successful ascending step adds the whole subtree exactly once.
        todo = list(active)
        roots = set(active)
        while todo:
            n = todo.pop()
            p = self.parent[n]
            if p and p not in active and all(c in active for c in self.children[p]):
                active.add(p)
                todo.append(p)
                roots.difference_update(self.children[p])
                roots.add(p)
        return dict(status=status,n=len(group),mrca=k,total=self.n(k),extra=gap,blocks=len(roots))

    def newick(self, keep=None, tip_labels=None, internal=True):
        """Polytomies survive. No reinvention of branch lengths from ages or support."""
        parts = {}
        for k in reversed(self.pre):
            if ch := self.children[k]:
                content = ",".join(parts.pop(c) for c in ch)
                parts[k] = ("("+content+")"+(k if internal else "")) if (
                    keep is None or k in keep or k==self.root) else content
            else:
                s = self.records[k]["sample"]
                label = tip_labels[s] if tip_labels else s
                parts[k] = label if re.fullmatch("[a-zA-Z0-9_.-]+",label) else "'"+label.replace("'","''")+"'"
        return parts[self.root]+";\n"

    def projected_splits(self, shared):
        """Shared maps verified sample occurrences to the same taxon keys. Preserve collapsed chains."""
        ensure(shared.keys()<=self.leaf.keys() and len(shared)==len(set(shared.values())),
               "shared tips must form a partial bijection")
        all_shared = frozenset(shared.values())
        splits = defaultdict(list)
        below = {}
        for k in reversed(self.pre):
            if self.children[k]:
                cluster = frozenset().union(*(below.pop(c) for c in self.children[k]))
            else:
                s = self.records[k]["sample"]
                cluster = frozenset([shared[s]]) if s in shared else frozenset()
            below[k] = cluster
            if 1<len(cluster)<len(all_shared):
                splits[cluster].append(k)
        return dict(splits)

    def confidence(self, node):
        if not self.children[node] or node==self.root:
            return {}
        return {key:float(self.records[node][key]) for key in (*NUCLEAR,"BP","LPP","lpp_percent","astral_iv","wastral")
                if self.records[node].get(key) not in (None,"","NA")}

    def screen(self, qmin=0.5, ppmin=None):
        """Keep q1 strictly above a declared threshold, optionally requiring a separate pp1 floor."""
        ensure(0<=qmin<1 and (ppmin is None or 0<=ppmin<=1),"invalid support gate")
        return {k for k in self.pre if k==self.root or not self.children[k] or
                (self.records[k].get("q1") not in ("",None,"NA") and float(self.records[k]["q1"])>qmin and
                 (ppmin is None or (self.records[k].get("pp1") not in ("",None,"NA") and
                                    float(self.records[k]["pp1"])>=ppmin)))}

    def contraction(self, keep):
        """Map each retained node to its nearest retained parent. Never fabricate a clade."""
        ensure(keep <= self.records.keys() and self.root in keep and
               set(self.leaf.values())<=keep,"cannot drop the root or a tip")
        closest = {"":""}
        for k in self.pre:
            p = closest[self.parent[k]]
            closest[k] = k if k in keep else p
            if k in keep:
                yield dict(self.records[k],parent=p)


def load_nuclear():
    tree = Index(rows(GEN/"nuclear.tsv.gz"))
    samples = list(rows(GEN/"nuclear_samples.tsv.gz"))
    ensure(len(samples)==len(tree.leaf)==9512 and len(tree.pre)==19023,"unexpected sampling")
    ensure({s["sample"] for s in samples}==tree.leaf.keys(),"tree/metadata disagreement")
    for k in tree.pre:
        r = tree.records[k]
        if tree.children[k]:
            vals = [float(r[name]) for name in NUCLEAR]
            ensure(all(isfinite(x) and 0<=x<=1 for x in vals)
                   and isclose(sum(vals[:3]),1,abs_tol=1e-10),f"invalid support {k}")
            fingerprint = sha256(",".join(sorted(tree.descendants(k))).encode()).hexdigest()[:16]
            ensure(k=="z24-"+fingerprint,"descendant split does not match ID")
        else:
            ensure(k==r["sample"] and all(not r[name] for name in NUCLEAR), "tip annotation")
    return tree,{s["sample"]:s for s in samples}


def read_figure(text):
    """The short, unweighted, unquoted scientific names used by APG Fig. 1."""
    tokens = re.findall(r"[(),;]|[A-Za-z]+",text)
    ensure("".join(tokens)==text.strip() and tokens and tokens[-1]==";","unexpected tree grammar")
    records = []
    at = 0

    def parse(p):
        nonlocal at
        ensure(at<len(tokens),"missing clade")
        k = "fig-"+str(len(records)+1)
        item = dict(id=k,parent=p,sample="")
        records.append(item)
        if tokens[at]=="(":
            at += 1
            parse(k)
            while tokens[at]==",":
                at += 1
                parse(k)
            ensure(tokens[at]==")","missing close")
        else:
            ensure(tokens[at].isalpha(),"tip expected")
            item["sample"]=tokens[at]
        at += 1

    parse("")
    ensure(at==len(tokens)-1,"unexpected suffix")
    return Index(records)
