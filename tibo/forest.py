"""A finite collection of disconnected, rooted trees.

No virtual ancestor. Node and sample keys must be unique across all
components. Cross-component ancestry questions have no answer here.
"""
from collections import defaultdict
from .systematics.tree import Index
from .validate import require

FORMAT="disjoint-blocks-1"


class Forest:
    def __init__(self,records):
        groups=defaultdict(list)
        self.block={}
        self.leaf={}
        self.components={}
        self.pre=[]
        self.tips=[]
        self.records={}
        self.parent={}
        self.children={}
        self.depth={}
        for r in records:
            block=r["block"]
            require(block and r["id"] not in self.block,"missing component or duplicate node")
            self.block[r["id"]]=block
            groups[block].append(r)
        require(bool(groups),"empty forest")
        for block,data in groups.items():
            require(all(not r["parent"] or self.block.get(r["parent"])==block for r in data),
                    "link between unrelated components")
            t=Index(data)
            require(len(t.tips)>=2 and not self.leaf.keys()&t.leaf.keys(),"empty component or repeated sample")
            self.components[block]=t
            self.pre.extend(t.pre)
            self.tips.extend(t.tips)
            for key in ("leaf","records","parent","children","depth"):
                getattr(self,key).update(getattr(t,key))
        self.roots={g:t.root for g,t in self.components.items()}

    def at(self,node):
        return self.components[self.block[node]]

    def n(self,key):
        return self.at(key).n(key)

    def path(self,key):
        return self.at(key).path(key)

    def descendants(self,key):
        return self.at(key).descendants(key)

    def mrca(self,samples):
        tips=list(samples)
        require(tips and set(tips)<=self.leaf.keys(),"unknown forest sample")
        blocks={self.block[self.leaf[k]] for k in tips}
        require(len(blocks)==1,"MRCA undefined between components")
        return self.components[blocks.pop()].mrca(tips)

    def validate_block_register(self,spec,register):
        require(len(self.roots)==spec["blockCount"] and
                all(r.get("block")==self.block[self.leaf[s]] for s,r in register.items()),
                "component count or sample partition mismatch")

    def restriction(self,base):
        """Check a contraction on whole components, without assuming stable node IDs."""
        require(isinstance(base,Forest) and self.roots.keys()<=base.roots.keys(),"unrelated source forest")
        for k,t in self.components.items():
            other=base.components[k]
            require(t.leaf.keys()==other.leaf.keys(),"component changed terminal sampling")
            # If a group spans an interval of exactly its size in the
            # original and the interval is a clade, the sets agree.
            allowed=set(other.bounds.values())
            interval={}
            for v in reversed(t.pre):
                if t.children[v]:
                    spans=[interval.pop(y) for y in t.children[v]]
                    i,j=min(x for x,y in spans),max(y for x,y in spans)
                    require(j-i+1==t.n(v) and (i,j) in allowed,"retained group not in original tree")
                else:
                    i=j=other.position[t.records[v]["sample"]]
                interval[v]=(i,j)


def check_subsets(doc,cache):
    for g in doc.get("genealogies",()):
        if "restrictionOf" not in g:
            continue
        a,x=cache[g["id"]]
        b,y=cache[g["restrictionOf"]]
        a.restriction(b)
        require(all(y.get(s)==r for s,r in x.items()),"retained sample registry changed")
