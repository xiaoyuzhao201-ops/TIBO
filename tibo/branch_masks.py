"""G45. Exact results for a Boolean cube of optional internal edges.

Index j addresses a new edge. A tree is encoded by its edge-subset mask s.
A whole family of trees is encoded by a separate integer, with bit s set
exactly when that tree belongs to the family.
"""

from collections import defaultdict
from hashlib import sha256

from .character import RATES,ROOTS,compact
from .placement_dp import ZERO,bits,combine,terminal,transmit,winners
from .systematics import ensure


class Cube:
    def __init__(self,n):
        ensure(type(n) is int and 0<=n<=20,"unexpected edge domain")
        self.n=n
        self.size=1<<n
        self.all=(1<<self.size)-1
        self.last=self.size-1
        self.width=tuple(1<<i for i in range(n))
        # Repeating runs of w zeros, w ones. Division is exact because
        # (1+x) divides x^m-1 for even m and x=2**w.
        self.on=tuple((self.all//((1<<w)+1))<<w for w in self.width)
        self.off=tuple(self.all^a for a in self.on)

    def up(self,family):
        for w,missing in zip(self.width,self.off,strict=True):
            family|=(family&missing)<<w
        return family

    def down(self,family):
        for w,present in zip(self.width,self.on,strict=True):
            family|=(family&present)>>w
        return family

    def minimal(self,family):
        upward=self.up(family)
        dominated=0
        for w,missing in zip(self.width,self.off,strict=True):
            dominated|=(upward&missing)<<w
        result=family&~dominated
        ensure(self.up(result)==upward,"incomplete minimal antichain")
        return result

    def maximal(self,family):
        downward=self.down(family)
        dominated=0
        for w,present in zip(self.width,self.on,strict=True):
            dominated|=(downward&present)>>w
        result=family&~dominated
        ensure(self.down(result)==downward,"incomplete maximal antichain")
        return result

    def certificates(self,family):
        """Minimal successful subsets, persistent success and minimal withdrawals from full."""
        ensure(0<=family<=self.all and family>>(self.last)&1,"full set not successful")
        miss=self.all^family
        stable=self.all^self.down(miss)
        return {
            "obtain":sorted(bits(self.minimal(family))),
            "retain":sorted(bits(self.minimal(stable))),
            "lose":sorted(self.last^m for m in bits(self.maximal(miss)))
        }

    def validate(self,groups):
        union=0
        for family in groups.values():
            ensure(0<family<=self.all and union&family==0,"overlapping or empty outcome")
            union|=family
        ensure(union==self.all,"unscored trees")

    def histogram(self,tree,labels,obs,cost):
        """Transmit over an optional edge only where retained. Otherwise attach its children directly."""
        ensure(len(labels)==self.n and len(set(labels))==len(labels) and
               all(x!=tree.root and tree.children.get(x) for x in labels),"invalid optional branches")
        ensure(obs.keys()<=tree.leaf.keys() and all(type(x) is int and x in (0,1) for x in obs.values()),"bad observation")
        rates=RATES[cost]
        rank={x:j for j,x in enumerate(labels)}
        partial={}
        for node in reversed(tree.pre):
            if not tree.children[node]:
                continue
            child=[c for c in tree.children[node] if tree.children[c]]
            seed=[obs.get(tree.records[c]["sample"]) for c in tree.children[node] if not tree.children[c]]
            local={terminal(seed,rates):self.all}
            for c in child:
                nxt=defaultdict(int)
                other=partial.pop(c)
                for a,s in local.items():
                    for b,t in other.items():
                        if shared:=s&t:
                            nxt[combine(a,b)]|=shared
                local=nxt
            if node==tree.root:
                break
            incoming=defaultdict(int)
            kept=self.on[rank[node]] if node in rank else self.all
            for a,s in local.items():
                if same:=s&~kept:
                    incoming[a]|=same
                if branch:=s&kept:
                    incoming[transmit(a,rates)]|=branch
            partial[node]=incoming
        ensure(not partial and tree.children[tree.root],"non-branching root")
        out={}
        for root in ROOTS:
            table=defaultdict(int)
            for a,s in local.items():
                table[winners(a,root,rates)]|=s
            self.validate(table)
            out[root]=dict(table)
        return out

    def effects(self,groups,index):
        """Sizes and smallest examples of every paired outcome, fixed all other branches."""
        w=self.width[index]
        absent=self.off[index]
        total=0
        for a,m in sorted(groups.items()):
            for b,n in sorted(groups.items()):
                shared=(n>>w)&m&absent
                if shared:
                    ensure(b[0]<=a[0],"adding a branch raised cost")
                    number=shared.bit_count()
                    total+=number
                    yield a,b,number,(shared&-shared).bit_length()-1
        ensure(total*2==self.size,"missing matched comparisons")

    def digest(self,groups):
        """Exchange a digest of all mask, score and complete optimum rows with the other solver."""
        self.validate(groups)
        tails=[b""]*self.size
        for (value,vecs),m in groups.items():
            suffix=f"\t{value}\t{compact(vecs)}\n".encode()
            eight=[suffix]*8
            for j,word in enumerate(m.to_bytes((self.size+7)//8,"little")):
                k=j*8
                if word==255:
                    tails[k:k+8]=eight
                elif word:
                    for b in bits(word):
                        tails[k+b]=suffix
        check=sha256()
        for s,suffix in enumerate(tails):
            ensure(suffix,"missing mask")
            check.update(str(s).encode())
            check.update(suffix)
        return check.hexdigest()


def at(groups,mask):
    selected,=(outcome for outcome,s in groups.items() if s>>mask&1)
    return selected


def concrete(tree,labels,mask,obs):
    """Explicitly contract rejected branches. The original tree object is never modified."""
    ensure(0<=mask<1<<len(labels),"unknown mask")
    removed={node for j,node in enumerate(labels) if not mask&(1<<j)}
    parts={}
    for n in reversed(tree.pre):
        if not tree.children[n]:
            parts[n]=[obs.get(tree.records[n]["sample"])]
        else:
            child=[u for c in tree.children[n] for u in parts.pop(c)]
            parts[n]=child if n in removed else [tuple(child)]
    return parts[tree.root][0]
