"""Joint root optimization subject to a single split that defines the study scope.

For the internal pivots only, use leaf 1 to enumerate *unrooted*
tripartitions once. Their three orientations are distinct weighted
partitions. Every undirected edge can receive the external subtree.
"""
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
from partition_search import PartitionSpace,restore,ensure


def submasks(mask):
    s=mask
    while s:
        yield s
        s=(s-1)&mask


def project(masks,n):
    """All nonempty splits oriented away from the first internal terminal."""
    full=(1<<n)-1
    out=set()
    for m in masks:
        v=m&full
        a=(full^v) if v&1 else v
        if a:
            out.add(a)
    return out


class BoundarySpace(PartitionSpace):
    def __init__(self,n,allowed,m,pivot):
        ensure(3<=m<pivot<=n and 2<=n-m<=12,"expected a nontrivial, small external sample")
        self.n=n
        self.ingroup=m
        self.pivot=pivot
        self.full=full=(1<<m)-1
        ext=((1<<n)-1)^full^(1<<(pivot-1))
        ensure(all(x and (x&1)==0 and x&full==x for x in allowed),"incorrect orientation of candidate splits")
        base=PartitionSpace(m,allowed)
        ext_sides=list(submasks(ext))
        family=allowed|{full^v for v in allowed}|{full}|set(ext_sides)|{u|full for u in ext_sides}
        self.mask=sorted(family,key=lambda x:(x.bit_count(),x))
        del family
        self.lookup={v:i for i,v in enumerate(self.mask)}
        self.children=[[] for v in self.mask]
        def add(a,b):
            if (a&-a)>(b&-b):
                a,b=b,a
            self.children[self.lookup[a|b]].append((self.lookup[a],self.lookup[b]))
        for i,x in enumerate(base.mask):
            other=full^x
            add(x,other)  # external arm at a root of the ingroup
            for j,k in base.children[i]:
                a,b=base.mask[j],base.mask[k]
                add(a,b)
                add(b,other)
                add(other,a)
        # The entire ingroup is one indivisible terminal at this scale.
        for s in ext_sides:
            first=s&-s
            for t in submasks(s):
                if t!=s and t&first:
                    add(t,s^t)
                add(t,(s^t)|full)
        self.count=0
        for k,c in enumerate(self.children):
            c.sort()
            ensure((bool(c)==(self.mask[k].bit_count()>1)) and len(c)==len(set(c)),
                   "missing or repeated oriented partition")
            self.count+=len(c)
        ensure(self.mask[-1]==full|ext,"failed to cover all terminals except pivot")

    def prepare(self,out,cache):
        """Compress only the two explicit arms of each rotation.

        Complements have the implicit member 1 and never need a list of
        tips. Across all partitions this saves billions of array entries.
        """
        items=[]
        ids={}
        def group(v):
            if (pos:=ids.get(v)) is not None:
                return pos
            ensure(v and not (v&1),"tried to materialize the complement")
            if v&(v-1)==0:
                item=(v.bit_length(),-1,-1)
            elif v&self.full==v:
                a,b=self.children[self.lookup[v]][0]
                item=(0,group(self.mask[a]),group(self.mask[b]))
            else:
                small=(v&self.full) or (v&-v)
                item=(0,group(small),group(v^small))
            ids[v]=len(items)
            items.append(item)
            return ids[v]
        remap=[cache.lookup.get(m) for m in self.mask] if cache else None
        specs=[]
        have=0
        for i,options in enumerate(self.children):
            rest=((1<<self.n)-1)^self.mask[i]
            for a,b in options:
                x,y=self.mask[a],self.mask[b]
                if x&1:
                    x=rest
                elif y&1:
                    y=rest
                value=None
                if cache and remap[i] is not None:
                    value=cache.values[remap[i]].get((remap[a],remap[b]))
                known=int(value is not None)
                have+=known
                specs.append((group(x),group(y),known,value or 0))
        ensure(len(specs)==self.count,"missing weight request")
        out.write(f"{self.n} {len(items)} {self.count}\n".encode())
        for row in items:
            out.write(("%d %d %d\n"%row).encode())
        for row in specs:
            out.write(("%d %d %d %d\n"%row).encode())
        return have

    def score(self,binary,genes,cache=None,individual=None):
        with TemporaryDirectory() as td:
            inp=Path(td)/"query"
            with inp.open("wb") as f:
                reused=self.prepare(f,cache)
                f.write(genes)
            if self.n>1000:
                print("rotation weights",self.count,"cached",reused,flush=True)
            args=[binary]
            if individual:
                ensure(not cache and not individual.exists(),"per-locus matrix must be new and uncached")
                args.append(individual)
            with inp.open("rb") as f:
                out=subprocess.run(args,stdin=f,stdout=subprocess.PIPE,check=True).stdout
        self.read(out)
        if individual:
            ensure(individual.stat().st_size==8*self.count*self.genes,"truncated individual matrix")
        return out

    def roots(self):
        """Counts of equally optimal trees realizing each possible root."""
        i=self.lookup[self.full]
        ensure(self.uses[i]==self.counts[-1],"conditional split not forced")
        contexts,rem=divmod(self.counts[-1],self.counts[i])
        ensure(not rem,"inconsistent crown multiplicity")
        for a,b in self.winners[i]:
            yield self.mask[a],self.mask[b],contexts*self.counts[a]*self.counts[b]


def recover(folder,genes,pivot=20476,ingroup=20475):
    def factory(n,allowed):
        result=BoundarySpace(n,project(allowed,ingroup),ingroup,pivot)
        ensure(result.lookup.keys()==allowed,"incomplete set of rotations")
        return result
    return restore(folder,genes,pivot,space_factory=factory)


def compile_rotations(binary):
    subprocess.run(["c++","-O3","-Wall","-Wextra","-std=c++17",str(HERE/"rotations.cpp"),"-o",binary],check=True)
