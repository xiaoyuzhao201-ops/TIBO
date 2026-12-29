"""G40. Global compatibility of conditional membership decisions.

A literal is a whole (G10 group, G28 block) request. The empty assignment
selects each feasible G37 target's G28 lower bound. The only implications
point from child to ancestor or to earlier stages of the same target.
Sibling exclusivity is enforced at the first divergence. We explicitly check
all prerequisites of this representation before using it.
"""
from collections import defaultdict, deque
from dataclasses import dataclass
from itertools import combinations, product

from .boundary_input import LAYERS
from .boundary_scores import FLAGS
from .systematics import ensure, rows

POLICIES=("baseline","split","split_deferred","split_exclude","all","all_deferred","all_exclude")


@dataclass(slots=True)
class Result:
    requirements: frozenset
    deferred: frozenset
    conflicts: dict
    yes: frozenset | None
    no: frozenset | None

    @property
    def feasible(self):
        return not self.conflicts


class Closure:
    """An acyclic Horn system, with at-most-one sets on sibling choices."""

    def __init__(self, predecessors, siblings):
        self.edges = predecessors
        self.implied = []
        for i, targets in enumerate(predecessors):
            ensure(all(0<=k<i for k in targets), "not a topological ordering")
            extension={i}
            for k in targets:
                extension.update(self.implied[k])
            self.implied.append(frozenset(extension))
        self.mutex={}
        for group in siblings:
            group=frozenset(group)
            if len(group)>1:
                for i in group:
                    ensure(i not in self.mutex and 0<=i<len(predecessors), "ambiguous variable in sibling clause")
                    self.mutex[i]=group
        # Stronger than testing the all-false baseline. A single positive
        # request really can extend to a full solution for every variable.
        for closure in self.implied:
            ensure(all(k not in self.mutex or len(closure & self.mutex[k])==1 for k in closure),
                   "unrealizable G28 optional block in baseline")

    def clash(self, demands):
        """All inconsistent pairs, including both signs of the same atom."""
        conflicts={}
        denied={i for i,s in demands if s=="out"}
        origins=defaultdict(lambda:defaultdict(list))
        for i,sign in sorted(demands):
            if sign=="out":
                continue
            ensure(sign=="in","unknown literal")
            for j in sorted(self.implied[i]):
                if j in denied:
                    conflicts[((i,"in"),(j,"out"))]=("excluded",j,j)
                if j in self.mutex:
                    origins[self.mutex[j]][j].append(i)
        for choices in origins.values():
            for a,b in combinations(sorted(choices),2):
                for x,y in product(choices[a],choices[b]):
                    ensure(x!=y,"infeasible single literal")
                    if x<y:
                        pair=((x,"in"),(y,"in"))
                        conflicts.setdefault(pair,("exclusive",a,b))
                    else:
                        pair=((y,"in"),(x,"in"))
                        conflicts.setdefault(pair,("exclusive",b,a))
        return conflicts

    def solve(self,requests,defer=False):
        demands=frozenset(requests)
        ensure(all(0<=i<len(self.edges) and s in ("in","out") for i,s in demands),"invalid literal")
        conflicts=self.clash(demands)
        removed=frozenset()
        if conflicts and defer:
            removed=frozenset(r for pair in conflicts for r in pair)
            demands=demands-removed
            conflicts=self.clash(demands)
            ensure(not conflicts,"inconsistent after deferral")
        if conflicts:
            return Result(demands,removed,conflicts,None,None)
        mandatory=set()
        forbidden=set()
        for i,action in demands:
            if action=="in":
                mandatory.update(self.implied[i])
            else:
                forbidden.add(i)
        for i in mandatory:
            if i in self.mutex:
                forbidden.update(self.mutex[i]-{i})
        ensure(mandatory.isdisjoint(forbidden),"unexpected choice conflict")
        # False is possible iff the least solution omits i. To force i true,
        # the least extension is just the union of the two closures.
        impossible=frozenset(i for i,a in enumerate(self.implied) if not a.isdisjoint(forbidden))
        ensure(forbidden<=impossible and not mandatory&impossible, "incorrect bounds")
        ensure(all(mandatory.issuperset(self.edges[i]) for i in mandatory), "unclosed witness")
        return Result(demands,removed,{},frozenset(mandatory),impossible)

    def path(self,start,end):
        """Find a shortest explicit implication path, not just its end points."""
        ensure(end in self.implied[start],"no path")
        q=deque([start])
        pred={start:None}
        while q:
            u=q.popleft()
            if u==end:
                result=[]
                while u is not None:
                    result.append(u)
                    u=pred[u]
                return result[::-1]
            for v in self.edges[u]:
                if v not in pred:
                    pred[v]=u
                    q.append(v)
        raise ValueError("broken transitive closure")


class Framework:
    def __init__(self,d,layer):
        self.d=d
        self.layer=layer
        self.nodes={}
        self.id={}
        self.key=[]
        self.indices=defaultdict(list)
        self.parent={}
        near={"":None}
        adjacent=defaultdict(list)
        before=[]
        assigned=defaultdict(set)
        available=defaultdict(set)
        for node in d.tree.pre:
            p=near[d.tree.parent[node]]
            c=d.claims[layer].get(node)
            if not c or not c.kept or not c.ways:
                near[node]=p
                continue
            self.nodes[node]=c
            self.parent[node]=p
            near[node]=node
            if p:
                ancestor=self.nodes[p]
                ensure(c.low<=ancestor.low and c.high<=ancestor.high,"fixed child outside ancestor")
            ensure(assigned[p].isdisjoint(c.high) and available[p].isdisjoint(c.low),"fixed sibling overlap")
            assigned[p].update(c.low)
            available[p].update(c.high)
            previous=()
            for stage in c.bands:
                current=[]
                for b in sorted(stage):
                    i=len(self.key)
                    ensure((node,b) not in self.id and d.blocks[b]<=c.optional,"block not wholly optional")
                    self.id[node,b]=i
                    self.key.append((node,b))
                    self.indices[node].append(i)
                    current.append(i)
                    adjacent[p,b].append(i)
                    parents=list(previous)
                    if p and (p,b) in self.id:
                        parents.append(self.id[p,b])
                    elif p:
                        ensure(d.blocks[b]<=self.nodes[p].low,"incomplete ancestor link")
                    before.append(tuple(parents))
                if current:
                    previous=tuple(current)
        self.closure=Closure(before,adjacent.values())
        self.base=sum(c.ways==1 for c in self.nodes.values())
        self.order=sorted(self.id)
        self.totals={"variables":len(self.id),"implications":sum(map(len,before)),
                     "exclusive_sets":sum(len(group)>1 for group in adjacent.values()),
                     "exclusive_pairs":sum(len(group)*(len(group)-1)//2 for group in adjacent.values())}

    def demands(self,values):
        ensure(self.id.keys()==values.keys(),"incomplete requirement matrix")
        result={"split":set(),"all":set()}
        for key,row in values.items():
            i=self.id[key]
            for name,flag in zip(FLAGS,row,strict=True):
                if flag:
                    mode,action=name.split("_")
                    result[mode].add((i,action))
        return result

    def analyses(self,values,policies=POLICIES):
        terms=self.demands(values)
        for policy in policies:
            ensure(policy in POLICIES,"unknown constraint strategy")
            mode=policy.partition("_")[0]
            group=terms[mode] if mode!="baseline" else set()
            if policy.endswith("_exclude"):
                group={t for t in group if t[1]=="out"}
            yield policy,self.closure.solve(group,policy.endswith("_deferred"))

    def bounds(self,node,result):
        """Exact marginal range and number of extendible member sets at a single target."""
        ensure(result.feasible, "no bounds for an inconsistent layer")
        c=self.nodes[node]
        included=set(c.low)
        upper=set(c.high)
        count=1
        for band in c.bands:
            free=0
            for b in band:
                i=self.id[node,b]
                if i in result.yes:
                    included.update(self.d.blocks[b])
                elif i in result.no:
                    upper.difference_update(self.d.blocks[b])
                else:
                    free+=1
            count+=(1<<free)-1
        ensure(c.low<=included<=upper<=c.high and (count==1)==(included==upper),"infeasible bounds")
        ensure(count<=c.ways,"more marginal solutions than G28")
        return frozenset(included),frozenset(upper),count

    def literals(self,request):
        i,sign=request
        return (*self.key[i],sign)

    def conflicts(self,result):
        for (first,second),(kind,a,b) in result.conflicts.items():
            x,y=self.literals(first),self.literals(second)
            px=self.closure.path(first[0],a)
            py=self.closure.path(second[0],b)
            if y<x:
                x,y,px,py=y,x,py,px
            def chain(path):
                return ",".join("/".join(self.key[j]) for j in path)
            yield (*x,*y,kind,chain(px),chain(py))


def requirements(path):
    matrix={layer:{} for layer in LAYERS}
    shared={}
    for r in rows(path):
        ensure(list(r)==["layer","node","block",*FLAGS] and r["layer"] in LAYERS,"wrong constraint columns")
        table=matrix[r["layer"]]
        key=r["node"],r["block"]
        values=tuple(int(r[k]) for k in FLAGS)
        ensure(key not in table and set(values)<={0,1} and values[0]<=values[2] and values[1]<=values[3]
               and values==shared.setdefault(key,values),"repeated, inconsistent or impossible demand")
        table[key]=values
    return matrix
