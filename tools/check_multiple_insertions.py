"""Synthetic exhaustive checks for joint insertion. No project or external data."""
from collections import Counter, defaultdict
from functools import cache
from itertools import combinations, product
import os

EMPTY = frozenset()
ZERO = frozenset({(0, 0)})
UP, DOWN = '^', '_'


def check(ok, what):
    if not ok:
        raise AssertionError(what)


def leaves(tree):
    if isinstance(tree, str):
        return frozenset([tree])
    return EMPTY.union(*(leaves(c) for c in tree))


def backbone(tree):
    nodes = {}
    def visit(t):
        arms = () if isinstance(t, str) else tuple(visit(c) for c in t)
        v = leaves(t)
        nodes[v] = arms
        return v
    return visit(tree),nodes


def paths(tree):
    # Unit-length edge paths from each leaf to a common arbitrary origin.
    result = {}
    def visit(t, path):
        if isinstance(t,str):
            check(t not in result,t)
            result[t] = path
        else:
            for c in t:
                visit(c,path | {leaves(c)})
    visit(tree, EMPTY)
    return result


def quartet(p, q):
    # Return the winning pairing or None if all four-point sums tie.
    a,b,c,d = q
    pairs = [(a,b,c,d),(a,c,b,d),(a,d,b,c)]
    dist = [len(p[i]^p[j])+len(p[k]^p[l]) for i,j,k,l in pairs]
    check(dist.count(max(dist))>=2,dist)
    return None if min(dist)==max(dist) else pairs[dist.index(min(dist))]


def observations(sources):
    data = Counter()
    unresolved = 0
    for scenario,trees in enumerate(sources):
        for tree in trees:
            p = paths(tree)
            for subset in combinations(sorted(p),4):
                q = quartet(p,subset)
                if q is None:
                    unresolved += 1
                else:
                    data[q,scenario] += 1
    return tuple((q,j,n) for (q,j),n in data.items()),unresolved


def check_ports(tree):
    """Check path aggregation for every x, y and every binary outside colouring."""
    graph = defaultdict(list)
    def add(t):
        if isinstance(t,str):
            return t
        v = object()
        for part in t:
            u = add(part)
            graph[v].append(u)
            graph[u].append(v)
        return v
    add(tree)
    def path(x,y,parent=None):
        if x==y:
            return [x]
        for nxt in graph[x]:
            if nxt!=parent:
                suffix = path(nxt,y,x)
                if suffix:
                    return [x]+suffix
        return []
    p = paths(tree)
    count = 0
    for x,y in combinations(sorted(p),2):
        line = path(x,y)
        rest = set(p)-{x,y}
        branches = defaultdict(lambda:defaultdict(set))
        for u in rest:
            route = path(x,u)
            i = next(i for i,k in enumerate(route) if k not in line)
            branches[i][route[i]].add(u)
        for low in [EMPTY,*subsets(rest)]:
            high = rest-low
            expect = Counter(quartet(p,(x,y,l,h)) and quartet(p,(x,y,l,h))[1] for l in low for h in high)
            xy = xl = xh = seen_l = seen_h = 0
            for i in sorted(branches):
                n = m = 0
                for arm in branches[i].values():
                    a,b = len(arm&low),len(arm&high)
                    xy += a*b
                    n += a
                    m += b
                xl += seen_l*m
                xh += seen_h*n
                seen_l += n
                seen_h += m
            actual = (xy,xl,xh,len(low)*len(high)-xy-xl-xh)
            check(actual==(expect[y],sum(expect[k] for k in low),sum(expect[k] for k in high),
                           expect[None]),'path aggregation')
            count += 1
    for x,y,z in combinations(sorted(p),3):
        mid, = set(path(x,y))&set(path(x,z))&set(path(y,z))
        arms = {path(mid,k)[1]:k for k in (x,y,z)}
        for u in set(p)-{x,y,z}:
            q = quartet(p,(u,x,y,z))
            check(arms.get(path(mid,u)[1])==(q and q[1]),'triple aggregation')
    return count


def score(tree, obs):
    p = paths(tree)
    s = [0,0]
    for q,j,n in obs:
        if quartet(p,q)==q:
            s[j] += n
    return tuple(s)


def front(vectors):
    result = set()
    best = -1
    for x,y in sorted(set(vectors),reverse=True):
        if y>best:
            result.add((x,y))
            best = y
    return frozenset(result)


def plus(a,b):
    return front((x+i,y+j) for x,y in a for i,j in b)


def half(vectors):
    check(all(not (x%2 or y%2) for x,y in vectors),'double counting')
    return frozenset((x//2,y//2) for x,y in vectors)


def partition_kernel(obs):
    @cache
    def gain(arms):
        index = {x:i for i,arm in enumerate(arms) for x in arm}
        s = [0,0]
        for q,j,n in obs:
            a,b,c,d = (index[x] for x in q)
            if (a==b or c==d) and len({a,b,c,d})==3:
                s[j] += n
        return frozenset({tuple(s)})
    return gain


def subsets(s):
    order = sorted(s)
    for n in range(1,len(s)+1):
        for p in combinations(order,n):
            yield frozenset(p)


def splits(s):
    for a in subsets(s):
        if a!=s and min(s) in a:
            yield a,s-a


def pure_dp(universe, gain):
    @cache
    def solve(s):
        if len(s)==1:
            return ZERO
        scores = set()
        for a,b in splits(s):
            scores.update(plus(plus(solve(a),solve(b)),gain((a,b,universe-s))))
        return front(scores)
    return solve


def joint(root, children, domains, obs):
    """Global Pareto DP. Edges are named by their original lower anchor cluster."""
    extra = frozenset(domains)
    universe = root | extra | {'o'}
    gain = partition_kernel(obs)
    pure = pure_dp(universe,gain)

    @cache
    def bounds(v,strict):
        domain = {k for k in children if k<v or (k==v and not strict)}
        must = frozenset(x for x in extra if domains[x]<=domain)
        may = frozenset(x for x in extra if domains[x]&domain)
        return must,may

    @cache
    def point(v,s):
        must,may = bounds(v,True)
        if not must<=s<=may:
            return EMPTY
        arms = children[v]
        if not arms:
            return ZERO
        values = set()
        for choice in product(range(len(arms)),repeat=len(s)):
            parts = [set() for _ in arms]
            for x,i in zip(sorted(s),choice):
                parts[i].add(x)
            parts = list(map(frozenset,parts))
            current = ZERO
            for child,part in zip(arms,parts):
                current = plus(current,edge(child,part))
                if not current:
                    break
            if current:
                groups = tuple(u|p for u,p in zip(arms,parts))+(universe-v-s,)
                values.update(plus(current,gain(groups)))
        return front(values)

    @cache
    def rest(v,s):
        # The upper part of this *same* edge may have used some forced tips.
        if not bounds(v,True)[0]<=s<=bounds(v,False)[1]:
            return EMPTY
        values = set(point(v,s))
        for p in subsets({x for x in s if v in domains[x]}):
            lower = rest(v,s-p)
            if lower:
                values.update(plus(plus(pure(p),lower),gain((p,v|(s-p),universe-v-s))))
        return front(values)

    def edge(v,s):
        must,may = bounds(v,False)
        return rest(v,s) if must<=s<=may else EMPTY
    return half(edge(root,extra))


@cache
def resolutions(s):
    if len(s)==1:
        return (next(iter(s)),)
    return tuple((l,r) for a,b in splits(s) for l in resolutions(a) for r in resolutions(b))


def decorate(root, children, patches):
    def graft(t,below):
        if t==DOWN:
            return below
        if isinstance(t,str):
            return t
        return tuple(graft(c,below) for c in t)
    def build(v):
        lower = tuple(build(u) for u in children[v]) if children[v] else next(iter(v))
        return graft(patches.get(v,DOWN),lower)
    return ('o',build(root))


def fixed(root,children,landing,obs):
    """Compare all direct scores against constant + local score for every choice."""
    bags = defaultdict(set)
    for x,v in landing.items():
        bags[v].add(x)
    mapped = defaultdict(list)
    constant = []
    for q,j,n in obs:
        owners = []
        for v,bag in bags.items():
            if len(set(q)&bag)<2:
                continue
            def image(x):
                if x in bag:
                    return x
                below = landing[x]<v if x in landing else x in v
                return DOWN if below else UP
            local = tuple(map(image,q))
            if len(set(local))==4:
                owners.append(v)
                mapped[v].append((local,j,n))
        check(len(owners)<=1,(q,landing))
        if not owners:
            constant.append((q,j,n))

    star = {v:tuple(sorted(s))+(DOWN,) for v,s in bags.items()}
    base = score(decorate(root,children,star),constant)
    result = frozenset({base})
    options = []
    for v,bag in bags.items():
        labels = frozenset(bag)|{DOWN}
        local = mapped[v]
        gain = partition_kernel(local)
        dp = half(pure_dp(labels|{UP},gain)(labels))
        choices = [(v,t,score((UP,t),local)) for t in resolutions(labels)]
        check(front(s for _,_,s in choices)==dp,('local DP',bag))
        result = plus(result,dp)
        options.append(choices)
    seen = Counter()
    for selection in product(*options):
        tree = decorate(root,children,{v:t for v,t,_ in selection})
        expected = tuple(base[i]+sum(s[i] for _,_,s in selection) for i in (0,1))
        actual = score(tree,obs)
        check(actual==expected,(landing,tree,actual,expected))
        seen[actual]+=1
    check(front(seen)==result,'local fronts')
    return seen


def audit(tree,extra,sources):
    root,children = backbone(tree)
    obs,unresolved = observations(sources)
    nodes = list(children)
    all_scores = {}
    for v in product(nodes,repeat=len(extra)):
        all_scores[v] = fixed(root,children,dict(zip(extra,v)),obs)
    cases = [dict.fromkeys(extra,frozenset(nodes))]
    cases.extend(dict.fromkeys(extra,frozenset({v})) for v in nodes)
    if len(extra)==2:
        cases.extend(dict(zip(extra,p)) for p in product(list(subsets(nodes)),repeat=2))
    else:
        for j in range(8):
            cases.append({x:frozenset(v for i,v in enumerate(nodes) if (i+k+j)%3!=0)
                          for k,x in enumerate(extra)})
    cases = list({tuple(d[x] for x in extra):d for d in cases}.values())
    for domain in cases:
        oracle = front(s for v in product(*(domain[x] for x in extra)) for s in all_scores[v])
        check(joint(root,children,domain,obs)==oracle,('joint DP',domain,oracle))
    count = sum(sum(c.values()) for c in all_scores.values())
    print('edges',len(nodes),'extra',len(extra),'observations',sum(n for _,_,n in obs),
          'unresolved',unresolved,'assignments',len(all_scores),'trees',count,'domains',len(cases))
    return len(all_scores),count,len(cases)


def examples():
    tree = (('a','b'),'c')
    root,children = backbone(tree)
    a,b,c = map(frozenset,'abc')
    domain = {'x':{a,c},'y':{b,c}}
    obs,_ = observations(([('x','a',('c','o')),('y','b',('c','o'))]+[('x','y',('a','b'))]*3,[]))
    table = {(''.join(u),''.join(v)):max(fixed(root,children,{'x':u,'y':v},obs))[0]
             for u in domain['x'] for v in domain['y']}
    check(table=={('a','b'):2,('a','c'):1,('c','b'):1,('c','c'):3},table)
    check(joint(root,children,domain,obs)=={(3,0)},'strict local trap')
    one = ('a','x',('o','y'))
    two = ('a','y',('o','x'))
    three = ('a','o',('x','y'))
    obs,_ = observations(([one]*4+[three],[two]*4+[three]))
    value = joint(root,children,{'x':{a},'y':{a}},obs)
    check(value=={(4,0),(0,4),(1,1)},value)
    print('trap',sorted(table.items()),'unsupported',sorted(value))

    # Two distinct observation components. Each has a Pareto trade-off.
    # They can share the same insertion edge without sharing a scored quartet.
    first = ('a','z',('o','w'))
    second = ('a','w',('o','z'))
    obs,_ = observations(([one,one,first],[two,second,second]))
    fixed_domain = {x:{a} for x in 'xyzw'}
    union = joint(root,children,fixed_domain,obs)
    parts = []
    for group in ('xy','zw'):
        part = [r for r in obs if set(r[0])&set(group)]
        parts.append(joint(root,children,{x:{a} for x in group},part))
    check(union==plus(*parts)=={(3,0),(2,2),(0,3)},union)
    check((1,1) not in union and (0,1) in parts[0] and (1,0) in parts[1],parts)
    # The same trade-off with genuinely different insertion edges.
    obs,_ = observations(([one,one,('b','z',('o','w'))],
                         [two,('b','w',('o','z')),('b','w',('o','z'))]))
    placed = dict(x=a,y=a,z=b,w=b)
    check(front(fixed(root,children,placed,obs))==union,'independent local optima')
    print('component fronts',list(map(sorted,parts)),'joint',sorted(union))


def main():
    if os.getpriority(os.PRIO_PROCESS,0)<19:
        os.setpriority(os.PRIO_PROCESS,0,19)
    examples()
    print('pair/port assignments',check_ports((('a','b','c'),('d','e'),('f','g'),'h')))
    results = [
        audit((('a','b'),'c'),'xyzw',(
            [(('a','x'),('b','z'),('y','w'),('o','c')), ('w','x',('b','z'),'a')],
            [(('a','y','c'),('x','z'),('o',('b','w'))), ('x','b',('z','w'))])),
        audit(('a','b','c'),'xyz',(
            [('a','b',('c','x','y'),'z','o'),('x','y',('z','o'))],
            [(('a','c'),('b','x'),('y','z'),'o')])),
        audit((('a','b'),'c'),'xy',(
            [('a','x',('b','y'),'c'),('a','x',('b','y'))],
            [(('a','y'),('x','c'),'b'),('a','b','x','y')])),
    ]
    print('total assignments, trees, domains',tuple(map(sum,zip(*results))))


if __name__=='__main__':
    main()
