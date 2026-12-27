"""Binary character stress test. Not a posterior or a biological discovery."""
from collections import Counter
from itertools import combinations, product

from .catalog import EXTRA
from .graph import Tree
from .validate import require


def restrict(tree, keep):
    """Drop leaves and suppress unary nodes in the induced rooted tree."""
    kept, edges = {}, {}
    for x in reversed(tree.order):
        if not tree.children[x]:
            t = tree.nodes[x]["taxon"]
            if t in keep:
                kept[x] = t
            continue
        kids = [kept[c] for c in tree.children[x] if c in kept]
        if len(kids) == 1:
            kept[x] = kids[0]
        elif kids:
            kept[x], edges[x] = x, kids
    return edges, kept[tree.root]


def histories(children, root, states, root_state=0, gain=1, loss=1):
    """Return *all* minimizing assignments on the finite set of internal nodes."""
    require(len(children) <= 16 and root in children, "use a small rooted case")
    require(gain > 0 and loss > 0 and root_state in (0,1,None), "invalid model")
    require({v for kids in children.values() for v in kids if v not in children} == set(states)
            and all(v in (0,1) for v in states.values()), "incomplete or invalid observations")
    free = [x for x in children if root_state is None or x != root]
    best, witnesses = float("inf"), []
    for values in product((0,1), repeat=len(free)):
        assignment = {**states,root:root_state,**dict(zip(free,values))}
        up,down = [],[]
        for parent,kids in children.items():
            for child in kids:
                if assignment[parent] != assignment[child]:
                    (up if assignment[child] else down).append(child)
        cost = len(up)*gain + len(down)*loss
        if cost < best:
            best,witnesses = cost,[]
        if cost == best:
            witnesses.append(dict(root=assignment[root], gains=up, losses=down,
                                  marine=[k for k in children if assignment[k]]))
    return dict(cost=best,witnesses=witnesses,enumerated=2**len(free))


def dynamic(children, root, states, root_state=0, gain=1, loss=1):
    """Sankoff recurrence with multiplicities; independent of exhaustive enumeration."""
    def visit(x):
        if x not in children:
            return [(0,1) if states[x]==s else (float("inf"),0) for s in (0,1)]
        subs = [visit(y) for y in children[x]]
        table = []
        for a in (0,1):
            total,ways = 0,1
            for sub in subs:
                costs = [sub[b][0] + (0 if a==b else (gain if b else loss)) for b in (0,1)]
                total += min(costs)
                ways *= sum(sub[b][1] for b,c in enumerate(costs) if c == min(costs))
            table.append((total,ways))
        return table
    table = visit(root)
    if root_state is not None:
        return table[root_state]
    best = min(x[0] for x in table)
    return best,sum(n for c,n in table if c==best)


def scan(doc):
    full = Tree(doc,"ma10")
    codes = {"floating":0,"submerged":0,"fresh":0,"marine":1}
    states = {}
    for o in doc["observations"]:
        if o["trait"] != "habitat" or "ma.habitat" not in o["evidence"]:
            continue
        require(o["taxon"] not in states, "duplicate habitat observation in the Ma projection")
        require(o["value"] in codes, "unresolved habitat in the Ma projection")
        states[o["taxon"]] = codes[o["value"]]
    require(set(full.tips) == set(states), "habitat sampling drift")
    cases = []
    for size in range(4):
        for extra in combinations(sorted(EXTRA),size):
            tips = (set(states) - EXTRA) | set(extra)
            children,root = restrict(full,tips)
            observed = {k:v for k,v in states.items() if k in tips}
            for start, (g,l) in product((0,None,1),[(1,1),(2,1),(1,2)]):
                args = children,root,observed,start,g,l
                result = histories(*args)
                require(dynamic(*args) == (result["cost"],len(result["witnesses"])),
                        "exhaustive and dynamic results differ")
                cases.append(dict(extra=list(extra),root=start,gain=g,loss=l,**result))
    return cases


def summary(cases):
    for k in cases:
        counts = Counter((len(a["gains"]),len(a["losses"])) for a in k["witnesses"])
        yield {"extra":"+".join(k["extra"]) or "-", "root":"free" if k["root"] is None else k["root"],
               "gain":k["gain"],"loss":k["loss"],"enumerated":k["enumerated"],"minimum":k["cost"],
               "ties":len(k["witnesses"]), "gains_losses_count":" ".join(f"{g}/{l}x{n}" for (g,l),n in sorted(counts.items()))}
