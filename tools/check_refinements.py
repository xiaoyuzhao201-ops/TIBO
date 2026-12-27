"""Exact census of labelled binary refinements for the frozen Kew Alismatales subtree.

Enumerate reduced topologies explicitly, restore multiplicities by the deletion
identity for rooted binary trees. Only --compare imports the target module.
"""
import argparse
from collections import Counter, defaultdict
import csv
import gzip
from fractions import Fraction
from itertools import product
from math import prod
from pathlib import Path

DATA = Path(__file__).resolve().parents[1] / "data"
CROWN = "k4-n00063"


def require(test, message):
    if not test:
        raise ValueError(message)


def rows(path):
    with (gzip.open if path.suffix == ".gz" else open)(path, "rt", encoding="utf8") as f:
        yield from csv.DictReader(f, delimiter="\t")


def index(path, key):
    table = {}
    for r in rows(path):
        require(r[key] and r[key] not in table, "missing or repeated identifier")
        table[r[key]] = r
    return table


def subtree(folder, labels):
    registry = index(DATA/"reference/registry4.tsv.gz", "id")
    table = index(DATA/folder/"hierarchy.tsv.gz", "id")
    root, = (k for k, r in table.items() if r["source"] == ("i10-n00065" if folder=="inference" else CROWN))
    children = defaultdict(list)
    for v, row in table.items():
        children[row["parent"]].append(v)
    order = [root]
    tips = {}
    for v in order:
        row = table[v]
        if row["sample"]:
            entry = registry[row["sample"]]
            require(not children[v] and entry["study"] == "kew4", "sample identity")
            tips[v] = entry["sample"]
        else:
            require(len(children[v]) >= 2, "non-branching source")
            order.extend(children[v])
    require(len(tips) == len(labels) == 301 and set(tips.values()) == labels.keys(), "Kew tip mismatch")
    return root, children, tips, {v: table[v]["source"] for v in order}


def binary_count(n):
    return prod(range(1, 2*n-2, 2))


def shapes(ids):
    """All non-plane binary splits. The first label always goes to the left."""
    if len(ids) == 1:
        yield ids[0]
        return
    for bits in range(2**(len(ids)-1) - 1):
        a, b = [ids[0]], []
        for i, label in enumerate(ids[1:]):
            (a if bits & (1 << i) else b).append(label)
        for l, r in product(shapes(a), shapes(b)):
            yield l, r


FIELDS = ("marine", "marine_broad", "submerged")
SCOPES = ("all", "screened", "direct", "direct_screened")
PRICING = ((1,1), (2,1), (1,2))
ROOTS = {"0": (0,), "1": (1,), "free": (0,1)}


def frontier(pairs):
    """All non-dominated counts. Positive costs cannot select a dominated pair."""
    low = float("inf")
    for g, l in sorted(pairs):
        if l < low:
            yield g,l
            low = l


def combine(messages):
    """Subtree frontiers for each possible state at its parent."""
    merged = [{(0,0)}, {(0,0)}]
    for child in messages:
        for a in (0,1):
            sums = {(g+h,l+m) for g,l in merged[a] for h,m in child[a]}
            merged[a] = set(frontier(sums))
    return merged


def incoming(at_node):
    out = []
    for parent in (0,1):
        switched = {(g+1-parent, l+parent) for g,l in at_node[1-parent]}
        out.append(set(frontier(at_node[parent] | switched)))
    return out


def leaf(v):
    if v is None:
        return ({(0,0)}, {(0,0)})
    return ({(v,0)}, {(0,1-v)})


def classify(at_root, start, gain, loss):
    allowed = [(gain*g+loss*l, (g,l), s) for s in ROOTS[start] for g,l in at_root[s]]
    score = min(c for c,_,_ in allowed)
    pairs = tuple(sorted({p for c,p,_ in allowed if c==score}))
    states = tuple(sorted({s for c,_,s in allowed if c==score}))
    return score, pairs, states


def fixed(root, children, obs):
    """Unrefined tree, all leaves including unknown tips retained explicitly."""
    def visit(v):
        if v in obs:
            return leaf(obs[v])
        joined = combine(visit(y) for y in children[v])
        return joined if v==root else incoming(joined)
    return visit(root)


def enumerate_frontiers(root, children, obs):
    # A retained node has a tuple of children; a terminal stores 0, 1, or None.
    active, sites = {}, {}
    total = 1

    def prune(v):
        nonlocal total
        kids = children.get(v, ())
        if not kids:
            return v, set() if obs[v] is None else {obs[v]}
        total *= binary_count(len(kids))
        parts = [prune(k) for k in kids]
        colours = set().union(*(s for _, s in parts))
        if v != root and len(colours) < 2:
            active[v] = next(iter(colours), None)
            return v, colours
        # Keep even all-missing daughters at the fixed root: a stem above the
        # observed MRCA can change its optimal state relative to the pinned root.
        keep = tuple(k for k,s in parts if s or v == root)
        if len(keep) == 1:
            return keep[0], colours
        if len(keep) > 2:
            sites[v] = keep
        active[v] = keep
        return v, colours

    active.update(obs)
    prune(root)
    effective = prod(binary_count(len(kids)) for kids in sites.values())
    require(effective <= 100_000, "explicit enumeration would exceed this small audit")
    require(total % effective == 0, "nonintegral topology multiplicity")
    multiplicity = total // effective

    def evaluate(v):
        if not isinstance(v, tuple):
            v = active[v]
            if v is None or v in (0,1):
                return leaf(v)
        return incoming(combine(map(evaluate, v)))

    trace = {}
    for picked in product(*(shapes(kids) for kids in sites.values())):
        active.update(zip(sites, picked))
        trace[picked] = combine(map(evaluate, active[root]))
    require(len(trace)==effective, "incomplete census")
    return trace, list(sites), multiplicity


def census(root, children, obs):
    results, sites, multiplicity = enumerate_frontiers(root, children, obs)
    trace = {picked: classify(result, "0", 1, 1)[:2] for picked,result in results.items()}
    counts = Counter(trace.values())
    for key in counts:
        counts[key] *= multiplicity
    sensitive = []
    for i, v in enumerate(sites):
        grouped = defaultdict(set)
        for picked, key in trace.items():
            grouped[picked[:i]+picked[i+1:]].add(key)
        if any(len(values)>1 for values in grouped.values()):
            sensitive.append(v)
    return counts, len(trace), sensitive


def selfcheck():
    # Exhaust assignments for both root states on every full labelled binary tree.
    def brute(tree, obs):
        def walk(v, state):
            if not isinstance(v, tuple):
                return [(0,0)] if obs[v] in (None, state) else []
            ways = []
            for left, right in product((0,1), repeat=2):
                extra = (left+right,0) if state == 0 else (0,2-left-right)
                for a,b in product(walk(v[0],left), walk(v[1],right)):
                    ways.append((a[0]+b[0]+extra[0], a[1]+b[1]+extra[1]))
            return ways
        return [set(walk(tree, state)) for state in (0,1)]

    # Three blocks at the root, four children in one block. Test both pruning
    # below the root and preservation of an unobserved root-level daughter.
    kids = {"r": ("x", "e", "f"), "x": tuple("abcd")}
    def expand(tree, inner):
        if isinstance(tree, tuple):
            return tuple(expand(v, inner) for v in tree)
        return inner if tree == "x" else tree
    topologies = [expand(x,y) for x,y in product(shapes(kids["r"]), shapes(kids["x"]))]
    require(len(set(topologies)) == 45, "bad binary enumeration")
    for pattern in ["01??1?", "11??00", "????11", "010?01", "001101", "1?0???", "??????"]:
        obs = {k: None if v=="?" else int(v) for k,v in zip("abcdef", pattern)}
        full = [brute(t, obs) for t in topologies]
        reduced, _, multiplier = enumerate_frontiers("r", kids, obs)
        for start,(gain,loss) in product(ROOTS, PRICING):
            ref = Counter(classify(t, start, gain, loss) for t in full)
            counts = Counter(classify(t, start, gain, loss) for t in reduced.values())
            require(ref == {k:n*multiplier for k,n in counts.items()}, "brute force mismatch")


def clusters(tree):
    _, kids, tips, source = tree
    below = {}
    for v in reversed(source):
        below[v] = (frozenset([tips[v]]) if v in tips
                    else frozenset.union(*(below[k] for k in kids[v])))
    require(len(set(below.values())) == len(source), "duplicate descendant sets")
    return below


def project(tree, base, additions):
    """Build G5 plus only the specified G6 clades, identified by descendant sets."""
    root, kids, tips, source = tree
    below = clusters(tree)
    reduced = defaultdict(list)
    kept = {root: source[root]}

    def walk(parent, v):
        if below[v] in base or source[v] in additions:
            reduced[parent].append(v)
            kept[v] = source[v]
            parent = v
        for child in kids[v]:
            walk(parent, child)

    for child in kids[root]:
        walk(root, child)
    require(len(kept) == len(base)+len(additions), "unexpected inserted branches")
    return root, reduced, tips, kept


def coding(tips, labels, field, scope):
    obs = {}
    for v, sample in tips.items():
        row = labels[sample]
        value = row[field]
        if ("direct" in scope and row["material_direct"]!="1") or ("screened" in scope and row["possible_issues"]):
            value = ""
        require(value in ("0","1",""), "unknown coding")
        obs[v] = int(value) if value else None
    return obs


def run(tree, labels, field, scope):
    root, kids, tips, source = tree
    obs = coding(tips, labels, field, scope)
    result, n, sites = census(root, kids, obs)
    return result, n, [source[v] for v in sites], sum(v is not None for v in obs.values()), sum(v==1 for v in obs.values())


def target():
    # This import is deliberately delayed until the independent counts exist.
    import sys
    sys.path.insert(0, str(DATA.parent))
    try:
        from tibo.refinement import infer
    finally:
        sys.path.pop(0)
    return infer


def compare(tree, labels, field, scope, expected):
    infer = target()
    root, kids, tips, source = tree
    data = {v: int(labels[k][field]) for v,k in tips.items()
            if labels[k][field] and (scope=="all" or labels[k]["material_direct"]=="1")}
    result = infer({v: kids[v] for v in source}, root, data)
    observed = {(r["cost"], tuple(map(tuple,r["gains_losses"]))): int(r["topologies"])
                for r in result["classes"]}
    require(len(observed)==len(result["classes"]) and observed==expected,
            f"refinement mismatch: {field}, {scope}")


def verify_equivalence(g6, g7):
    require(g6[0] == g7[0] and g6[2] == g7[2], "different root or material map")
    require(clusters(g6) == clusters(g7), "different labelled descendant sets")
    require(g6[3] == g7[3] and all(g6[1][k] == g7[1][k] for k in g6[3]),
            "different node sources or child order")
    print("G6/G7 identical root, terminal mapping, node descendants, sources, child lists:",
          g6[0], len(g6[2]), len(g6[3]), sum(len(g6[1][k]) for k in g6[3]))


def render(pairs):
    return " ".join(f"{g}/{l}" for g,l in pairs)


def grid_records(matrix, tree, labels):
    root, kids, tips, source = tree
    unresolved = sum(len(kids[v])>2 for v in source)
    total = prod(binary_count(len(kids[v])) for v in source)
    for field, scope in product(FIELDS, SCOPES):
        obs = coding(tips, labels, field, scope)
        trace, _, multiplicity = enumerate_frontiers(root, kids, obs)
        unrefined = fixed(root, kids, obs)
        data = {k:v for k,v in obs.items() if v is not None}
        for start,(gain,loss) in product(ROOTS, PRICING):
            minimum, original, _ = classify(unrefined, start, gain, loss)
            classes = Counter(classify(t, start, gain, loss) for t in trace.values())
            require(sum(classes.values())*multiplicity == total, "grid multiplicity error")
            expected = {case:n*multiplicity for case,n in classes.items()}
            records = []
            for (cost,pairs,states),number in sorted(expected.items()):
                require(cost<=minimum, "binary refinement cannot increase the minimum")
                if len(states)>1:
                    by_root = Counter(tuple(classify(t,str(s),gain,loss)[1] for s in states)
                                      for t in trace.values() if classify(t,start,gain,loss)==(cost,pairs,states))
                    print("tied root pairs by root 0 and 1, reduced tree counts:", dict(by_root))
                record = dict(matrix=matrix,field=field,scope=scope,root=start,gain=gain,loss=loss,
                              coded=len(data),positive=sum(data.values()),unknown=len(obs)-len(data),
                              unresolved=unresolved,total_trees=total,trees=number,
                              fraction=Fraction(number,total),root_states=",".join(map(str,states)),
                              minimum=cost,pairs=render(pairs),fixed_minimum=minimum,fixed_pairs=render(original))
                records.append({k:str(v) for k,v in record.items()})
            yield records, expected, data, (gain,loss), ROOTS[start], len(trace)


def compare_grid(tree, case, infer):
    records, expected, data, (gain, loss), allowed, _ = case
    root, kids, _, source = tree
    ans = infer({v:kids[v] for v in source}, root, data, ((0,gain),(loss,0)), allowed)
    got = {(r["cost"],tuple(map(tuple,r["gains_losses"])),tuple(r["root_states"])):int(r["topologies"])
           for r in ans["classes"]}
    require(len(got)==len(ans["classes"]) and got==expected, f"class mismatch {records[0]}")
    require(ans["observed_tips"]==sorted(data) and ans["positive"]==sum(data.values())
            and ans["unknown"]==len(tree[2])-len(data)
            and ans["forks"]==sum(len(kids[k])>2 for k in source)
            and int(ans["topologies"])==sum(expected.values()), "inconsistent setting metadata")
    require(ans["nodes"].keys()==source.keys() and ans["nodes"][root]==sorted({s for _,_,ss in expected for s in ss})
            and all(ans["nodes"][k]==[v] for k,v in data.items()), "root or observed tip state mismatch")
    require(ans["edges"]=={v:dict(parent=u,path="edge" if len(kids[u])==2 else "one_or_more_edges")
                           for u in source for v in kids[u]}, "bad original edge map")
    support = [{g for g,l in pairs} for _,pairs,_ in expected]
    require(ans["possible_gains"] == sorted(set.union(*support)) and
            ans["gains_possible_on_every_tree"] == sorted(set.intersection(*support)),
            f"gain support mismatch {records[0]}")


def r8(labels, compare_main):
    trees = {f"matrix.{name}":subtree(folder, labels)
             for name,folder in (("ena","registry"), ("synthesis","synthesis"), ("balanced","balanced"), ("locus","loci"), ("inferred","inference"))}
    verify_equivalence(trees["matrix.synthesis"], trees["matrix.balanced"])
    expected = []
    tasks = []
    for matrix, tree in trees.items():
        groups = list(grid_records(matrix, tree, labels))
        counts = Counter(len(case[0]) for case in groups)
        nonfixed = sum(any(r["pairs"] != r["fixed_pairs"] or r["minimum"] != r["fixed_minimum"]
                           for r in case[0]) for case in groups)
        decreased = sum(any(int(r["minimum"]) < int(r["fixed_minimum"]) for r in case[0]) for case in groups)
        varying = sum(len({r["minimum"] for r in case[0]})>1 for case in groups)
        print(matrix, "settings", len(groups), "classes", sum(k*v for k,v in counts.items()),
              "class histogram", dict(sorted(counts.items())), "differs from fixed", nonfixed,
              "reduced cost vs fixed", decreased, "varying cost", varying,
              "effective", sorted({case[-1] for case in groups}))
        for case in groups:
            expected.extend(case[0])
            tasks.append((tree, case))
    require(len(tasks)==540, "incomplete settings")
    path = DATA.parent/"build/research/refinement-classes.tsv"
    fields = tuple(expected[0])
    with path.open("rt", encoding="utf8", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        require(tuple(reader.fieldnames or ())==fields, "unexpected TSV schema")
        actual = list(reader)
    def values(items):
        return Counter(tuple(row.values()) for row in items)
    wanted, seen = values(expected), values(actual)
    require(wanted == seen, f"TSV mismatch: missing {next(iter(wanted-seen),None)}, extra {next(iter(seen-wanted),None)}")
    print("verified TSV:", len(tasks), "settings,", len(expected), "rows,", len(fields), "fields")
    for row in expected:
        if row["root_states"]=="0,1":
            print("tied root:", *row.values())
    if compare_main:
        infer = target()
        for tree,case in tasks:
            compare_grid(tree, case, infer)
        print("verified infer classes and gain supports:", len(tasks))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--compare", action="store_true", help="also check tibo.refinement.infer")
    parser.add_argument("--r8", action="store_true", help="verify the 540 settings (R8 method extended to G9/G10) against built refinement-classes.tsv")
    args = parser.parse_args()
    selfcheck()
    labels = index(DATA/"habitat/kew4.tsv", "sample")
    if args.r8:
        return r8(labels, args.compare)
    g5, g6 = [subtree(folder, labels) for folder in ("registry","synthesis")]
    base = set(clusters(g5).values())
    current = clusters(g6)
    require(base < set(current.values()), "not a strict refinement inside the focal subtree")
    additions = {g6[3][v]: len(g) for v,g in current.items() if g not in base}
    print("# new clades and sizes", additions)
    one = project(g6, base, {"k4-n00091"})
    three = project(g6, base, {"k4-n00091","k4-n00183","syn-4a92abf18d9f559420c5"})
    print("tree field scope n positives effective sensitive cost spectrum count total")
    for field, scope in product(("marine", "marine_broad", "submerged"), ("all", "direct")):
        runs = [run(t, labels, field, scope) for t in (g5, g6, one, three)]
        totals = [sum(res.values()) for res,*_ in runs]
        require(totals[0] == 1342575*totals[1] == 3*totals[2] == 45*totals[3], "count ratio")
        for r in ([3] if field=="submerged" else [2,3]):
            require(len(runs[r][0]) == 1 and runs[r][0].keys() == runs[1][0].keys(),
                    "local restriction does not reproduce G6")
        for edition, (result, n, sites, samples, positives) in zip(("G5","G6"), runs[:2]):
            if args.compare:
                compare(g5 if edition=="G5" else g6, labels, field, scope, result)
            for (cost, pairs), count in sorted(result.items()):
                print(edition, field, scope, samples, positives, n, ",".join(sites) or "-",
                      cost, ",".join(f"{a}/{b}" for a,b in pairs), count, sum(result.values()))


if __name__ == "__main__":
    main()
