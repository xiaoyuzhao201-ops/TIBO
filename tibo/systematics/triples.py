"""Re-check agreement inside a shared placement cell on direct molecular identifiers."""
from collections import Counter, defaultdict
from itertools import combinations
from math import comb
from . import ensure
from .genetic import match
from .materials import STUDIES
from .placement import screened


def table(tree, mapping):
    return {(a,b): tree.mrca([mapping[a],mapping[b]]) for a,b in combinations(sorted(mapping),2)}


def call(tree, nodes, triple):
    """On a rooted tree there is either one deepest pair, or an unresolved three-way tie."""
    a,b,c = triple
    ab,ac,bc = nodes[a,b],nodes[a,c],nodes[b,c]
    if ab == ac == bc:
        return "unresolved", ""
    if ab == ac:
        return "bc|a", bc
    if ab == bc:
        return "ac|b", ac
    ensure(ac == bc and tree.depth[ab] > tree.depth[ac], "invalid MRCA triple")
    return "ab|c", ab


def evaluate(c, keys, pair_rows):
    """All direct peer comparisons, not just the subset projected to Kew."""
    result, examples = {}, []
    by_pair = {(r["left"],r["sample"],r["right"],r["scheme"]):r for r in pair_rows}
    for s,t in combinations(STUDIES[1:], 2):
        paired = match(keys[s], keys[t])
        if len(paired) < 3:
            continue
        shared = {x:",".join(sorted(keys[s][x] & keys[t][y])) for x,y in paired.items()}
        clean = {x for x,y in paired.items()
                 if not any(c.samples[study][v].get(k) for study,v in ((s,x),(t,y))
                            for k in ("possible_issues","review_flag"))}
        placements = {x for x in paired if (s,x,t,"full") in by_pair}
        equal = {x:y for x,y in paired.items() if keys[s][x] == keys[t][y]}
        ensure(equal == paired, "for non-identical peer sets recompute exact peer triples separately")
        for scheme in ("full","screened"):
            left,right = c.trees[s], c.trees[t]
            if scheme == "screened":
                left, right = screened(s,left), screened(t,right)
            a,b = table(left,{x:x for x in paired}), table(right,paired)
            totals, counter = Counter(), defaultdict(Counter)
            anchors = {}
            for mode in ("full","exact"):
                links = c.core.complete if mode == "exact" else c.core.links
                inverse = {v:k for k,v in links[s].items()}
                anchors[mode] = {x for x,y in paired.items()
                                 if x in inverse and links[t].get(inverse[x])==y}
            for triple in combinations(sorted(paired),3):
                p, m = call(left,a,triple)
                q, n = call(right,b,triple)
                conflict = "unresolved" not in (p,q) and p != q
                state = "conflict" if conflict else ("unresolved" if "unresolved" in (p,q) else "same")
                totals[state] += 1
                good = all(x in clean for x in triple)
                if good:
                    totals["unflagged_" + state] += 1
                if conflict:
                    examples.append(dict(left=s,right=t,scheme=scheme,abc=",".join(triple),
                        peer_abc=",".join(paired[x] for x in triple), **dict(zip("abc",map(shared.get,triple))),
                        left_pair=p,right_pair=q,left_mrca=m,right_mrca=n,
                        kew_anchors=sum(x in anchors["full"] for x in triple),unflagged=int(good)))
                for x in triple:
                    if x not in placements:
                        continue
                    for mode in (("full","exact") if scheme=="full" else ("screened",)):
                        counts = counter[x,mode]
                        counts[state] += 1
                        if all(v in anchors["exact" if mode=="exact" else "full"] for v in triple if v!=x):
                            counts["anchored_"+state] += 1
                            if good:
                                counts["unflagged_"+state] += 1
            ensure(sum(totals[x] for x in ("same","conflict","unresolved")) == comb(len(paired),3),
                   "missing triple")
            result[s+"-"+t+"-"+scheme] = dict(paired=len(paired), unflagged=len(clean),
                three_way=len(anchors["full"]), exact_three_way=len(anchors["exact"]),
                triples=comb(len(paired),3), **dict(totals))
            for (x,mode),r in counter.items():
                entry = by_pair[s,x,t,mode]
                for name in ("","anchored_","unflagged_"):
                    for state in ("same","conflict","unresolved"):
                        entry[name+state] = r[name+state]
                entry["status"] = ("no_overlap" if not entry["overlap"] else
                                   "anchor_conflict" if r["anchored_conflict"] else
                                   "peer_conflict" if r["conflict"] else "overlap_only")
    return examples, result
