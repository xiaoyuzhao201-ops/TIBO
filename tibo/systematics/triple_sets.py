"""All peer triplets on registered identifiers, counted with exact integer bitsets.

For fixed i,j, a third tip k lies (0) outside their MRCA, (1) in i's
child of that MRCA, (2) in j's child, or (3) in another child. Thus
ij|k, ik|j, jk|i, unresolved are mutually exclusive and exhaustive.
The i<j<k masks store *all* disagreements even for large input trees.
"""
from collections import Counter, defaultdict
from itertools import combinations
from math import comb
from . import ensure
from .genetic import match
from .materials import STUDIES
from .placement import screened
from .triples import call

STATES = ("same","conflict","unresolved")


def indices(mask):
    while mask:
        b = mask & -mask
        yield b.bit_length()-1
        mask ^= b


def orientations(tree, samples):
    """Each unordered pair occurs at exactly one fork, in different child subtrees."""
    bits = {sample:1 << i for i,sample in enumerate(samples)}
    ensure(len(bits)==len(samples) and bits.keys()<=tree.leaf.keys(),"ambiguous peer coordinates")
    below, matrix = {}, {}
    all_bits=(1<<len(bits))-1
    for k in reversed(tree.pre):
        parts = [below[c] for c in tree.children[k] if below[c]]
        below[k] = bits.get(tree.records[k]["sample"],0) | sum(parts)
        outside = all_bits ^ below[k]
        for x,y in combinations(parts,2):
            for i in indices(x):
                for j in indices(y):
                    if i < j:
                        matrix[i,j] = (outside,x,y)
                    else:
                        matrix[j,i] = (outside,y,x)
    ensure(len(matrix)==comb(len(bits),2),"omitted peer comparison")
    return matrix


def compare(left, right, a, b, clean, anchors, exact, placements):
    """Comparison in *a* order. Restrict k>other to count a focal triplet once."""
    n = len(a)
    u = (1<<n)-1
    def mask(values):
        return sum(1<<i for i,x in enumerate(a) if x in values)
    ls,rs = orientations(left,a), orientations(right,b)
    valid,common,strict = map(mask,(clean,anchors,exact))
    totals, per_tip = Counter(),defaultdict(Counter)
    after = [u ^ ((1<<(i+1))-1) for i in range(n)]
    conflicts,examples = {},{}
    for (i,j), (l0,l1,l2) in ls.items():
        r0,r1,r2 = rs[i,j]
        domain = u ^ ((1<<i)|(1<<j))
        shared = (l0|l1|l2) & (r0|r1|r2) & domain
        same = ((l0&r0)|(l1&r1)|(l2&r2)) & domain
        disagree = shared ^ same
        unflagged = valid if a[i] in clean and a[j] in clean else 0
        if stored := (disagree & after[j]):
            conflicts[i,j]=stored
        for state,v in zip(STATES,(same,disagree,domain ^ shared)):
            only = v & after[j]
            totals[state] += only.bit_count()
            totals["unflagged_"+state] += (only & unflagged).bit_count()
            for x,y in ((i,j),(j,i)):
                if a[x] not in placements:
                    continue
                local = v & after[y]
                if not local:
                    continue
                for mode,pool,anchor in (("full",anchors,common),("exact",exact,strict)):
                    info = per_tip[a[x],mode]
                    info[state] += local.bit_count()
                    hits = local & anchor if a[y] in pool else 0
                    info["anchored_"+state] += hits.bit_count()
                    info["unflagged_"+state] += (hits & unflagged).bit_count()
        # Retain one strongest witness per participating tip in the readable table.
        if disagree and n>=100:
            for x,y in ((i,j),(j,i)):
                for rank,pool in ((3,strict),(2,common),(1,u)):
                    if pool & (1<<y) and (rest:=disagree & pool):
                        good = rest & unflagged
                        z = next(indices(good or rest))
                        candidate = (-rank,-bool(good),tuple(sorted((x,y,z))))
                        if x not in examples or candidate<examples[x]:
                            examples[x]=candidate
                        break
    ensure(sum(totals[x] for x in STATES)==comb(n,3),"missing triplet")
    ensure(sum(v.bit_count() for v in conflicts.values())==totals["conflict"],"lost conflict")
    for x in placements:
        for mode in ("full","exact"):
            ensure(sum(per_tip[x,mode][state] for state in STATES)==comb(n-1,2),"missing focal triplet")
    selected = ({v[2] for v in examples.values()} if n>=100 else
                {(i,j,k) for (i,j),v in conflicts.items() for k in indices(v)})
    return totals,per_tip,conflicts,sorted(selected)


def witness(s,t,scheme,left,right,paired,shared,anchors,clean,triple):
    def outcome(tree, labels):
        nodes = {(x,y):tree.mrca([labels[x],labels[y]]) for x,y in combinations(triple,2)}
        return call(tree,nodes,triple)
    p,m=outcome(left,{x:x for x in triple})
    q,n=outcome(right,paired)
    ensure("unresolved" not in (p,q) and p!=q,"bad conflict example")
    return dict(left=s,right=t,scheme=scheme,abc=",".join(triple),peer_abc=",".join(paired[x] for x in triple),
                **dict(zip("abc",map(shared.get,triple))),left_pair=p,right_pair=q,left_mrca=m,right_mrca=n,
                kew_anchors=sum(x in anchors for x in triple),unflagged=int(all(x in clean for x in triple)))


def evaluate(c,keys,pair_rows,extras=None):
    """Number and store each resolved disagreement once per source pair and scheme."""
    by_pair={(r["left"],r["sample"],r["right"],r["scheme"]):r for r in pair_rows}
    result,examples,index,packed={ },[],[],[]
    for s,t in combinations(STUDIES[1:],2):
        paired=match(keys[s],keys[t])
        if len(paired)<3:
            continue
        ensure(all(keys[s][x]==keys[t][y] for x,y in paired.items()),"requires separate exact peer tests")
        a=sorted(paired)
        b=[paired[x] for x in a]
        clean={x for x,y in paired.items() if not any(c.samples[study][v].get(k)
              for study,v in ((s,x),(t,y)) for k in ("possible_issues","review_flag"))}
        placements={x for x in paired if (s,x,t,"full") in by_pair}
        shared={x:",".join(sorted(keys[s][x])) for x in paired}
        def common(links):
            inv={v:k for k,v in links[s].items()}
            return {x for x,y in paired.items() if x in inv and links[t].get(inv[x])==y}
        anchors,exact=common(c.ena.links),common(c.ena.complete)
        ensure(exact<=anchors and not placements & anchors,"inconsistent anchors")
        index.extend(dict(left=s,right=t,ordinal=i,sample=x,peer=b[i],keys=shared[x],
                          unflagged=int(x in clean),anchor=int(x in anchors),exact=int(x in exact))
                     for i,x in enumerate(a))
        for scheme in ("full","screened"):
            left,right=c.trees[s],c.trees[t]
            if scheme=="screened":
                left,right=screened(s,left),screened(t,right)
            total,per_tip,disagreements,selected=compare(left,right,a,b,clean,anchors,exact,placements)
            packed.extend(dict(left=s,right=t,scheme=scheme,i=i,j=j,k_hex=format(v,"x"))
                          for (i,j),v in sorted(disagreements.items()))
            examples.extend(witness(s,t,scheme,left,right,paired,shared,anchors,clean,[a[i] for i in tri])
                            for tri in selected)
            result[s+"-"+t+"-"+scheme]=dict(paired=len(a),unflagged=len(clean),three_way=len(anchors),
                exact_three_way=len(exact),triples=comb(len(a),3),listed_conflicts=len(selected),**dict(total))
            for x in placements:
                for mode in (("full","exact") if scheme=="full" else ("screened",)):
                    entry=by_pair[s,x,t,mode]
                    counts=per_tip[x,"exact" if mode=="exact" else "full"]
                    for prefix in ("","anchored_","unflagged_"):
                        for state in STATES:
                            entry[prefix+state]=counts[prefix+state]
                    entry["status"]=("no_overlap" if not entry["overlap"] else
                        "anchor_conflict" if counts["anchored_conflict"] else
                        "peer_conflict" if counts["conflict"] else "overlap_only")
    if extras is not None:
        extras.update({"peer-index.tsv":index,"conflict-sets.tsv":packed})
    return examples,result
