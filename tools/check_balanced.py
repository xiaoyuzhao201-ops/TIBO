"""Independent G7 counterfactual audit. Only the public tree tables and identifiers enter."""
from collections import Counter, defaultdict
import json
from hashlib import sha256
from itertools import combinations
from pathlib import Path
from types import SimpleNamespace
import sys

sys.path.insert(0,str(Path(__file__).resolve().parent))
from check_synthesis import Source, Witness, data, units, restrict, upper, certify, DATA, PEERS, read, single


def condition(trees,chosen,mapping):
    """Compute all crossings before removing either endpoint of any conflict."""
    initial = {s:{k:frozenset(mapping[s][a] for a in t.below[k]) for k in chosen[s]}
               for s,t in trees.items()}
    seen = {s:frozenset(u.values()) for s,u in mapping.items()}
    excluded = defaultdict(set)
    clashes = 0
    for a,b in combinations(trees,2):
        shared = seen[a] & seen[b]
        left,right = restrict(initial[a],shared),restrict(initial[b],shared)
        # Distinct clusters shared by both sides cannot cross another
        # projected cluster on either side. Search only the remaining pairs.
        by_tip = defaultdict(set)
        for y in right.keys()-left.keys():
            for tip in y:
                by_tip[tip].add(y)
        for x in left.keys()-right.keys():
            for y in set().union(*(by_tip[t] for t in x)):
                if not x <= y and not y <= x:
                    excluded[a].update(left[x])
                    excluded[b].update(right[y])
                    clashes += 1
    return ({s:{k:x for k,x in v.items() if k not in excluded[s]} for s,v in initial.items()},
            clashes,tuple(len(excluded[s]) for s in trees))


def anchor(raw,kept):
    nodes = set(kept) | raw.tip.keys() | {raw.root}
    children = defaultdict(list)
    for k in sorted(nodes-{raw.root}):
        p = raw.parent[k]
        while p not in nodes:
            p = raw.parent[p]
        children[p].append(k)
    return SimpleNamespace(children=children,below=raw.below,root=raw.root,
                           tips=raw.tips,edges=set(kept))


def required(raw,edges,mapping):
    base = anchor(raw,edges["kew4"])
    fixed = {base.below[k] for k in base.edges}
    witness = Witness(edges,mapping)
    assert fixed <= witness.kew
    direct = certify(base,mapping,edges)
    possible = upper(base,mapping,witness.kew-fixed)
    assert direct.keys() <= possible.keys()
    joint = {x for x in possible.keys()-direct.keys()
             if witness.necessary(base,mapping,x,possible[x],PEERS)}
    return fixed | direct.keys() | joint, direct, witness


def reconstruct():
    trees,refs,gates,_,register = data()
    g5 = trees["kew4"]
    baseline = {g5.below[k] for k in g5.edges}
    path = DATA/"kew4/kew4.tsv.gz"
    raw = trees["kew4"] = Source(path)
    original = {raw.below[k]:k for k in raw.parent}
    q = {k:float(v) for k,v in read(path,"id","q1") if v and k in raw.edges}
    majority = {k for k,v in q.items() if v>.5}
    fixed = {original[x] for x in baseline}
    assert fixed <= majority
    frozen6 = Source(DATA/"synthesis/hierarchy.tsv.gz",register)
    six = {frozen6.below[k] for k in frozen6.edges} - baseline
    stats, status = {}, {}
    old,new,certs = {},{},{}
    for exact in (True,False):
        mapping = units(refs,exact)
        for screen in (True,False):
            label = ("screen" if screen else "raw") + ("_exact" if exact else "_overlap")
            chosen = {s:gates[s] if screen else trees[s].edges for s in PEERS}
            for balanced,target in ((False,old),(True,new)):
                chosen["kew4"] = majority if balanced else fixed
                edges, count, removed = condition(trees,chosen,mapping)
                assert fixed <= edges["kew4"].keys()
                result, direct, witness = required(raw,edges,mapping)
                assert baseline <= result
                target[label] = result-baseline
                certs[balanced,label] = (set(edges["kew4"])-fixed,direct)
                if balanced:
                    status[label] = {x:("required" if x in result else "optional" if x in witness.kew
                                       else "absent_in_witness") for x in six}
                    stats[label] = (count,removed,len(result),len(witness.kew))
                del witness
                if balanced:
                    # Add the dropped groups together as a fifth constraint.
                    # No further pruning: all previously retained edges must display.
                    tests = {i:frozenset(mapping["kew4"][x] for x in group)
                             for i,group in enumerate(six-result)}
                    trial = Witness(dict(edges,extra=tests),dict(mapping,extra=mapping["kew4"]))
                    assert six <= trial.kew
                    print("jointly feasible non-required G6 groups",len(tests))
                    del trial
                print("balanced",balanced,label,"clashes / removed / necessary / beyond G5",
                      count, removed, len(result),len(target[label]))
    g6 = set.intersection(*old.values())
    alternative = set.intersection(*new.values())
    g7 = g6 & alternative
    assert {frozen6.below[k] for k in frozen6.edges} == g6|baseline
    removed = g6-g7
    extras = alternative-g6
    print("G6 / balanced / G7 / lost / balanced only",len(g6),len(alternative),len(g7),len(removed),len(extras))
    def opposing(group):
        return {k for k in majority if group & raw.below[k] and not (
            group <= raw.below[k] or raw.below[k] <= group)}
    assert {x for x in g6 if opposing(x)} == removed
    for label in old:
        print(label,"G6 retained",len(g6 & new[label]),"old-only / new-only",
              len(old[label]-new[label]),len(new[label]-old[label]))
    for x in sorted(extras,key=len):
        print("extra",len(x),original.get(x),q.get(original.get(x)), "opposed", opposing(x))
        for balanced,label in certs:
            restore,proof = certs[balanced,label]
            print(" ",balanced,label, x in (new if balanced else old)[label],
                  original.get(x) in restore,proof.get(x))
        print("members",sorted(x)[:6])
    return raw,register,baseline,g6,g7,old,new,certs,original,q,stats,status

def verify():
    raw,register,baseline,g6,g7,old,new,certs,original,q,stats,status = reconstruct()
    directory = DATA/"balanced"
    report = json.loads((directory/"summary.json").read_text())
    tree = Source(directory/"hierarchy.tsv.gz",register)
    assert tree.tips==raw.tips and {tree.below[k] for k in tree.edges}==baseline|g7
    reverse = {v:k for k,v in register.items()}
    def identifier(group):
        return "tbc"+sha256("\0".join(sorted(reverse[x] for x in group)).encode()).hexdigest()[:20]
    src = single(read(directory/"hierarchy.tsv.gz","id","source"))
    for k,members in tree.below.items():
        assert k == (reverse[tree.tip[k]] if k in tree.tip else identifier(members))
        assert src[k] == original.get(members,"syn-"+k[3:])
    assert report["nodes"]==len(tree.parent) and report["added"]==len(g7)
    assert report["internal"]==len(tree.edges)+1
    assert report["polytomies"]==sum(len(v)>2 for v in tree.children.values())
    assert report["largest_fan"]==max(map(len,tree.children.values()))
    for mode,(count,removed,total,projected) in stats.items():
        fields = report["scenarios"][mode]
        assert count==fields["crossings"] and removed==tuple(fields["excluded"][s] for s in ("kew4",*PEERS))
        assert total==fields["strict_projected"] and projected==fields["projected"]
    by_id = {identifier(x):x for x in g6}
    review = list(read(directory/"review.tsv","id","node","tips","retained","max_opposing_q1",*new))
    assert len(review)==len(by_id) and {r[0] for r in review}==by_id.keys()
    for code,node,n,kept,high,*states in review:
        x = by_id[code]
        assert node==original.get(x,"syn-"+code[3:]) and len(x)==int(n)
        assert (x in g7) == (kept=="1")
        assert states == [status[label][x] for label in new]
        opponents = {k for k in raw.edges if not raw.below[k].isdisjoint(x)
                     and not (raw.below[k]<=x or x<=raw.below[k])}
        assert (float(high) if high else None)==max((q[k] for k in opponents if k in q), default=None)
    rows = list(read(directory/"additions.tsv","id","node","tips","treatments","members"))
    modes = {prefix+m for prefix in ("prior_","simultaneous_") for m in new}
    assert len(rows)==len(g7) and {by_id[k] for k,*_ in rows}==g7
    for code,node,n,treat,members in rows:
        x = by_id[code]
        assert members.split(",")==sorted(x) and int(n)==len(x) and src[code]==node
        assert set(treat.split(","))==modes
    print("verified", len(tree.parent),"nodes;",len(review),"review rows;",len(rows),"additions")
    # Recheck the two counterexamples against the G5 split containing each one.
    trees,refs,gates,values,_ = data()
    exact = units(refs,True)
    represented = set().union(*(d.values() for s,d in exact.items() if s!="kew4"))
    g5 = anchor(raw,{original[x] for x in baseline})
    for group in sorted(set.intersection(*new.values())-g6,key=len):
        ancestor = min((k for k in g5.edges|{raw.root} if group <= raw.below[k]),key=lambda k:len(raw.below[k]))
        invisible = [c for c in g5.children[ancestor] if
                     all(exact["kew4"][x] not in represented for x in raw.below[c])]
        print("extra",identifier(group),len(group),"G5 parent",ancestor,"unrepresented children",invisible)
        for c in invisible:
            for a in sorted(raw.below[c]):
                print("missing",a,sorted(refs["kew4"][a]),"overlap only",
                      [(k,sorted(v)) for k,v in refs["nuclear"].items() if v & refs["kew4"][a]])
        for mode in ("screen_exact","raw_exact"):
            restored,direct = certs[True,mode]
            parent,_,_,_,sources = direct[group]["nuclear"]
            relevant = [k for k in restored if raw.below[k] <= raw.below[ancestor] and
                        (k==parent or any(raw.below[c]<=raw.below[k] for c in invisible))]
            print(mode,"covering Kew edges",[(k,q[k]) for k in sorted(relevant)],
                  "Z24",[(k,values["nuclear"][k]) for k in sources])


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("run without -O")
    verify()

