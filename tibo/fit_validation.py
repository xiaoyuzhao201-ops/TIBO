"""Portable checks of a supplied quartet search space and sensitivity tables.

These tests re-solve the recorded weighted DAG. Verifying the source of
the weights and the completeness of its split set are separate audits.
"""
from collections import Counter,defaultdict
from itertools import groupby
from math import comb
from .locus_science import checked_paths
from .systematics import rows
from .validate import require


def weighted_dag(file,fit,ntips):
    """For each node, sum products over tied maxima; propagate contexts downwards."""
    masks=[]
    values=[]
    ways=[]
    choices=[]
    claims=[]
    index={}
    narcs=0
    allowed=((1<<ntips)-1)^(1<<(fit["pivot"]-1))
    limit=fit["total"]*2
    for x,entries in groupby(rows(file),key=lambda z:z["id"]):
        k=len(masks)
        require(str(k)==x,"nonconsecutive partition nodes")
        group=list(entries)
        first=group[0]
        visits=int(first["uses"])
        require(0<=visits<=fit["solutions"],"impossible occurrence count")
        if first["tip"]:
            label=int(first["tip"])
            require(len(group)==1 and 1<=label<=ntips and not first["a"] and not first["b"] and
                    first["value"]=="0" and first["optimal_subtree"]=="1","incorrect terminal row")
            mask=1<<(label-1)
            best=0
            count=1
            opt=[]
        else:
            mask=0
            scores={}
            marked=set()
            for row in group:
                a,b=int(row["a"]),int(row["b"])
                weight=int(row["value"])
                require(0<=a<k and 0<=b<k and not masks[a]&masks[b] and 0<=weight<=limit and
                        row["uses"]==first["uses"] and not row["tip"] and row["optimal_subtree"] in ("0","1"),
                        "invalid partition")
                key=(min(a,b),max(a,b))
                union=masks[a]|masks[b]
                require((not mask or mask==union) and key not in scores,"inconsistent children")
                mask=union
                scores[key]=values[a]+values[b]+weight
                if row["optimal_subtree"]=="1":
                    marked.add(key)
                narcs+=1
            best=max(scores.values())
            opt=[key for key,v in scores.items() if v==best]
            count=sum(ways[a]*ways[b] for a,b in opt)
            require(set(opt)==marked and best<=limit,"wrong optimal partitions")
        require(mask&allowed==mask and mask not in index,"duplicate or invalid cluster")
        index[mask]=k
        masks.append(mask)
        values.append(best)
        ways.append(count)
        choices.append(opt)
        claims.append(visits)
    require(len(masks)==fit["clusters"] and narcs==fit["partitions"] and masks[-1]==allowed and
            values[-1]==2*fit["score"] and ways[-1]==fit["solutions"],"incorrect DAG dimensions, optimum or multiplicity")
    contexts=[0]*len(masks)
    contexts[-1]=1
    for i in reversed(range(len(masks))):
        require(contexts[i]*ways[i]==claims[i],"invalid split inclusion count")
        for a,b in choices[i]:
            contexts[a]+=contexts[i]*ways[b]
            contexts[b]+=contexts[i]*ways[a]
    require(sum(claims)==(2*ntips-3)*ways[-1],"incomplete optimal split counts")
    return index,choices,claims


def verify_variants(o,base,labels,index,choices,claims,solutions):
    """Every distinct optimal ingroup resolution occurs once per exterior context."""
    from .systematics.tree import Index
    full=(1<<len(labels))-1
    root=index[full]
    ways=[]
    for j in range(root+1):
        if not choices[j]:
            ways.append(1)
        elif claims[j]:
            ways.append(sum(ways[a]*ways[b] for a,b in choices[j]))
        else:
            ways.append(0)
    count=ways[root]
    require(claims[root]==solutions and count and solutions%count==0,"invalid ingroup context count")
    alternatives=Counter()
    for v in o["variants"]:
        path=checked_paths(v,base)["tree"]
        tree=Index(rows(path))
        require(tree.leaf.keys()==labels.keys(),"different projected sample sets")
        current={}
        splits=[]
        for k in reversed(tree.pre):
            if sample:=tree.records[k]["sample"]:
                current[k]=labels[sample]
            else:
                a,b=(current.pop(c) for c in tree.children[k])
                current[k]=a|b
                i=index.get(a|b)
                require(i is not None and claims[i] and tuple(sorted((index[a],index[b]))) in choices[i],
                        "nonoptimal anchor alternative")
                splits.append(i)
        alternatives[tuple(sorted(splits))]+=1
    require(len(alternatives)==count and set(alternatives.values())=={solutions//count},
            "missing or repeated tied ingroup alternative")


def roster(fit,ensemble,paths,cache,ordinals,extensions=(),base=None):
    raw=cache[ensemble["reference"]][0]
    out,register=cache[fit["screened"]]
    n=len(raw.tips)
    labels={s:1<<i for i,s in enumerate(ordinals)}
    index,choices,claims=weighted_dag(paths["weights"],fit,n+ensemble["externalCount"])
    for o in extensions:
        verify_variants(o,base,labels,index,choices,claims,fit["solutions"])
    # The representative is determined by row order even when several
    # maximizing subtrees exist. All optimal counts remain available.
    selected=set()
    todo=[len(choices)-1]
    while todo:
        i=todo.pop()
        require(i not in selected and claims[i]>0,"invalid canonical traversal")
        selected.add(i)
        if choices[i]:
            todo.extend(choices[i][0])
    if fit["format"]=="quartet-search-2":
        full=(1<<n)-1
        require(full in index and claims[index[full]]==fit["solutions"] and
                all((v&full) in (0,v,full) for v in index),"incompatible reference boundary")
    ids={}
    for k in reversed(raw.pre):
        sample=raw.records[k]["sample"]
        if sample:
            mask=labels[sample]
        else:
            a,b=(ids[t] for t in raw.children[k])
            mask=a|b
            pair=tuple(sorted((index[a],index[b])))
            require(mask in index and index[mask] in selected and choices[index[mask]] and
                    pair==choices[index[mask]][0],"fitted branch differs from canonical traceback")
        ids[k]=mask
    link={s:r.get("source",s) for s,r in register.items()}
    require(len(link)==n and set(link.values())==labels.keys(),"screened terminal roster differs")
    edge_ids={v:k for k,v in ids.items()}
    held=set()
    below={}
    for k in reversed(out.pre):
        sample=out.records[k]["sample"]
        mask=labels[link[sample]] if sample else sum(below.pop(x) for x in out.children[k])
        require(mask in edge_ids,"screened hierarchy contains a novel branch")
        held.add(edge_ids[mask])
        below[k]=mask
    projection={k:index[ids[k]] for k in raw.pre if k!=raw.root and raw.children[k]}
    internal={i:int(i in selected) for i,p in enumerate(choices[:-1]) if p}
    require(sum(internal.values())==n+ensemble["externalCount"]-3,"fitted internal split count")
    return projection,held,internal,claims


def deletions(fit,paths,ensemble_files,projection,held,internal,claims):
    genes=[]
    contributions=[]
    for m,x in zip(rows(ensemble_files["manifest"]),rows(paths["fitted"]),strict=True):
        total,score=int(x["total"]),int(x["shared"])
        require(x["locus"]==m["locus"] and total==comb(int(m["tips"]),4) and 0<=score<=total,
                "inconsistent per-gene fit denominator")
        genes.append(m["locus"])
        contributions.append((total,score))
    require(tuple(map(sum,zip(*contributions)))==(fit["total"],fit["score"]),"wrong per-gene score total")
    n=len(genes)
    tests={"complete":()}
    tests.update({"omit."+x:(j,) for j,x in enumerate(genes)})
    tests.update({"keep.half."+str(s):range(1-s,n,2) for s in range(2)})
    tests.update({"omit.tenth."+str(s):range(s,n,10) for s in range(10)})
    table={}
    for (key,missing),r in zip(tests.items(),rows(paths["deletions"]),strict=True):
        diff=sum(contributions[j][0] for j in missing)
        loss=sum(contributions[j][1] for j in missing)
        total=fit["total"]-diff
        orig=fit["score"]-loss
        opt=int(r["optimum"])
        require(key==r["test"] and int(r["kept"])==n-len(missing) and int(r["total"])==total and
                int(r["full_solution"])==orig and orig<=opt<=total and int(r["gain"])==opt-orig and
                int(r["solutions"])>0,"wrong deletion objective or denominator")
        if key=="complete":
            require(opt==orig and int(r["solutions"])==fit["solutions"],"full score changed")
        table[key]=r
    expected=defaultdict(dict)
    observed=Counter()
    balance=Counter()
    seen=set()
    complete={i:w for i,w in enumerate(claims) if i in internal and w!=internal[i]*fit["solutions"]}
    nodes={str(v):k for k,v in projection.items()}
    for d in rows(paths["deviations"]):
        test=d["test"]
        idx=d["cluster"]
        require(test in table and int(idx) in internal and idx==str(int(idx)) and (test,idx) not in seen,
                "unknown or repeated changed split")
        ways=int(table[test]["solutions"])
        x=int(d["uses"])
        require(d["in_full"]==str(internal[int(idx)]) and 0<=x<=ways and x!=ways*int(d["in_full"]) and
                d["node"]==nodes.get(idx,""),"invalid deviation")
        if test=="complete":
            require(complete.pop(int(idx),None)==x,"deviation disagrees with full-panel optimal counts")
        if d["node"]:
            require(d["in_full"]=="1","different reference for changed branch")
            expected[d["node"]][test]="C" if x else "-"
        balance[test]+=x-ways*int(d["in_full"])
        observed[test]+=1
        seen.add((test,idx))
    require(not complete,"missing full-panel deviation")
    require(not any(balance.values()),"unbalanced split changes after omission")
    records=[Counter() for _ in range(n+12)]
    for (k,cluster),r in zip(projection.items(),rows(paths["branches"]),strict=True):
        marks=r["loo"]+r["halves"]+r["tenths"]
        require(k==r["node"] and cluster==int(r["cluster"]) and len(r["loo"])==n and len(r["halves"])==2
                and len(r["tenths"])==10 and set(marks)<=set("FC-") and
                [r["loo"].count(s) for s in "FC-"]==[int(r[x]) for x in ("forced","conditional","absent")] and
                r["halves"].count("F")==int(r["forced_in_halves"]) and
                r["tenths"].count("F")==int(r["forced_in_tenths"]),"invalid branch deletion summary")
        if k in held:
            require(claims[cluster]==fit["solutions"],"retained branch is not forced in every optimum")
            require(set(r["loo"])=={"F"},"retained branch is not forced after every single omission")
            if fit["format"]=="quartet-search-2":
                require(set(marks)=={"F"},"retained branch is not forced after each block deletion")
        for i,(label,state) in enumerate(zip(list(tests)[1:],marks,strict=True)):
            require(expected[k].get(label,"F")==state,"inconsistent deletion split ledger")
            records[i][state]+=1
    for r,counts in zip(list(table.values())[1:],records,strict=True):
        require([counts[k] for k in "FC-"]==[int(r[x]) for x in ("forced","conditional","absent")] and
                int(r["split_changes"])==observed[r["test"]],"wrong deletion totals")
    forced=sum(claims[i]==fit["solutions"] for i in projection.values())
    require(all(claims[i]>0 for i in projection.values()) and
            int(table["complete"]["forced"])==forced and int(table["complete"]["conditional"])==len(projection)-forced
            and int(table["complete"]["absent"])==0 and
            int(table["complete"]["split_changes"])==observed["complete"],"invalid full-panel branch counts")
    for r in rows(ensemble_files["evidence"]):
        if r["node"] in held:
            require(r["strict_after_any_one"]=="1","retained branch fails local deletion test")


def verify_fits(doc,cache,base):
    panels={e["id"]:e for e in doc.get("ensembles",())}
    results={}
    for f in doc.get("inferences",()):
        paths=checked_paths(f,base)
        e=panels[f["ensemble"]]
        ordered=panels[e["recountOf"]] if "recountOf" in e else e
        origin=cache[ordered["reference"]][0]
        ordinals=origin.tips
        if "selectedFrom" in e:
            from .subset_science import ordinals as selection
            parent=cache[panels[e["selectedFrom"]]["reference"]][0]
            ordinals=selection(parent,origin)
        extensions=[o for o in doc.get("extensions",()) if o.get("fit")==f["id"]]
        projection,held,internal,claims=roster(f,e,paths,cache,ordinals,extensions,base)
        deletions(f,paths,checked_paths(e,base),projection,held,internal,claims)
        results[f["id"]]=f["partitions"]
    return results
