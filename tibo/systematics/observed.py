"""G14 classification on the study subset with guaranteed pairwise co-occurrence.

Membership in the register is frozen before projection. Decisions use numeric
coverage, searches, held-out tests and actual crossings. No name fields enter.
"""
from collections import Counter,defaultdict
from hashlib import sha256
from . import DATA,GEN,rows,ensure,check_file
from .tree import Index
from .genetic import project
from .compare import signature,Crossings
from ..validate import read

SIZE=17836
PEERS=("nuclear","chen","onekp")
DIR=DATA/"dense"


def selected(folder=DIR):
    catalog={}
    inputs=list(rows(folder/"register.tsv"))
    for i,r in enumerate(inputs,1):
        kept=int(r["even"])>=89 and int(r["odd"])>=89
        role="external" if i>20475 else "restricted" if kept else "omitted"
        ensure(r["role"]==role and int(r["tip"])==i and 0<=int(r["even"])<=177 and 0<=int(r["odd"])<=176,
               "incorrect coverage threshold")
        serial=(len(catalog)+1 if kept else None) if i<=20475 else SIZE+(i-20475)
        ensure(r["label"]==(str(serial) if serial else ""),"wrong subset ordinal")
        if role=="restricted":
            catalog[f"k4-s{i:05d}"]=serial
    ensure(len(inputs)==20485 and len(catalog)==SIZE,"incomplete dense register")
    return catalog


def final(folder,stage):
    sub=folder/stage
    steps=sorted(sub.glob("step[0-9]*"),key=lambda p:int(p.name[4:]))
    ensure(steps and all(p.name=="step"+str(i) for i,p in enumerate(steps,1)),"missing constrained fit")
    record=read(steps[-1]/"summary.json")
    ensure(record["boundary"]==SIZE and record["studies"]==stage and not record["missing_neighbours"]
           and int(record["ties"])>0 and record["round"]==len(steps),"incomplete stationary fit")
    for i in range(int(record["ties"])):
        state=read(sub/f"probe-{len(steps)}-{i}/summary.json")
        ensure(state["sweeps"]==1 and state["score"]==record["score"] and not state["improvement"],
               "missing stationary terminal probe")
    return steps[-1],record


def grade(r,key):
    field=key+"_"
    decisive=int(r[field+"decisive"])
    status=("missing" if not decisive else "robust" if int(r[field+"strict_after_any_one"]) else
            "majority" if int(r[field+"strict_mean"]) else "minority_or_equal")
    a,b,c=(int(r[field+"quartets_"+s]) for s in ("ab","ac","bc"))
    pooled=("missing" if not a+b+c else "better" if a>max(b,c) else "tie" if a==max(b,c) else "worse")
    ensure(r[key]==status and r[field+"pooled"]==pooled and (a+b+c>0)==(decisive>0),
           "inconsistent local support")
    return status=="robust" and pooled=="better"


def half(folder,number):
    stage="half"+str(number)
    _,info=final(folder,stage)
    home=folder/"analysis"/stage
    trial=read(home/"summary.json")
    count=int(info["ties"])
    ensure(trial["representatives"]==count and trial["score"]==info["score"] and trial["fold"]==number and
           trial["training"]==177-number and trial["test"]==176+number and
           trial["denominator"]==final(folder,"half"+str(1-number))[1]["total"],
           "mismatched held-out experiment")
    grouped=defaultdict(list)
    by={}
    for r in rows(home/"edges.tsv.gz"):
        key=r["split_sha256"]
        passed=all([grade(r,"train"),grade(r,"test")])
        ensure(int(r["passes"])==int(passed) and 0<int(r["found"])<=count,"incomplete half comparison")
        grouped[key].append(passed)
        if r["representative"]=="1":
            ensure(key not in by,"duplicate held-out branch")
            by[key]=r
    for key,r in by.items():
        tests=grouped[key]
        ensure(len(tests)==int(r["neighbourhoods"]) and
               int(r["passes_all"])==int(int(r["found"])==count and all(tests)),
               "invalid combined held-out assessment")
    ensure(len(by)==SIZE-2 and len(grouped)==trial["unique_splits"] and
           sum(int(r["passes_all"]) for r in by.values())==trial["robust_heldout"],
           "incomplete half data")
    return by


def complete(home,metadata):
    searches=list(rows(home/"omissions/searches.tsv"))
    first=searches[0]
    ensure(len(searches)==366 and first["test"]=="complete" and int(first["solutions"])==int(metadata["ties"]),
           "missing deletion results")
    contested=set()
    for r in rows(home/"omissions/deviations.tsv.gz"):
        if r["test"]!="complete":
            break
        if r["node"]:
            ensure(r["in_full"]=="1" and 0<int(r["uses"])<int(first["solutions"]),"invalid tie sensitivity")
            contested.add(r["node"])
    ensure(len(contested)==int(first["conditional"]),"incomplete list of contingent splits")
    return contested


def full_branches(home):
    primary={}
    groups=defaultdict(list)
    for r in rows(home/"full/branches.tsv.gz"):
        key=r["split_sha256"]
        passes=all([grade(r,"half0"),grade(r,"half1")])
        groups[key].append(passes)
        if r["representative"]=="1":
            ensure(key not in primary,"duplicate complete fit")
            primary[key]=r
    ensure(len(primary)==SIZE-2,"missing complete split")
    return primary,groups


def compare_peers(raw):
    register=list(rows(DATA/"extent/units.tsv.gz"))
    for study in PEERS:
        other=Index(dict(id=r["id"],parent=r["parent"],sample=r["sample"]) for r in rows(GEN/(study+".tsv.gz")))
        match={r["kew4"]:r[study] for r in register if r["kew4"] in raw.leaf and r[study]}
        ensure(len(set(match.values()))==len(match) and set(match.values())<=other.leaf.keys(),"wrong shared sample map")
        yield study,(len(match),project(raw,other,match))


def assess(tree,serial,folder=DIR):
    home=folder/"analysis"
    _,meta=final(folder,"full")
    contested=complete(home,meta)
    full,groups=full_branches(home)
    halves=[half(folder,i) for i in (0,1)]
    comparisons=dict(compare_peers(tree))
    support={r["node"]:r for r in rows(home/"full/evidence.tsv.gz")}
    directions={r["node"]:r for r in rows(home/"roots/directions.tsv.gz")}
    deletion={r["node"]:r for r in rows(home/"omissions/branches.tsv.gz")}
    keys={v for v in tree.pre if v!=tree.root and tree.children[v]}
    ensure(support.keys()==directions.keys()==deletion.keys()==keys and len(keys)==SIZE-2 and
           contested<=keys and tree.leaf.keys()==serial.keys(),"incomplete coverage test")
    for k in tree.pre:
        if k not in keys:
            continue
        tips=tree.descendants(k)
        mask=sum(1<<(serial[x]-1) for x in tips)
        key=sha256(mask.to_bytes(2560,"little")).hexdigest()
        r=full[key]
        e=support[k]
        d=deletion[k]
        v=directions[k]
        ensure(k==r["node"] and len(tips)==int(r["tips"]) and tree.records[k]["q1"]==e["q_ab"]
               and int(e["genes"])==353 and int(v["total"])>=1 and int(v["stable"])==int(not v["excluded_by"])
               and len(d["loo"])==353 and set(d["loo"])<=set("FC-")
               and [d["loo"].count(x) for x in "FC-"]==[int(d[f]) for f in ("forced","conditional","absent")]
               and len(d["halves"])==2 and len(d["tenths"])==10 and set(d["halves"]+d["tenths"])<=set("FC-"),
               "invalid support or omission mask")
        reasons=[]
        def screen(test,reason):
            if not test:
                reasons.append(reason)
        screen(k not in contested,"tie")
        screen(all(groups[key]),"half_support")
        screen(d["forced"]=="353","locus_omission")
        screen(d["halves"]=="FF","fixed_halves")
        screen(d["tenths"]=="F"*10,"fixed_tenths")
        screen(v["stable"]=="1","direction")
        info=dict(node=k,tips=len(tips),split_sha256=key,neighbourhoods=len(groups[key]),
                  q1=e["q_ab"],decisive=e["decisive"],gcf=e["gcf"],strict_after_any_one=e["strict_after_any_one"],
                  forced=d["forced"],halves=d["halves"],tenths=d["tenths"],direction=v["stable"])
        for i,table in enumerate(halves):
            result=table.get(key)
            if result:
                ensure(int(result["tips"])==len(tips),"mismatched split size")
            label="fold"+str(i)
            info[label]=result["node"] if result else ""
            info[label+"_pass"]=int(result["passes_all"]) if result else ""
            screen(result and result["passes_all"]=="1",label+("_test" if result else "_absent"))
        for study,(n,table) in comparisons.items():
            status,observed,opposite=table.get(k,("unassessed",0,[]))
            info[study]=status
            info[study+"_tips"]=observed
            info[study+"_shared"]=n
            screen(status!="conflict","crossing_"+study)
        if not reasons:
            ensure(e["strict_after_any_one"]=="1","two robust halves must imply robust whole")
        yield dict(**info,decision="retained" if not reasons else "unresolved",failures=",".join(reasons))


def identifiers(raw):
    registry={r["sample"]:r["id"] for r in rows(DATA/"reference/registry4.tsv.gz")}
    result={}
    for k in raw.pre:
        if raw.children[k]:
            uid="tbc"+signature(registry[s] for s in raw.descendants(k))
        else:
            uid=registry[raw.records[k]["sample"]]
        result[k]=uid
    ensure(len(result)==len(set(result.values())),"duplicate group key")
    return result


def hierarchy(tree,ids):
    for k in tree.pre:
        yield dict(id=ids[k],parent=ids.get(tree.parent[k],""),sample=ids[k] if not tree.children[k] else "",
                   source=k,tips=tree.n(k),q1=tree.records[k].get("q1",""))


def screen(folder=DIR):
    base=folder/"analysis/full/candidate.tsv.gz"
    t=Index(rows(base))
    serial=selected(folder)
    ids=identifiers(t)
    report=[dict(id=ids[r["node"]],**r) for r in assess(t,serial,folder)]
    kept={r["node"] for r in report if r["decision"]=="retained"}
    tree=Index(t.contraction({t.root,*t.leaf.values(),*kept}))
    ensure(tree.tips==t.tips and len(tree.pre)==len(kept)+SIZE+1,"candidate projection")
    status=Counter(k for r in report for k in r["failures"].split(",") if k)
    summary=dict(method="g14-common-observation-1",labels_used=False,units=len(tree.tips),eligibility_omitted=20475-SIZE,
              tested=len(report),kept=len(kept),unresolved=len(report)-len(kept),failures=dict(status),
              largest_fan=max(map(len,tree.children.values())),root_fan=len(tree.children[tree.root]),
              polytomies=sum(len(v)>2 for v in tree.children.values()),witness=check_file(base),
              peer_overlap={k:report[0][k+"_shared"] for k in PEERS})
    return tree,ids,report,summary
