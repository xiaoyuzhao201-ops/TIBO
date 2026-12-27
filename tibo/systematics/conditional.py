"""Compare pure supplemental groups across all source treatments and all tied anchors."""
from collections import Counter,defaultdict
from . import rows,check_file,ensure
from .tree import Index
from .compare import signature
from .extensions import Universe,peer_test
from .panels import PANELS
from .insertion import register
from ..validate import read

STUDIES=("chen","onekp","nuclear")


def variants(extensions,ports):
    items=read(extensions/"summary.json")["representatives"]
    ensure(items[0]["label"]=="solution" and len({x["label"] for x in items})==len(items),"invalid fit labels")
    for item in items:
        label=item["label"]
        yield label,ports if label=="solution" else ports/label


def pooled(extensions,ports,extent=None):
    material,occurrences=register(extent)
    u=Universe(material,extent)
    prior=Index(rows(extensions/"hierarchy.tsv.gz"))
    ensure(set(prior.tips)==set(material),"not the same universe")
    registry={x:x for x in material}
    cases={}
    data=defaultdict(dict)
    folders=list(variants(extensions,ports))
    for label,home in folders:
        for panel in PANELS:
            study=PANELS[panel][1]
            for r in rows(home/panel/"branches.tsv.gz"):
                if r["kind"]!="pure":
                    continue
                units=frozenset(r["local_units"].split(","))
                ensure(len(units)==int(r["members"]) and r["group"]=="tpu"+signature(units) and
                       all(material[k][study] and not material[k]["kew4"] for k in units),"invalid local group")
                node="tbg"+signature(x for k in units for x in u.sources[k])
                ensure((label,panel) not in data[node] and cases.setdefault(node,units)==units,"duplicate port group")
                data[node][label,panel]=r
    panels=list(cases)
    reasons={k:set() for k in panels}
    support={k:{} for k in panels}
    entries={}
    for key,group in cases.items():
        complete=[]
        observed=data[key]
        fields={}
        for study in STUDIES:
            status,n,mrca,crossing=peer_test(u.peers[study],group,u.sample_map[study])
            fields[study]=status
            fields[study+"_tips"]=n
            fields[study+"_crossing"]=crossing
            if status=="crossing":
                reasons[key].add("published_crossing")
            if n!=len(group):
                continue
            complete.append(study)
            for label,_ in folders:
                lines=[observed.get((label,panel)) for panel,v in PANELS.items() if v[1]==study]
                if not all(lines):
                    reasons[key].add("absent_in_treatment")
                present=[r for r in lines if r]
                if any(r["stable"]!="1" for r in present):
                    reasons[key].add("unstable_order")
                if any(r["edge_placements_stable"]!="1" for r in present):
                    reasons[key].add("unstable_edge")
                if len({r["edge"] for r in present})>1:
                    reasons[key].add("different_edges")
        ensure(complete,"no complete study")
        status,n,mrca,crossing=peer_test(prior,group,registry)
        ensure(status!="same" and n==len(group),"unexpected pure group in independent-insertion model")
        if status=="crossing":
            reasons[key].add("prior_crossing")
        entries[key]=dict(id=key,units=len(group),members=",".join(sorted(group)),complete=",".join(complete),
                          prior=status,prior_mrca=mrca,prior_crossing=crossing,**fields)
    for label,home in folders:
        for panel in PANELS:
            tree=Index(rows(home/panel/"tree.tsv.gz"))
            link=u.sample_map[PANELS[panel][1]]
            ensure(set(link.values())==tree.leaf.keys(),"different port tree roster")
            for key,group in cases.items():
                status,n,ancestor,cross=peer_test(tree,group,link)
                rec=data[key].get((label,panel))
                if status=="crossing":
                    reasons[key].add("decorated_crossing")
                if n==len(group):
                    ensure((status=="same")==bool(rec and int(rec["forced"])),"wrong optimal group in decorated tree")
                support[key][label,panel]=dict(id=key,fit=label,panel=panel,status=status,tips=n,ancestor=ancestor,
                    crossing=cross,**{x:(rec or {}).get(x,"") for x in
                        ("edge","mask","forced","halves","single_stable","stable","edge_placements_stable")})
    matches=defaultdict(list)
    eligible=sorted(k for k in cases if not reasons[k])
    for i,k in enumerate(eligible):
        a=cases[k]
        for j in eligible[:i]:
            b=cases[j]
            if a&b and a-b and b-a:
                matches[k].append(j)
                matches[j].append(k)
                reasons[k].add("mutual_crossing")
                reasons[j].add("mutual_crossing")
    out=[]
    for k,r in prior.records.items():
        if r["sample"]:
            continue
        entry=dict(r,units=int(r["units"]),occurrences=int(r["occurrences"]),
                   decision="root" if k==prior.root else "retained")
        out.append((entry,frozenset(prior.descendants(k))))
    questions=[]
    evidence=[]
    for k in sorted(cases):
        group=cases[k]
        decision="withheld" if reasons[k] else "conditional"
        q=dict(**entries[k],opposing=",".join(sorted(matches[k])),failures=",".join(sorted(reasons[k])),
               decision=decision)
        questions.append(q)
        evidence.extend(support[k].values())
        if decision=="conditional":
            out.append((dict(id=k,units=len(group),occurrences=sum(len(u.sources[x]) for x in group),
                             decision="retained",endpoint="P",anchor=""),group))
    table=list(u.hierarchy(out))
    tree=Index(table)
    ensure(tree.tips and set(tree.tips)==set(material) and tree.root==prior.root and
           all(group==set(tree.descendants(r["id"])) for r,group in out),"hierarchy or clade membership changed")
    selected=[r for r in questions if r["decision"]=="conditional"]
    report=dict(method="supplemental-consensus-1",units=len(material),occurrences=len(occurrences),
                prior=check_file(extensions/"hierarchy.tsv.gz"),representatives=len(folders),
                proposals=len(questions),conditional=len(selected),internal=len(out)-1,
                members=len(set().union(*(cases[r["id"]] for r in selected))),
                largest=max((r["units"] for r in selected),default=0),
                largest_fan=max(map(len,tree.children.values())),
                complete=dict(sorted(Counter(r["complete"] for r in selected).items())),
                overlapping_failures=dict(sorted(Counter(key for values in reasons.values() for key in values).items())))
    return questions,evidence,table,report
