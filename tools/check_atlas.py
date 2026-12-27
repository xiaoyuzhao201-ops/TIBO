"""Standalone read-only check of the exported research trees. Standard library only.

Reparse the two Newick files for each view, then verify the table, record IDs,
cross-version membership, name projections, and paired contrast counts. This
checker never calls a TIBO builder or opens the research databases.
"""
import argparse
import csv
from collections import Counter, defaultdict
from hashlib import sha256
import json
from pathlib import Path
import re


def check(condition,why):
    if not condition:
        raise ValueError(why)


def table(path):
    with path.open(encoding="utf-8",newline="") as f:
        yield from csv.DictReader(f,delimiter="\t")


def keyed(path,key):
    items={}
    for row in table(path):
        check(row[key] and row[key] not in items,"ambiguous key in "+str(path))
        items[row[key]]=row
    return items


TOKEN=re.compile(r"'(?:[^']|'')*'|[(),;]|[a-zA-Z0-9_.-]+")


def read_tree(path,names=None):
    """Independent iterative parser. Return a parent map and the DFS tip order."""
    stack=[[]]
    parent={}
    tips=[]
    branch=None
    value=True
    data=path.read_text(encoding="utf-8").strip()
    last=0
    done=False
    for match in TOKEN.finditer(data):
        check(not done and match.start()==last,"invalid Newick token")
        token=match.group()
        last=match.end()
        if token=="(":
            check(value and branch is None,"unexpected open")
            stack.append([])
        elif token==",":
            check(not value and branch is None and len(stack)>1,"unexpected comma")
            value=True
        elif token==")":
            check(not value and len(stack)>1 and len(stack[-1])>=2 and branch is None,"bad multifurcation")
            branch=stack.pop()
            value=True
        elif token==";":
            check(len(stack)==1 and len(stack[0])==1 and not value,"invalid final root")
            done=True
        else:
            check(value,"missing separator")
            name=token[1:-1].replace("''","'") if token.startswith("'") else token
            if branch is None:
                if names is not None:
                    label,separator,k=name.rpartition(" | ")
                    check(separator and k in names and names[k]["lookup"]==label,"incorrect terminal label")
                    name=k
                tips.append(name)
            else:
                for child in branch:
                    check(child not in parent,"node reused")
                    parent[child]=name
                branch=None
            stack[-1].append(name)
            value=False
    check(done and last==len(data) and stack[0][0] not in parent,"unclosed tree")
    parent[stack[0][0]]=""
    return parent,tips


def tag(prefix,ids):
    return prefix+sha256("\0".join(sorted(ids)).encode()).hexdigest()[:20]


def catalogs(folder):
    records=keyed(folder/"records.tsv","record")
    units=keyed(folder/"units.tsv","unit")
    anchors=keyed(folder/"anchors.tsv","unit")
    check(len(records)==30770 and len(units)==22006 and len(anchors)==20475,"wrong universe")
    check(anchors.keys()=={k for k,r in records.items() if r["study"]=="kew4"},"anchor register mismatch")
    assigned=set()
    for u,entry in units.items():
        ids=entry["materials"].split(",")
        check(tag("tbu",ids)==u and int(entry["records"])==len(ids),"wrong unit")
        check(len({records[m]["study"] for m in ids})==len(ids),"multiple rows from a study")
        for m in ids:
            check(m not in assigned and records[m]["unit"]==u,"overlapping units")
            assigned.add(m)
        for key in ("ref_family","ref_order","accepted_id"):
            values={records[m][key] for m in ids}
            check(entry[key]==(values.pop() if len(values)==1 else ""),"non-unanimous label")
        check(entry["lookup"]==" / ".join(sorted({records[m]["scientific_name"] for m in ids})),
              "unexpected name assignment")
    check(assigned==records.keys(),"unassigned source record")
    return units,anchors


def reference(folder,nodes,labels,positions):
    check_rows=list(table(folder/"reference.tsv"))
    check(len(check_rows)==473 and len({(r["rank"],r["name"]) for r in check_rows})==473,"reference scope")
    crossings={r["name"]:r for r in table(folder/"crossings.tsv")} if (folder/"crossings.tsv").exists() else {}
    for rank in ("order","family"):
        key="ref_"+rank
        groups=defaultdict(list)
        known=[]
        for k,row in labels.items():
            if row[key]:
                groups[row[key]].append(k)
                known.append(positions[k])
        for r in check_rows:
            if r["rank"]!=rank:
                continue
            members=groups[r["name"]]
            check(int(r["members"])==len(members) and int(r["known"])==len(known),"label scope changed")
            if not members:
                check(not r["mrca"] and r["status"] in ("no_unanimous_label","unseen"),"spurious MRCA")
                continue
            target={positions[x] for x in members}
            a,b=min(target),max(target)
            root=members[0]
            while not (int(nodes[root]["first"])<=a and int(nodes[root]["last"])>=b):
                root=nodes[root]["parent"]
            check(r["mrca"]==root,"wrong reference MRCA")
            head=nodes[root]
            first,last=int(head["first"]),int(head["last"])
            total=sum(first<=i<=last for i in known)
            check((int(r["units"]),int(r["other_known"]),int(r["unknown"]))==
                  (last-first+1,total-len(target),last-first+1-total),"incorrect MRCA coverage")
            if r["status"]=="crossing":
                w=crossings.pop(r["name"])
                check(w["branch"]==r["witness"] and w["y"]==r["other"],"different crossing witness")
                branch=nodes[w["branch"]]
                x,y,z=(positions[w[k]] for k in ("x","y","z"))
                def contains(i):
                    return int(branch["first"])<=i<=int(branch["last"])
                check(x in target and y in known and y not in target and z in target and
                      contains(x) and contains(y) and not contains(z),"invalid crossing")
            elif r["status"]=="full":
                check(len(target)==last-first+1 and len(target)>1,"false complete group")
            elif r["status"]=="projected":
                check(len(target)==total<last-first+1,"false projected group")
            elif r["status"]=="unresolved":
                check(total>len(target),"resolved reference marked as unresolved")
            elif r["status"]=="singleton":
                check(len(target)==1,"not a singleton")
            else:
                check(r["status"]=="no_context" and len(target)==len(known),"unknown status")
    check(not crossings,"unused crossing record")


def examine(folder,labels,anchor,summary,anchors,stability,back):
    parent,tips=read_tree(folder/"tree.nwk")
    check((parent,tips)==read_tree(folder/"names.nwk",labels),"Newick membership differs")
    nodes=keyed(folder/"nodes.tsv","id")
    check(len(tips)==summary["tips"] and parent=={k:v["parent"] for k,v in nodes.items()} and
          set(tips)==labels.keys(),"different tree or terminal universe")
    children=Counter(parent.values())
    positions={k:j for j,k in enumerate(tips,1)}
    check(len(positions)==len(tips),"duplicate tips")
    depth={"":-1}
    groups=set()
    for pos,(k,v) in enumerate(nodes.items(),1):
        n=children[k]
        lo,hi=int(v["first"]),int(v["last"])
        depth[k]=depth[v["parent"]]+1
        check((pos,depth[k],n,hi-lo+1)==tuple(int(v[s]) for s in ("position","depth","children","tips")),
              "wrong tree indices")
        if n==0:
            check(lo==hi==positions[k] and v["sample"]==k and v["lookup"]==labels[k]["lookup"] and
                  int(v["occurrences"])==int(labels[k]["records"]),"wrong tip packet")
        else:
            recs=[m for u in tips[lo-1:hi] for m in labels[u]["materials"].split(",")]
            check(k==tag("tbc" if anchor else "tbg",recs) and len(recs)==int(v["occurrences"]),
                  "wrong branch content")
            if v["parent"]:
                groups.add(k)
                if not anchor:
                    r=stability[k]
                    a=set(recs)&anchors.keys()
                    check((len(recs),len(a))==(int(r["occurrences"]),int(r["anchors"])),"member counts")
                    expected=tag("tbc",a)
                    check(r["matched_anchor"]==(expected if expected in back else ""),"anchor projection")
        if v["parent"]:
            p=nodes[v["parent"]]
            check(int(p["first"])<=lo<=hi<=int(p["last"]),"non-nested intervals")
    check(len(groups)==summary["groups"] and max(children.values())==summary["maximum"],"tree summary")
    reference(folder,nodes,labels,positions)
    return groups


def verify(folder):
    units,anchors=catalogs(folder)
    stats=json.loads((folder/"summary.json").read_text(encoding="utf-8"))
    stability=keyed(folder/"stability.tsv","id")
    decisions=list(table(folder/"decisions.tsv"))
    screens=("both","published","genetic","local","no_contrary")
    back={r["id"] for r in decisions if r["both"]=="1"}
    check(len(stats)==15 and len(stability)==8843 and len(back)==2802,"unexpected model set")
    keys=[q for q in next(iter(stability.values())) if q.startswith(("previous_","expanded_"))]
    check(len(keys)==16,"wrong number of views")
    for v in stability.values():
        count=sum(int(v[k]) for k in keys)
        check(count==int(v["views"]) and (count==16)==bool(int(v["stable"])) and
              (count==16 and bool(v["matched_anchor"]))==bool(int(v["tested"])),"bad intersection")
    for view,summary in stats.items():
        anchor=view in screens
        groups=examine(folder/view,anchors if anchor else units,anchor,summary,anchors,stability,back)
        if anchor:
            expected={r["id"] for r in decisions if r[view]=="1"}
        else:
            flag=view if view in ("stable","tested") else "expanded_"+view
            expected={k for k,r in stability.items() if r[flag]=="1"}
        check(groups==expected,"different decision set "+view)
        print(view,summary["tips"],len(groups),flush=True)
    opposed=list(table(folder/"opposed.tsv"))
    check(len(opposed)==78,"contrast table size")
    for r in opposed:
        def number(a,b):
            return int(r[a+"_"+b])
        letters=("ab","ac","bc","u")
        parts=Counter()
        for a in letters:
            for b in letters:
                parts["unresolved" if "u" in (a,b) else "same" if a==b else "different"]+=number(a,b)
        check(all(int(r[k])==v for k,v in parts.items()) and
              sum(parts.values())==int(r["opportunities"]),"bad joint observation counts")
    print("OK",len(stats)*2,"Newick files,",len(stats)*473,"name comparisons,",len(opposed),"paired tables")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    home=Path(__file__).resolve().parent
    p.add_argument("folder",nargs="?",type=Path,
                   default=home if (home/"units.tsv").is_file() else home.parent/"build/atlas")
    verify(p.parse_args().folder)
