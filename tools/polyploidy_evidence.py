"""Published labels and the cross-references as printed are distinct observations."""
from collections import Counter,defaultdict
from decimal import Decimal
from datetime import date,timedelta
import re
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from extract_polyploidy import sheet,filename,ensure,tsv


def numbered(path,n):
    for line,raw in sheet(path):
        if line>1:
            ensure(raw["A"]==str(line-1) and line<=n+1,"nonconsecutive auxiliary table")
            yield raw
    ensure(line==n+1,"unexpected source table length")


def peaks(source):
    for r in numbered(source/filename(5),1153):
        for k,(value,n,alias) in enumerate(["EFG","HIJ","KLM"],1):
            if r.get(alias):
                yield dict(index=r["A"],sample=r["B"],column=alias,peak=k,
                    code=r[alias],median_ks=r.get(value,""),pairs=r.get(n,""))


def divergence(source):
    for r in numbered(source/filename(6),459):
        for code in "FGH":
            if r.get(code):
                yield dict(index=r["A"],left=r["B"],right=r["D"],column=code,code=r[code],
                    mean_ks=r.get("I",""),median_ks=r.get("J",""),pairs=r.get("N",""))


def simulations(path,selected=False):
    result={}
    for j in ((7,) if selected else range(2,7)):
        label=""
        for line,r in sheet(path,j):
            if line<=2:
                continue
            if re.fullmatch("[A-E][0-9]+",r.get("A","")):
                label=r["A"]
            if not r.get("D"):
                continue
            ensure(label and re.fullmatch(r"N[0-9]+[*]?",r["D"]),"unexpected MAPS node")
            key=label,r["D"].rstrip("*")
            ensure(key not in result,"duplicate MAPS node")
            result[key]=dict(r,sheet=j,row=line)
    if selected:
        ensure({k for k,j in result}=={"C2","C6","E12","E31","E32","E46"},"15% sensitivity panel")
    else:
        ensure(len(result)==354 and len({k for k,j in result})==72,"MAPS table drift")
    return result


def paired(source):
    null=simulations(source/filename(7))
    positive=simulations(source/filename(8))
    selected=simulations(source/filename(8),selected=True)
    ensure(null.keys()==positive.keys() and selected.keys()<=null.keys(),"different MAPS tests")
    for (label,vertex),r in null.items():
        s=positive[label,vertex]
        ensure(all(r[k]==s[k] for k in ("G","H","I","sheet","row")) and abs(Decimal(r["F"])-Decimal(s["F"]))<Decimal("1e-14"),
               "difference between original observation columns")
        extra=selected.get((label,vertex),{})
        if extra:
            ensure(all(r[k]==extra[k] for k in "GHI") and abs(Decimal(r["F"])-Decimal(extra["F"]))<Decimal("1e-14"),
                   "mismatched subset observation")
        plus=r["H"].strip()
        if plus:
            ensure(int(plus)+int(r["G"])==int(r["I"]),"inconsistent subtree counts")
        else:
            ensure((label,vertex)==("E34","N3"),"unrecognized missing count")
        yield dict(analysis=label,node=vertex,sheet=r["sheet"],row=r["row"],shared=plus,
            unshared=r["G"],total=r["I"],reported_share=r["F"],null_code=r.get("E",""),
            positive_code=s.get("E",""),null_star=int(r["D"].endswith("*")),
            positive_star=int(s["D"].endswith("*")),null_p=r["J"],positive_p=s["J"],
            selected_row=extra.get("row",""),selected_code=extra.get("E",""),
            selected_star=int(extra["D"].endswith("*")) if extra else "",selected_p=extra.get("J",""))


def expand(text,maximum):
    indices=set()
    for field in text.split(","):
        bounds=[int(v) for v in field.strip().split("-")]
        ensure(len(bounds) in (1,2) and bounds[0]<=bounds[-1],"invalid reference range")
        if bounds[0]<1 or bounds[-1]>maximum:
            return set()
        indices.update(range(bounds[0],bounds[-1]+1))
    return indices


def links(markers,mixture,ortho,maps):
    by_code=defaultdict(set)
    for category,dataset in (("mixture",mixture),("orthopipe",ortho)):
        for row in dataset:
            by_code[category,row["code"]].add(int(row["index"]))
    by_maps=defaultdict(list)
    for row in maps:
        for key in ("null_code","positive_code","selected_code"):
            for code in row[key].split(","):
                if code:
                    by_maps[code.strip(),key].append(row["analysis"]+"/"+row["node"])
    for r in sorted((r for r in markers if r["index"]),key=lambda r:int(r["index"])):
        code=r["code"]
        result=dict(index=r["index"],code=code)
        for key,max_index in (("mixture",1153),("orthopipe",459)):
            explicit=by_code[key,code]
            text=r[key]
            # In MOESM4 D4/D8/D9, numeric Excel date cells have format m-d.
            # Keep the stored value and compare the displayed string separately.
            if key=="orthopipe" and r["table_row"] in (4,8,9):
                ensure(text in ("42799","42988","43051"),"unexpected date-valued cell")
                dt=date(1899,12,30)+timedelta(days=int(text))
                text=f"{dt.month}-{dt.day}"
            result[key+"_displayed"]=text
            printed=expand(text,max_index)
            ensure(explicit,"no explicit record")
            if not printed:
                case="out_of_range"
            elif printed==explicit:
                case="exact"
            elif printed<explicit:
                case="subset"
            elif printed&explicit:
                case="partial"
            else:
                case="disjoint"
            result.update({key+"_given":r[key],key+"_found":",".join(map(str,sorted(explicit))),
                key+"_agreement":case})
        for k in ("null_code","positive_code","selected_code"):
            result[k]=",".join(by_maps[code,k])
        yield result


def supporting(source,records,summary):
    mixture=list(peaks(source))
    ortho=list(divergence(source))
    maps=list(paired(source))
    audit=list(links(records,mixture,ortho,maps))
    known={r["code"] for r in records if r["index"]}
    summary["evidence"]=dict(
        peak_ids=sorted({x["code"] for x in mixture}-known),
        comparison_ids=sorted({x["code"] for x in ortho}-known),
        peak_links=dict(Counter(x["mixture_agreement"] for x in audit)),
        comparison_links=dict(Counter(x["orthopipe_agreement"] for x in audit)),
        map_analyses=len({r["analysis"] for r in maps}),paired_tests=len(maps),
        map2=sum(bool(r["maps"]) for r in records),map5=sum(bool(r["null_code"]) for r in audit),
        map6_main=sum(bool(r["positive_code"]) for r in audit),
        selected_tests=sum(bool(r["selected_row"]) for r in maps),
        map6_with_selected=sum(bool(r["positive_code"] or r["selected_code"]) for r in audit))
    starred={z.strip() for r in maps for k in ("positive","selected") if r[k+"_star"]==1
             for z in r[k+"_code"].split(",") if z}
    ensure(starred=={r["code"] for r in records if r["style"]=="red"},"Figure/marked positive-model links")
    summary["evidence"]["named_map6_marked"]=len(starred)
    for n,x in (("peaks",mixture),("divergence",ortho),("maps",maps),("links",audit)):
        yield n+".tsv",tsv(x)
