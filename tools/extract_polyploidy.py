"""Recover the OneKP WGD figure as topology plus markers, without pixel recognition.

Only the figure and published summary tables are read. The terminal match
uses the explicit 1KP codes. Event labels never select a branch by name.
"""
import argparse
from collections import Counter,defaultdict
from itertools import product
from pathlib import Path
import re
import sys
from xml.etree import ElementTree as ET
from zipfile import ZipFile

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from tibo.systematics import DATA,rows,tsv,dump,check_file,ensure
from tibo.systematics.tree import Index

SOURCE="https://pmc-oa-opendata.s3.amazonaws.com/PMC6872490.1/"
FILES={
    1:"3efd7490e5b5df7cbfda94f8633432ba8f3a720878ec63ddd13cbf31541e3878",
    3:"f884322ba5861aa4c51a6e58e40ccb92ef38dd32c03be8f0f29c18adce177335",
    4:"bd0f06fd0322cb920d0b99a2fcb3b5401ebe24567c71e1234e63c79bf507bf43",
    5:"da72982323a3e39c4f9088290cf33d8e8e562394c23bb4351c2d29e769c47bc4",
    6:"98bf0e82f8efc81e8abdd4c2e028e679c02f79c6f010f6b73617dd06acb7fb0c",
    7:"6155365421799723dfd3bdeb32aa2dcfddb65ebdd38d3bdabc8c3326882488dc",
    8:"599a9f3cf0dc469237b6b9f6b27b4f9f74c28f1f051367c1407f9d3ca20743c3",
}


def filename(j):
    return f"41586_2019_1693_MOESM{j}_ESM."+("pdf" if j==1 else "xlsx")


def sheet(path,index=1):
    with ZipFile(path) as book:
        shared=["".join(t.text or "" for t in x.iter() if t.tag.endswith("}t"))
                 for x in ET.fromstring(book.read("xl/sharedStrings.xml"))]
        tree=ET.fromstring(book.read(f"xl/worksheets/sheet{index}.xml"))
        for r in tree.findall(".//{*}row"):
            vals={}
            for c in r.findall("{*}c"):
                v=c.findtext("{*}v")
                if v is not None:
                    k=c.get("r").rstrip("0123456789")
                    vals[k]=shared[int(v)] if c.get("t")=="s" else v.removesuffix(".0")
            if vals:
                yield int(r.get("r")),vals


def point(t):
    return complex(*t)


def centre(pts):
    return sum(pts)/len(pts)


def distance(z,p,q):
    diff=q-p
    u=max(0,min(((z-p)/diff).real,1))
    return abs(z-p-u*diff)


def groups(trace):
    tokens=[]
    points=[]
    current=""
    for ch,_,_,b in (*trace["chars"],(32,None,None,None)):
        if ch==32:
            if current:
                tokens.append((current,centre(points)))
                points=[]
                current=""
        else:
            current+=chr(ch)
            points.append(complex(b[0]+b[2],b[1]+b[3])/2)
    return tokens


def geometry(path):
    import pymupdf
    with pymupdf.open(path) as pdf:
        p=pdf[19]
        drawing=p.get_drawings()
        trace=p.get_texttrace()
        ensure("Supplementary Fig. 8" in p.get_text(),"wrong figure")
    strokes={i:d for i,d in enumerate(drawing) if d["type"]=="s"}
    leaves={i:d for i,d in strokes.items() if d["color"][0]>.6}
    black={i:d for i,d in strokes.items() if d["color"]==(0.,0.,0.)}
    edges={i:tuple(map(point,d["items"][0][1:])) for i,d in black.items()}
    curv={i:d["items"][1:] for i,d in black.items() if len(d["items"])>1}
    icons={i:d for i,d in enumerate(drawing) if d["type"]=="fs"}
    ensure([len(x) for x in (strokes,leaves,black,curv,icons)]==[3533,1178,2355,1177,259],
           "unrecognized drawing objects")
    # Each black radial segment terminates at the endpoint of its parent's arc.
    # Key arc endpoints by fine bins. The root has no such match.
    bins=defaultdict(list)
    def cell(z):
        return int(z.real*100),int(z.imag*100)
    for parent,paths in curv.items():
        ensure(all(k[0]=="c" for k in paths),"missing circular connector")
        for side,z in enumerate([point(paths[0][1]),point(paths[-1][-1])]):
            bins[cell(z)].append((z,parent,side))
    parents={}
    children=defaultdict(dict)
    error=[]
    for i,(_,q) in edges.items():
        x,y=cell(q)
        hits=[(abs(q-z),a,k) for u,v in product(range(x-1,x+2),range(y-1,y+2))
              for z,a,k in bins[u,v] if abs(q-z)<.002]
        if hits:
            (dist,par,side),=hits
            ensure(side not in children[par] and i!=par,"different edges on the same arc endpoint")
            parents[i]=par
            children[par][side]=i
            error.append(dist)
    root,=set(edges)-parents.keys()
    ensure(set(children)==set(curv) and all(set(x)=={0,1} for x in children.values()),"non-binary drawing")
    # The grey extension is immediately followed by its label and its terminal edge.
    trace_by_id={s["seqno"]:s for s in trace if s["font"]=="LiberationSans"}
    labels={}
    registry={r["label"]:r["sample"] for r in rows(DATA/"genetic/onekp_samples.tsv.gz")}
    registry.update({r["label"]:"1kp-"+r["label"] for r in rows(DATA/"onekp-loci/outgroups.tsv")})
    ensure(len(registry)==len(trace_by_id)==len(leaves),"roster drift")
    for i,d in leaves.items():
        j=i+1
        s=trace_by_id[d["seqno"]+1]
        x,y=map(point,d["items"][0][1:])
        ensure(j in black and j not in curv and black[j]["seqno"]==s["seqno"]+1 and
               abs(y-edges[j][0])<.002,"tip label detached")
        direction=point(s["dir"])
        forward=((x-y)/direction).real>0
        loc=(x-point(s["chars"][0 if forward else -1][2]))/direction
        ensure(-7<loc.imag<-6.8 and -.1<loc.real<21,"text alignment drift")
        text="".join(chr(c) for c,*_ in s["chars"])
        clean=text.strip("'").replace(" ","_")
        tag,=[name for name in registry if clean==name or clean.endswith("_"+name)]
        labels[j]=dict(sample=registry[tag],code=tag,printed=text)
    ensure({e["sample"] for e in labels.values()}==set(registry.values()),"not a terminal bijection")
    # Compute independent nearest-segment and nearest-label matches. Each
    # optional double label spans two markers at one branch's 20% and 80%.
    locations=defaultdict(list)
    distances=[]
    margins=[]
    for i,d in icons.items():
        z=centre([point(step[1]) for step in d["items"]])
        hits=sorted((distance(z,*l),key) for key,l in edges.items())
        (err,j),(other,_)=hits[:2]
        ensure(err<.025 and other-err>14,"ambiguous star or square")
        distances.append(err)
        margins.append(other-err)
        style="square" if len(d["items"])==4 else "red" if d["color"][1]==0 else "yellow"
        ensure(style=="square" or len(d["items"])==10,"unexpected event symbol")
        locations[j].append((i,z,style))
    centres={n:centre([z for _,z,_ in lst]) for n,lst in locations.items()}
    result=[]
    used=set()
    label_error=[]
    label_margin=[]
    for s in trace:
        if s["font"]!="LiberationSans-Bold":
            continue
        labels_here=groups(s)
        where=centre([z for _,z in labels_here])+10j*point(s["dir"])
        (err,j),(other,_)=sorted((abs(where-z),v) for v,z in centres.items())[:2]
        ensure(err<3 and other-err>16 and j not in used,"ambiguous text-to-symbol match")
        label_error.append(err)
        label_margin.append(other-err)
        used.add(j)
        for (code,_),(num,_,style) in zip(labels_here,locations[j],strict=True):
            ensure((len(code)==5)==(style!="square"),"unrecognized WGD/MAPS notation")
            result.append((code,num,j,style))
    ensure([num for _,num,_,_ in result]==list(icons) and set(locations)==used and
           len({k for k,*_ in result})==259,"order or missing label")
    geometry_summary=dict(root=root,radial_segments=len(edges),tips=len(labels),
                 arc_max_error=round(max(error),4),symbol_max_error=round(max(distances),4),
                 symbol_min_margin=round(min(margins),3),text_max_error=round(max(label_error),3),
                 text_min_margin=round(min(label_margin),3),labels=len(used),markers=len(result))
    return labels,parents,edges,result,geometry_summary


def node(i):
    return f"fig8-n{i:04d}"


def extract(source):
    for j,h in FILES.items():
        ensure(check_file(source/filename(j))==h,"source digest differs "+filename(j))
    summary=dict(doi="10.1038/s41586-019-1693-2",page=20,figure="Supplementary Fig. 8",
                 license="https://creativecommons.org/licenses/by/4.0/",
                 files=[dict(url=SOURCE+filename(k),sha256=v) for k,v in FILES.items()])
    labels,parents,edges,marks,geometry_summary=geometry(source/filename(1))
    tree=Index(dict(id=node(k),parent=node(parents[k]) if k in parents else "",
                    sample=labels[k]["sample"] if k in labels else "",graphic=k) for k in edges)
    summary.update(geometry=geometry_summary)
    yield "figure.tsv",tsv(tree.records[k] for k in tree.pre)
    yield "samples.tsv",tsv(labels[k] for k in sorted(labels))
    one=Index(rows(DATA/"genetic/onekp.tsv.gz"))
    crown=tree.mrca(one.tips)
    ensure(tree.n(crown)==len(one.tips) and set(tree.descendants(crown))==set(one.tips),
           "OneKP angiosperms not monophyletic on Figure 8")
    summary.update(crown=crown,flowering=len(one.tips))
    table={r["B"]:(n,r) for n,r in sheet(source/filename(4)) if n>1 and "B" in r}
    ensure(len(table)==244 and table.keys()=={k for k,num,j,sym in marks if sym!="square"},
           "WGD IDs disagree between Figure and Table 2")
    flowering=set(one.tips)
    records=[]
    by_edge=defaultdict(list)
    for code,num,j,style in marks:
        by_edge[j].append((num,style))
    ensure(all(len({s for _,s in items})==1 for items in by_edge.values()),"two styles share a double label")
    for code,num,j,style in marks:
        key=node(j)
        subset=set(tree.descendants(key))
        scope="within" if subset<=flowering else "external" if not subset&flowering else "ancestral"
        target=one.mrca(subset) if scope=="within" else ""
        matches=target and one.n(target)==len(subset)
        line,entry=table.get(code,("",{}))
        records.append(dict(marker=num,node=key,code=code,style=style,scope=scope,descendants=len(subset),
            symbol_group=",".join(str(i) for i,s in by_edge[j]),label_mode="paired_unordered" if len(by_edge[j])>1 else "single",
            one_kp=target if matches else "",one_mrca=target,one_extra=one.n(target)-len(subset) if target else "",
            table_row=line,index=entry.get("A",""),mixture=entry.get("C",""),orthopipe=entry.get("D",""),
            maps=entry.get("E",""),prior="new" if entry.get("F")=="New" else "cited" if entry.get("F") else "",
            starred=int("*" in entry.get("F","")) if entry else ""))
    summary.update(styles=dict(Counter(r["style"] for r in records)),
        scopes={k:dict(Counter(r["style"] for r in records if r["scope"]==k)) for k in ("within","ancestral","external")},
        matches=sum(bool(r["one_kp"]) and r["style"]!="square" for r in records))
    yield "markers.tsv",tsv(records)
    parts={frozenset(tree.descendants(n)) for n in tree.pre if set(tree.descendants(n))<=flowering}
    ensure(parts=={frozenset(one.descendants(n)) for n in one.pre},"different angiosperm tree")
    summary["matching_nodes"]=len(parts)
    from polyploidy_evidence import supporting
    yield from supporting(source,records,summary)
    yield "summary.json",dump(summary)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("source",type=Path)
    p.add_argument("--output",type=Path)
    a=p.parse_args()
    if a.output:
        a.output.mkdir()
    for name,content in extract(a.source):
        if a.output:
            dst=a.output/name
            dst.write_text(content,encoding="utf8")
        else:
            dst=DATA/"polyploidy"/name
            ensure(dst.read_bytes()==content.encode(),"different extraction "+name)
        print(name,check_file(dst))
