"""Li, Lehtonen & Chen (2023) figures 1 and 2, and Table S1. Offline transcription."""
import csv
import hashlib
import re
import sys
from pathlib import Path
from xml.etree import ElementTree as ET
from zipfile import ZipFile

import pymupdf

DOI = "10.1186/s12870-023-04125-x"
PDF = "552b7b95d2201c99110d73a6f604552940eb0d288e3e0618670c073c793472c1"
S1 = "182df2e26f5072e2fded2614f147cf4e61bf5984a7cce4aa10ead5a1b5d340c2"
# S1 data rows in the manually verified figure 2 order. Figure 1 omits the last three.
ORDER = [17,19,20,21,24,25,26,22,23,18,12,5,7,4,6,9,2,1,8,3,15,16,13,14,35,31,
         32,34,33,37,38,30,27,28,29,36,10,11,40,39,41]
# Printed labels crowded against nodes are withheld, never imputed as maximal.
AMBIGUOUS = {(18,19), (18,20), (21,35), (21,36), (33,35)}
SUPPORT = {(21,22): (46,0.76,46,0.64), (27,28): (55,0.69,53,0.51)}
# Manual marker centers, indexed against the PDF at 2.1x, crop (0,42,590,667).
# The two rightmost entries are the main text and the legend-derived types.
MARKS = [(21,32,295,659,"I","I"), (15,15,354,398,"I","I"),
         (33,33,364,720,"II","II"), (38,38,364,810,"III","III"),
         (12,14,354,367,"IV","IV"), (3,4,356,191,"V","VI"),
         (15,15,359,398,"VI","V"), (5,5,365,220,"VI","V")]
REGIONS = {"I":"rbcL to trnV-UAC","II":"accD to psbE","III":"accD",
           "IV":"trnQ-UUG to trnS-GCU","V":"ycf2 to trnL-CAA","VI":"trnN-GUU"}


def check(condition, detail):
    if not condition:
        raise ValueError(detail)


def material_rows(path):
    with ZipFile(path) as docx:
        doc = ET.fromstring(docx.read("word/document.xml"))
    rows = [["".join(c.itertext()) for c in r.findall("{*}tc")]
            for r in doc.findall(".//{*}tr")][1:]
    check(len(rows) == 41 and sorted(ORDER) == list(range(1,42)), "S1 coverage")
    out = {}
    for tip, row in enumerate(ORDER, 1):
        family, label, acc, site, voucher = rows[row-1][:5]
        name = label.rstrip("*")
        out[tip] = dict(sample=f"li23-s{tip:02}", scientific_name=name, family=family,
                        accession=acc, accession_source="CNGB" if acc.startswith("N_") else "S1",
                        site=site, voucher=voucher, label=name, s1_label=label, s1_row=row,
                        figure_position=tip, outgroup=int(tip > 38), source=DOI,
                        possible_issues="属级材料" if tip == 34 else "")
    check(len({m["accession"] for m in out.values()}) == 41, "duplicate identifier")
    return out


def tree_rows(doc, materials):
    # Find vertical joins. Collapse only adjacent pixels of the same vertical stroke.
    pm = pymupdf.Pixmap(doc, 94)
    check((pm.width,pm.height,pm.n)==(1946,1551,3), "Fig. 2 image")
    pix = pm.samples
    vertical = []
    for x in range(462):
        line = pix[3*x::3*pm.width]
        for m in re.finditer(b"[\\x00-\\x95]{32,}", line):
            if x < 116 and m.start() < 250:  # printed legend
                continue
            vertical.append((x, m.start(), m.end()-1))
    bars = []
    for x,a,b in sorted(vertical, key=lambda v: v[1]-v[2]):
        if not any(abs(x-X)<=1 and A-2<=a<b<=B+2 for X,A,B in bars):
            bars.append((x,a,b))
    check(len(bars) == 40, "Fig. 2 verticals")
    nodes = {}
    def add(x, y, start, end):
        leaf = start == end
        sid = materials[start]["sample"] if leaf else ""
        key = sid or f"li23-n{start:02}-{end:02}"
        pair = (start,end)
        if leaf or end > 38:
            evidence, values = "not_assigned", ("",)*4
        elif pair in AMBIGUOUS:
            evidence, values = "ambiguous_position", ("",)*4
        elif pair in SUPPORT:
            evidence, values = "printed", SUPPORT[pair]
        else:
            evidence, values = "caption", (100,1,100,1)
        nodes[pair] = dict(id=key,parent="",sample=sid,start=start,end=end,
                           bs_unpart=values[0],pp_unpart=values[1],bs_part=values[2],
                           pp_part=values[3],support_basis=evidence,source=DOI,
                           locator="p.4 Fig.2", x=x, y=round(y,3))
        return (x,y,start,end)
    front = [add(465,98.3+(i-1)*35.465,i,i) for i in materials]
    for x,a,b in sorted(bars, reverse=True):
        left,right = [min((n for n in front if n[0]>x),key=lambda n:abs(n[1]-y))
                      for y in (a,b)]
        check(left[3]+1 == right[2], "noncontiguous descendants")
        parent = add(x, (a+b)/2, left[2], right[3])
        for n,y in [(left,a),(right,b)]:
            check(abs(n[1]-y)<1.6, "unresolved line")
            front.remove(n)
            nodes[n[2:]]["parent"] = nodes[parent[2:]]["id"]
        front.append(parent)
    check(len(front)==1 and front[0][2:]==(1,41), "root")
    return nodes


def verify_ingroup(doc, nodes):
    # Figure 1 uses vector strokes rather than the separate raster image of figure 2.
    path, = [d for d in doc[2].get_drawings()
             if 64 < d["rect"].x0 < 65 and d["rect"].height > 260]
    stems = {}
    for kind,p,q in path["items"]:
        if kind == "l" and abs(p.x-q.x)<0.0001:
            stems.setdefault(round(p.x,3),[]).append((p.y,q.y))
    front = [(100.588+i*7.098,i+1,i+1) for i in range(38)]
    check(len(stems)==37, "Fig.1 branching")
    for x, halves in sorted(stems.items(),reverse=True):
        check(len(halves)==2 and abs(halves[0][0]-halves[1][0])<0.01, x)
        children = []
        for _,y in sorted(halves,key=lambda m:m[1]):
            hit, = [c for c in front if abs(c[0]-y)<0.02]
            children.append(hit)
            front.remove(hit)
        (_,a,b),(_,c,d) = children
        check(b+1==c and (a,d) in nodes, "Fig.1 / 2 split")
        front.append((halves[0][0],a,d))
    check(len(front)==1 and front[0][1:]==(1,38), "Fig.1 root")


def claims(materials):
    # Literature claims. No states inferred on exact tree edges.
    facts = [
        ("independent_loss", "ndh", "Hydrocharitaceae", [1,2,3,4], 5),
        ("independent_loss", "ndh", "Cymodoceaceae", [22], 5),
        ("independent_loss", "ndh", "Posidoniaceae", [26], 5),
        ("all_11_lost", "ndh", "Najas", [1,2], 5),
        ("all_11_lost", "ndh", "Halophila", [4], 5),
        ("none_lost", "ndh", "Ottelia acuminata", [9], 5),
        ("none_lost", "ndh", "Ruppia brevipedunculata", [25], 5),
        ("reported_loss", "rps19", "Zostera marina", [30], 2),
        ("reported_loss", "psbA", "Zostera marina", [30], 2),
        ("reported_loss", "rps16", "Hydrocharis chevalieri", [7], 2)]
    return [dict(id=f"li23-claim{i}",report=report,target=target,scope=scope,
                 relevant_samples=",".join(materials[j]["sample"] for j in tips),
                 source=DOI,locator=f"p.{page} " + ("Discussion, ndh" if page==5 else "Results, characteristics"))
            for i,(report,target,scope,tips,page) in enumerate(facts,1)]


def inversions(doc, nodes):
    pm = doc[3].get_pixmap(matrix=pymupdf.Matrix(2.1,2.1),
                           clip=pymupdf.Rect(0,42,590,667))
    legend = {k:pm.pixel(154,y) for k,y in zip(REGIONS,[106,127,147,168,189,209])}
    result = []
    for i,(a,b,x,y,body,fig) in enumerate(MARKS,1):
        rgb = pm.pixel(x,y)
        distance = lambda k: sum((p-q)**2 for p,q in zip(rgb,legend[k]))
        check(min(legend,key=distance)==fig and distance(fig)<30**2, "marker")
        node = nodes[a,b]
        parent = next(n for n in nodes.values() if n["id"]==node["parent"])
        check(parent["x"]-2 < (x/2.1-64.178)*1946/466.92 < node["x"]+2
              and abs((y/2.1+42-88.583)*1551/372.24 - node["y"])<7, "marker placement")
        result.append(dict(id=f"li23-inv{i}", parent=node["parent"],child=node["id"],
            status="concordant" if body==fig else "type_conflict",event="plastid_inversion",
            text_type=body, legend_type=fig, text_region=REGIONS[body], legend_region=REGIONS[fig],
            start=a,end=b,marker_x=x,marker_y=y,source=DOI,
            locator="pp.2-3 Results, structural variations; p.4 Fig.2"))
    return result


def matrix(doc, materials):
    # Render the actual matrix: one drawn box can cover more than one grid cell.
    pm = doc[2].get_pixmap(matrix=pymupdf.Matrix(5,5))
    rows = []
    for i in range(1,39):
        for j,letter in enumerate("ABCDEFGHIJK"):
            rgb = pm.pixel(round((242.42+j*6.622)*5),round((100.588+(i-1)*7.098)*5))
            check(rgb in {(255,255,255),(138,138,121),(138,138,122)},rgb)
            rows.append(dict(sample=materials[i]["sample"], gene="ndh"+letter,
                figure_state="loss_or_pseudogenization" if rgb[0]==255 else "not_flagged",
                source=DOI,locator=f"p.3 Fig.1 row {i} column {j+1}"))
    counts = [sum(r["figure_state"]!="not_flagged" for r in rows[k:k+11])
              for k in range(0,len(rows),11)]
    check([(i,c) for i,c in enumerate(counts,1) if c] ==
          [(1,11),(2,11),(3,8),(4,11),(22,7),(26,7)], "matrix")
    return rows


def main(folder):
    for name,expected in [("paper.pdf",PDF),("s1.docx",S1)]:
        check(hashlib.sha256((folder/name).read_bytes()).hexdigest()==expected,name)
    materials = material_rows(folder/"s1.docx")
    with pymupdf.open(folder/"paper.pdf") as doc:
        nodes = tree_rows(doc,materials)
        verify_ingroup(doc,nodes)
        outputs = {"claims":claims(materials),"tree":sorted(nodes.values(),key=lambda r:(r["start"],-r["end"])),"materials":list(materials.values()),
                   "events":inversions(doc,nodes),"ndh":matrix(doc,materials)}
    outputs["cells"]=[dict(sample=r["sample"],trait="li23."+r["gene"].lower(),
                           value=r["figure_state"],locator=r["locator"]) for r in outputs["ndh"]]
    for key,rows in outputs.items():
        with (folder/(key+".tsv")).open("w",encoding="utf-8",newline="") as fp:
            w = csv.DictWriter(fp,fieldnames=list(rows[0]),delimiter="\t",lineterminator="\n")
            w.writeheader()
            w.writerows(rows)
        print(key,len(rows))


if __name__=="__main__":
    main(Path(sys.argv[1]))
