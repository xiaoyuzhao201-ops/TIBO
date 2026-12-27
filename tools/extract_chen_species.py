"""Read the Chen et al. (2022) ASTRAL figure, not the Figshare alignment archive.

Requires PyMuPDF 1.28.2. Inputs: PMC9070837.1.pdf, Supplementary Tables S1-8.xlsx,
and Figshare v9 file 31387714. To avoid fetching sequence packages there is
deliberately no bulk download step. Figure 1 support was transcribed by hand.
"""
import csv
import gzip
import hashlib
import io
from pathlib import Path
import sys
from xml.etree import ElementTree as ET
from zipfile import ZipFile

import pymupdf

HASHES = (
    "8c4867ff700838524de93413dd7932f4ff1dc3d7e0807bcbc8df2a0db74db80b",
    "f82f3957f4f7752407f663fad65870dc386cbe56ed30a3e2ef11a68e55cc6772",
    "a38fd175b7697fa2a90fdf00ce0064acb0c94bdfeb9844fae5432ebb11ad93b1",
)
# One-based Excel rows matched to Fig. 2, top down. Not tree edges.
ROWS = list(map(int, """18 19 20 15 8 9 12 10 11 17 3 14 13 4 5 6 16 7
35 36 26 30 29 24 34 25 31 32 22 21 23 28 27 33 37
55 51 54 50 52 53 56 57 49 45 47 48 44 63 58 59 60 62 61 65 64 66
40 41 39 38 43 42
77 76 78 95 87 86 70 89 90 81 88 71 94 72 80 96 97 73 75 74 79 82 84 92 91
69 68 67""".split()))
ISSUES = {
    6: "图 2 和表 S1 标作赞比亚的 C. parnassifolia，归档表为 C. reniformis。",
    9: "表 S1 记为杂交材料，不能按独立野生种处理。",
    11: "图 2、表 S1 与归档表的属名或种加词拼写不一致。",
    15: "表 S1 标为亚种，归档表作 Alisma orientale。",
    25: "图 2 和归档表写 hemperichii，表 S1 写 hemprichii。",
    27: "表 S1 鉴定到变种 songmingensis，图 2 仅到种。",
    37: "归档表写 intortifolius，表 S1 和图 2 写 intortusifolius。",
    42: "图 2、表 S1 用 Stuckenia，归档表用 Potamogeton。",
    44: "归档表写 noltei，表 S1 和图 2 写 noltii。",
    49: "图 2 和归档表写 isoetifoium，表 S1 写 isoetifolium。",
    51: "归档表属名拼作 Cymodecea，表 S1 和图 2 用 Cymodocea。",
    62: "图 2 和归档表拼作 Apnogeton，表 S1 用 Aponogeton。",
    63: "图 2 为 A. distachyos，表 S1 和归档表为 A. abyssinicus。仅依排除法候选配对，物种身份未决。",
    69: "图 2 和归档表写 corata，表 S1 写 cordata。",
    78: "表 S1 将该名称注明为 C. bicolor 的异名。",
    81: "表 S1 记为栽培品种，图 2 称 A. andraeanum var albama。",
    87: "图 2 和表 S1 用 Spirodela，归档表与图 1 用 Landoltia。",
    88: "表 S1 写 polyrrhiza，图 2 和归档表写 polyrhiza。",
    90: "图 2 写 Trithuria，图 1、表 S1 与归档表写 Triantha。",
}
# Figure 1 green annotations. Intervals are inclusive Fig. 2 leaf numbers.
SUPPORT = {(1, 88): "0.99", (36, 43): "0.5", (64, 70): "0.99"}


def check(ok, why):
    if not ok:
        raise ValueError(why)


def figure(pdf):
    with pymupdf.open(stream=pdf, filetype="pdf") as doc:
        page = doc[4]
        paths = page.get_drawings()
        labels = []
        for block in page.get_text("dict")["blocks"]:
            for line in block.get("lines", []):
                x, y = line["bbox"][:2]
                name = "".join(s["text"] for s in line["spans"]).strip()
                if 54 < y < 378 and 144 < x < 306 and " " in name:
                    labels.append((y, name))
    labels.sort()
    # Cropped range also includes Nxx annotations; reject them by format.
    labels = [(y, n) for y, n in labels if not (n.startswith("N") and n[1].isdigit())]
    check(len(labels) == 91 and all(abs(y - 54.2 - i*3.579) < 0.85
                                   for i, (y, _) in enumerate(labels)), "Fig. 2 label alignment")
    # Path boundaries in the pinned PDF. 10-component elbow paths have round
    # caps extending half a stroke (0.184 pt) beyond the shared vertical join.
    def rect(i):
        return paths[i]["rect"]

    def cap(i):
        return 0.184 if len(paths[i]["items"]) == 10 else 0

    pairs = {}
    for i in range(252, 439):
        for j in range(252, 439):
            y = rect(i).y1 - cap(i)
            if abs(rect(i).x0-rect(j).x0) < 0.02 and abs(y-rect(j).y0-cap(j)) < 0.023:
                check(i not in pairs, "ambiguous elbow")
                pairs[i] = (j, rect(i).x0, y)
    check(len(pairs) == 87, "changed drawing paths")
    # Hand-checked elbows with shifted or overlapping caps: tips 49–50,
    # 53–54, and the Alismataceae plus Hydrocharitaceae/Butomaceae split.
    pairs.update({318: (261, 269.5, 229.43), 396: (379, 267, 243.745),
                  414: (436, 188.85, 133.75)})
    check(len(set(pairs) | {j for j, _, _ in pairs.values()}) == 180, "reused path")
    used = set()

    def trace(i):
        check(i not in used, "cyclic drawing")
        used.add(i)
        j, _, _ = pairs[i]
        children = []
        for k, h in ((i, rect(i).y0), (j, rect(j).y1)):
            near = min(pairs, key=lambda a: abs(pairs[a][2]-h) + abs(pairs[a][1]+0.18-rect(k).x1))
            _, x, y = pairs[near]
            if near != i and abs(y-h) < 0.46 and abs(x+0.18-rect(k).x1) < 0.5:
                children.append(trace(near))
            else:
                leaf = (h-55.83)/3.579
                check(abs(leaf-round(leaf)) < 0.15, "off-grid terminal")
                children.append(round(leaf)+1)
        return tuple(children)

    tree = trace(419)  # split of Tofieldiaceae from the remaining Alismatales
    check(len(used) == 90, "missing internal node")
    return tree, [name for _, name in labels]


def table(xlsx):
    with ZipFile(io.BytesIO(xlsx)) as z:
        strings = ["".join(s.itertext()) for s in ET.fromstring(z.read("xl/sharedStrings.xml"))]
        rows = ET.fromstring(z.read("xl/worksheets/sheet1.xml")).findall(".//{*}row")
    result = {}
    family = None
    for r in rows:
        n = int(r.get("r"))
        if not 3 <= n <= 98:
            continue
        cells = {}
        for c in r:
            key = c.get("r").rstrip("0123456789")
            v = c.findtext("{*}v")
            cells[key] = (strings[int(v)] if c.get("t") == "s" else v) or ""
        family = cells.get("A") or family
        result[n] = (family, cells["B"].strip(), cells["D"], cells["E"], cells["H"])
    return result


def encode(records):
    text = io.StringIO()
    writer = csv.DictWriter(text, delimiter="\t", fieldnames=list(records[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(records)
    return gzip.compress(text.getvalue().encode(), mtime=0)


def extract(pdf, xlsx, taxa):
    check(tuple(hashlib.sha256(b).hexdigest() for b in (pdf, xlsx, taxa)) == HASHES,
          "source differs from the reviewed edition")
    tree, labels = figure(pdf)
    records = table(xlsx)
    names = dict(line.split() for line in taxa.decode().splitlines() if line.strip())
    samples = []
    for i, (n, label) in enumerate(zip(ROWS, labels), 1):
        family, full, code, voucher, data_source = records[n]
        name = " ".join(full.split()[:2]).rstrip(",")
        samples.append(dict(sample="c22-"+code, scientific_name=name, genus=name.split()[0],
                            family=family, order="Alismatales", label=label,
                            possible_issues=ISSUES.get(i, ""), sample_code=code, row=n,
                            figure_position=i, s1_name=full, archive_name=names[code],
                            voucher=voucher, data_source=data_source))
    check(len({r["sample"] for r in samples}) == 91 and len({r["family"] for r in samples}) == 13,
          "invalid tip sample mapping")
    check(set(names) - {r["sample_code"] for r in samples} == {"acoramer", "atri291", "austscan", "nympcolor"},
          "unexpected outgroups")
    nodes = []
    seen = []
    intervals = set()

    def visit(branch, parent):
        if isinstance(branch, int):
            seen.append(branch)
            sample = samples[branch-1]["sample"]
            nodes.append(dict(id=sample, parent=parent, sample=sample, LPP="", support_basis=""))
            return branch, branch
        row = {}
        nodes.append(row)
        left, right = branch
        first, last = left, right
        while isinstance(first, tuple):
            first = first[0]
        while isinstance(last, tuple):
            last = last[1]
        span = (first, last)
        intervals.add(span)
        ident = f"c22-node-{first:02}-{last:02}"
        value, basis = "1", "fig1_caption"
        if span in SUPPORT:
            value, basis = SUPPORT[span], "fig1_green"
        elif not parent or span == (39, 41):
            value, basis = "", ""
        row.update(id=ident, parent=parent, sample="", LPP=value, support_basis=basis)
        visit(left, ident)
        visit(right, ident)
        return span

    visit(tree, "")
    check(seen == list(range(1, 92)) and len(intervals) == 90, "incomplete topology")
    check(set(SUPPORT) | {(39, 41), (1, 63), (64, 88), (89, 91)} <= intervals, "unexpected clades")
    return {"chen.tsv.gz": encode(nodes), "chen_samples.tsv.gz": encode(samples)}


def write(files, dest):
    for name, data in files.items():
        (dest / name).write_bytes(data)


if __name__ == "__main__":
    if len(sys.argv) != 4:
        sys.exit("usage: python tools/extract_chen_species.py article.pdf tables.xlsx taxon_list_nov52021")
    write(extract(*(Path(p).read_bytes() for p in sys.argv[1:])),
          Path(__file__).resolve().parents[1] / "data/genetic")
