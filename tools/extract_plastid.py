"""提取 Li 等（2021）PPA II 补图 S4 的矢量树并与表 S1 对齐。

仅支持指定输入，需 PyMuPDF 1.28.2。来源及方法见 docs/research/14-plastid.md。
原论文 DOI 10.1186/s12915-021-01166-2，CC BY 4.0。
"""
import argparse
from bisect import bisect_left
from collections import Counter
import csv
import gzip
from hashlib import sha256
import io
from pathlib import Path
import re
from xml.etree import ElementTree as ET
from zipfile import ZipFile

import pymupdf

FIGURE = "201fd6fc21c85f09abbbafc084b881369715548d274fc0e453a68dc8774c6f60"
TABLE = "dc7f7d0f1343d005d784e71b1f142dac3c36a257548f5efdfd5b4d6a6db39202"


def require(ok, message):
    if not ok:
        raise ValueError(message)


def key(label):
    # 图中 NC_012345 等代码的下划线被排为间隔。匹配前检查键唯一。
    return re.sub("[^a-zA-Z0-9]", "", label).lower()


def metadata(path):
    with ZipFile(path) as archive:
        strings = ET.fromstring(archive.read("xl/sharedStrings.xml"))
        shared = ["".join(v.itertext()) for v in strings]
        sheet = ET.fromstring(archive.read("xl/worksheets/sheet1.xml"))
    rows = {}
    for row in sheet.findall(".//{*}row"):
        fields = {}
        for c in row.findall("{*}c"):
            col = c.get("r").rstrip("0123456789")
            value = c.findtext("{*}v")
            if value is not None:
                fields[col] = shared[int(value)] if c.get("t") == "s" else value
        if fields.get("A") not in {"Angiosperm", "Gymnosperm"}:
            continue
        ref = key(" ".join(fields[k] for k in "BCEG"))
        require(ref and ref not in rows, "S1 复合键不唯一")
        rows[ref] = (row.get("r"), fields)
    require(len(rows) == 4792, "S1 记录数异常")
    return rows


def deduplicate(entries):
    # 原图按纸页切割。同一对象跨页时，绘图指令在相邻页重复。
    result = []
    for entry in sorted(entries, key=lambda v: v[1]):
        if result and all(abs(a - b) < 0.03 for a, b in zip(result[-1][:2], entry[:2])):
            for a, b in zip(result[-1][2:], entry[2:]):
                require(key(a) == key(b) if isinstance(a, str) else abs(a - b) < 0.05,
                        "跨页对象不一致")
            # 相邻页的一份 Limeum sp. 标签丢失句点，保留有标点的完整行。
            if isinstance(entry[-1], str) and entry[-1].count(".") > result[-1][-1].count("."):
                result[-1] = entry
        else:
            result.append(entry)
    return result


def shapes(path):
    forks, bars, supports, labels = [], [], [], []
    with pymupdf.open(path) as pdf:
        require(len(pdf) == 31, "S4 页数异常")
        for page in pdf:
            drawings = page.get_drawings()
            # 两个背景框保存了整幅图的坐标偏移。使用它们消除分页误差。
            offset = -drawings[0]["rect"].y0
            for drawing in drawings[2:]:
                rect = drawing["rect"]
                parts = drawing["items"]
                y = (rect.y0 + rect.y1) / 2 + offset
                if drawing["type"] == "s":
                    require(len(parts) == 9, "S4 分叉路径发生变化")
                    forks.append((parts[4][1].x, y, parts[1][1].x,
                                  rect.y0 + offset, rect.y1 + offset))
                else:
                    require(len(parts) == 1 and parts[0][0] == "re", "S4 横边格式异常")
                    bars.append((rect.x0, y, rect.x1))
            blocks = page.get_text("dict", clip=pymupdf.INFINITE_RECT())["blocks"]
            for block in blocks:
                for line in block["lines"]:
                    for span in line["spans"]:
                        x, y, right, _ = span["bbox"]
                        text = span["text"].strip()
                        if x < 600 and text.isdigit():
                            supports.append((x, y + offset, right, text))
                        if abs(x - 600.075) < 0.1 and "#" in text:
                            labels.append((x, y + offset, right, text))
    forks, bars, supports, labels = map(deduplicate, (forks, bars, supports, labels))
    require(tuple(map(len, (forks, bars, supports, labels))) == (4781, 9563, 4781, 4782),
            "图形对象计数异常")
    return forks, bars, supports, labels


def single(items, y, tolerance, condition):
    start = bisect_left(items, y - tolerance, key=lambda v: v[1])
    stop = bisect_left(items, y + tolerance, key=lambda v: v[1])
    matches = [i for i in range(start, stop) if condition(items[i])]
    require(len(matches) == 1, f"纵坐标 {y} 附近未得到唯一匹配 {matches}")
    return matches[0]


def trace(forks, bars, supports, labels):
    children = {i: [] for i in range(len(forks))}
    parent, bp, leaf_labels = {}, {}, {}
    used_bars, used_bp = set(), set()
    for i, (_, _, start, top, bottom) in enumerate(forks):
        for y in (top, bottom):
            h = single(bars, y, 0.03, lambda v: abs(v[0] - start) < 0.03)
            require(h not in used_bars, "横边重复使用")
            used_bars.add(h)
            x0, center, x1 = bars[h]
            if x1 > 598:
                k = single(labels, center - 3.24, 1, lambda v: True)
                child = k + len(forks)
                leaf_labels[child] = labels[k][3]
            else:
                child = single(forks, center, 0.03, lambda v: abs(v[0] - x1) < 0.3)
                k = single(supports, center - 5.55, 0.03,
                           lambda v: abs((v[0] + v[2] - x0 - x1) / 2) < 0.3)
                require(k not in used_bp, "支持度重复使用")
                used_bp.add(k)
                bp[child] = int(supports[k][-1])
                require(0 <= bp[child] <= 100, "BP 超量程")
            require(child not in parent, "出现多父节点")
            parent[child] = i
            children[i].append(child)
    roots = set(children) - set(parent)
    require(len(roots) == 1 and len(bp) == 4780 and len(leaf_labels) == 4782, "树不完整")
    root = roots.pop()
    leftover = [bar for i, bar in enumerate(bars) if i not in used_bars]
    require(len(leftover) == 1 and leftover[0][0] < 3
            and abs(leftover[0][1] - forks[root][1]) < 0.2, "根部引线异常")
    # 跨页显示的 100 在下一页另有截断的 00。仅放行此一个同基线、同右端残片。
    spare = [entry for i, entry in enumerate(supports) if i not in used_bp]
    require(len(spare) == 1 and spare[0][-1] == "00", "未匹配的 BP")
    full = single(supports, spare[0][1], 0.03,
                  lambda v: abs(v[2] - spare[0][2]) < 0.03 and v[-1] == "100")
    require(full in used_bp, "未核对残片对应值")
    return root, children, bp, leaf_labels


def preorder(node, children):
    yield node
    for child in children.get(node, []):
        yield from preorder(child, children)


def extract(figure, table):
    require(sha256(figure.read_bytes()).hexdigest() == FIGURE, "S4 校验失败")
    require(sha256(table.read_bytes()).hexdigest() == TABLE, "S1 校验失败")
    rows = metadata(table)
    root, children, bp, labels = trace(*shapes(figure))
    visited = list(preorder(root, children))
    require(len(visited) == len(set(visited)) == 9563, "树不连通")
    require([i for i in visited if i in labels] == sorted(labels), "叶序发生交叉")
    matches = {i: rows.pop(key(label)) for i, label in labels.items()}
    require(Counter(r["C"] for _, r in rows.values()) == Counter(
        Balanophoraceae=6, Thismiaceae=1, Apodanthaceae=1, Rafflesiaceae=1, Mitrastemonaceae=1
    ), "未入图样本不符合论文报告的 5 科 10 份样本")
    outgroup, crown = children[root]
    for node, group, count in [(outgroup, "Gymnosperm", 165), (crown, "Angiosperm", 4617)]:
        groups = Counter(matches[i][1]["A"] for i in preorder(node, children) if i in labels)
        require(groups == {group: count}, "外群或被子植物取样异常")
    nodes, samples, parent = [], [], {crown: ""}
    for i in preorder(crown, children):
        code = f"p21-{len(nodes)+1:05}"
        sample = ""
        if i in labels:
            line, row = matches[i]
            sample = f"p21-s{len(samples)+1:04}"
            samples.append((sample, row["E"], row["D"], row["C"], row["B"], labels[i], row["G"], line))
        else:
            for child in children[i]:
                parent[child] = code
        nodes.append((code, parent[i], sample, bp.get(i, "")))
    return nodes, samples


def write(path, fields, rows):
    with path.open("wb") as raw, gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as gz:
        with io.TextIOWrapper(gz, encoding="utf-8", newline="") as stream:
            output = csv.writer(stream, delimiter="\t", lineterminator="\n")
            output.writerow(fields.split())
            output.writerows(rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("figure", type=Path, help="Fig. S4 PDF")
    parser.add_argument("table", type=Path, help="Table S1 XLSX")
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    tree, samples = extract(args.figure, args.table)
    args.output.mkdir(parents=True, exist_ok=True)
    write(args.output / "plastid.tsv.gz", "id parent sample BP", tree)
    write(args.output / "plastid_samples.tsv.gz",
          "sample scientific_name genus family order label code table_row", samples)
