"""导出 Zuntini & Carruthers (2024) 科级全树及补充表 1 的来源目。

数据 CC BY 4.0，https://doi.org/10.5281/zenodo.10778207
仅识别该归档的格式。参见 docs/research/06-families.md。
"""
import argparse
from hashlib import sha256
from io import BytesIO
import json
import math
from pathlib import Path
import re
import sys
from xml.etree import ElementTree as ET
from zipfile import ZipFile

TREES = "a13734f0549661ee4a1273b3ef61b4326da29789d3b3ce7b1723f362dee65f66"
TABLES = "42786688fa88032e7f30a2e57bf100d83752509b82b0144ba58af044695f3adf"
METRICS = ("q1", "q2", "q3", "pp1")
FIELD = re.compile(r"(?:^|-)(q[123]|pp1)=([0-9.]+(?:E[-+]?\d+)?)")


def checked_zip(path, digest):
    raw = path.read_bytes()
    if sha256(raw).hexdigest() != digest:
        raise ValueError(f"{path} 与 Zenodo 10778207 v1 的归档不符")
    return ZipFile(BytesIO(raw))


def source_orders(path, species):
    """以工作表的单元格坐标定位，跳过空白列也不会错位。"""
    with checked_zip(path, TABLES) as archive:
        workbook = archive.read("Figures_tables_files/Supplementary_Tables.xlsx")
    with ZipFile(BytesIO(workbook)) as book:
        sheet = ET.fromstring(book.read("xl/workbook.xml")).find(".//{*}sheet")
        if sheet.get("name") != "Suppl. Tab. 1":
            raise ValueError("缺少补充表 1")
        strings = ET.fromstring(book.read("xl/sharedStrings.xml"))
        shared = ["".join(item.itertext()) for item in strings]
        header = {"A": "label", "F": "Order", "G": "Family", "AE": "Tip_in_tree"}
        mapping, ids, tips = {}, set(), set()
        with book.open("xl/worksheets/sheet1.xml") as xml:
            for _, row in ET.iterparse(xml):
                if not row.tag.endswith("}row"):
                    continue
                values = {}
                for cell in row.findall("{*}c"):
                    col = cell.get("r").rstrip("0123456789")
                    if col in header:
                        value = cell.findtext("{*}v")
                        values[col] = shared[int(value)] if cell.get("t") == "s" else value
                number = int(row.get("r"))
                row.clear()
                if number == 1:
                    continue
                if number == 3:
                    if values != header:
                        raise ValueError("补充表列名变化")
                    continue
                label, order, family, tip = (values[key] for key in header)
                if not all([label, order, family, tip]) or label in ids or tip in tips:
                    raise ValueError(f"字段缺失或样本重复，行号 {number}")
                if mapping.setdefault(family, order) != order:
                    raise ValueError(f"来源科标签对应多个目 {family}")
                ids.add(label)
                tips.add(tip)
    if tips != species or len(tips) != 9524 or len(mapping) != 436:
        raise ValueError("补充表与全局物种树未对齐")
    return mapping


def parse(text, mapping):
    """此归档的二叉 Newick 子集。叶标签保持原样，内部节点保留源顺序。"""
    stack = []
    seen = set()
    for label in re.findall(r"[^(),;\s]+", text):
        name, children, order = None, [], None
        metrics = dict.fromkeys(METRICS)
        if label == "Root" or label.startswith("'["):
            right, left = stack.pop(), stack.pop()
            children = [left, right]
            if label == "Root":
                name = label
            else:
                fields = FIELD.findall(label[2:].split("]'", 1)[0])
                metrics = {k: float(v) for k, v in fields}
                if (len(fields) != 4 or metrics.keys() != set(METRICS)
                        or not all(0 <= v <= 1 for v in metrics.values())
                        or not math.isclose(sum(metrics[k] for k in METRICS[:3]), 1)):
                    raise ValueError(f"入边注释异常 {label}")
        else:
            name, length = label.rsplit(":", 1)
            if name in seen or length != "NaN":
                raise ValueError(f"重复标签或未知末端格式 {label}")
            seen.add(name)
            order = mapping[name]
        stack.append({"name": name, "children": children, "source_order": order, **metrics})
    if len(stack) != 1 or stack[0]["name"] != "Root" or seen != set(mapping):
        raise ValueError("树根或叶集合校验失败")
    return stack[0]


def order_signature(tree):
    """收缩单目内部节点，比较全部跨目分支及其注释，忽略同胞旋转。"""
    if not tree["children"]:
        return tree["source_order"]
    a, b = map(order_signature, tree["children"])
    if isinstance(a, str) and a == b:
        return a
    return frozenset([a, b]), tuple(tree[k] for k in METRICS)


def extract(tree_path, table_path):
    with checked_zip(tree_path, TREES) as archive:
        species = re.findall(r"[(,]([^:(),]+):", archive.read("Trees/2_global_tree.tre").decode())
        if len(species) != 9524:
            raise ValueError("物种树末端数异常")
        mapping = source_orders(table_path, set(species))
        orders = set(mapping.values())
        if len(orders) != 75:
            raise ValueError("来源目数异常")
        families = parse(archive.read("Trees/2_global_family_level.tre").decode(), mapping)
        reference = parse(archive.read("Trees/2_global_order_level.tre").decode(),
                          {name: name for name in orders})
        if order_signature(families) != order_signature(reference):
            raise ValueError("按来源目收缩科树后与目树及其注释不一致")
        return families


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("trees", type=Path, help="Trees.zip")
    parser.add_argument("tables", type=Path, help="Figures_tables_files.zip")
    args = parser.parse_args()
    json.dump(extract(args.trees, args.tables), sys.stdout, indent=2, allow_nan=False)
    print()
