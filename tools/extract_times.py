"""取 Zuntini & Carruthers 2024 两种根约束下的节点年龄（Ma）。

仅针对 https://doi.org/10.5281/zenodo.10778207 v1，原数据 CC BY 4.0。
完整说明见 docs/research/04-calibration.md。
"""
import argparse
from decimal import Decimal
import hashlib
import io
import json
from pathlib import Path
import re
import sys
from zipfile import ZipFile

SHA256 = "a13734f0549661ee4a1273b3ef61b4326da29789d3b3ce7b1723f362dee65f66"
ROOTS = {"young": 154, "old": 247}
REFERENCE = Path(__file__).resolve().parents[1] / "data" / "paftol.json"
SCALE = 1_000_000  # 原文件保留至 10^-6 Ma，按整数累加避免浮点漂移。


def parse(text):
    """该归档的二叉 Newick 子集，返回 (标签, 子树, 入边时长)。"""
    tokens = iter(re.findall(r"[(),:;]|[^(),:;]+", text.strip()))

    def expect(symbol):
        if next(tokens, None) != symbol:
            raise ValueError(f"缺少 {symbol}")

    def node(root=False):
        label = next(tokens)
        children = []
        if label == "(":
            label = None
            children.append(node())
            expect(",")
            children.append(node())
            expect(")")
        elif not re.fullmatch("[A-Za-z-]+", label):
            raise ValueError(f"标签异常 {label}")
        duration = 0
        if not root:
            expect(":")
            value = Decimal(next(tokens)) * SCALE
            if value <= 0 or int(value) != value:
                raise ValueError("枝长或小数位数异常")
            duration = int(value)
        return label, children, duration

    tree = node(True)
    expect(";")
    if next(tokens, None) is not None:
        raise ValueError("树后有额外内容")
    return tree


def index(tree, level, root_ma):
    """按后代叶集合索引入边终点年龄，并检查所有根到叶路径。"""
    ages = {}
    tips = []

    def visit(item, parent_age):
        label, children, duration = item
        age = parent_age - duration
        if not children:
            tips.append(age)
            key = frozenset([label])
            age = 0
        else:
            if age <= 0:
                raise ValueError("内部节点年龄异常")
            key = frozenset().union(*(visit(c, age) for c in children))
        if key in ages:
            raise ValueError(f"后代集合重复 {key}")
        ages[key] = age / SCALE
        return key

    expected = "Amborellales" if level == "order" else "Amborellaceae"
    count = 70 if level == "order" else 424
    if (expected, [], root_ma * SCALE) not in tree[1]:
        raise ValueError(f"根位置或年代不匹配 {level}")
    if len(visit(tree, root_ma * SCALE)) != count:
        raise ValueError(f"叶标签数不匹配 {level}")
    if max(map(abs, tips)) > 10 or max(tips) - min(tips) > 10:
        raise ValueError(f"超度量误差过大 {level} {min(tips)} {max(tips)}")
    return ages


def combine(tree, ages, root_name):
    def visit(item):
        label, children, _ = item
        pairs = [visit(child) for child in children]
        key = frozenset().union(*(p[0] for p in pairs)) if pairs else frozenset([label])
        node = {"name": label, "children": [p[1] for p in pairs]}
        for scenario, lookup in ages.items():
            if key not in lookup:
                raise ValueError(f"缺少对应支系 {key}")
            node[scenario] = lookup[key]
        return key, node

    labels, result = visit(tree)
    if root_name == "Alismatales" and (tree[0] != root_name or len(labels) != 14):
        raise ValueError("参考树范围异常")
    result["name"] = root_name
    return result


def reference_tree(item):
    children = [reference_tree(child) for child in item["children"]]
    if children and len(children) != 2:
        raise ValueError("参考树出现非二叉分支")
    return item["name"], children, None


def extract(path):
    raw = path.read_bytes()
    if hashlib.sha256(raw).hexdigest() != SHA256:
        raise ValueError("需要 Zenodo 10778207 v1 的 Trees.zip")
    result = {}
    with ZipFile(io.BytesIO(raw)) as archive:
        for level in ("order", "family"):
            trees, ages = {}, {}
            for scenario, root_ma in ROOTS.items():
                member = f"Trees/3_calibrated_{level}_level_{scenario}_tree.tre"
                trees[scenario] = parse(archive.read(member).decode())
                ages[scenario] = index(trees[scenario], level, root_ma)
            if ages["young"].keys() != ages["old"].keys():
                raise ValueError(f"两情景的取样或拓扑不一致 {level}")
            if level == "order":
                result["orders"] = combine(trees["young"], ages, "Angiosperms")
            else:
                # 按参考树排列子节点。只有每个后代集合在两树都存在才输出。
                ref = reference_tree(json.loads(REFERENCE.read_text(encoding="utf-8")))
                result["families"] = combine(ref, ages, "Alismatales")
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    json.dump(extract(parser.parse_args().archive), sys.stdout, indent=2, allow_nan=False)
    print()
