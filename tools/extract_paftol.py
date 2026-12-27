"""从 Zuntini & Carruthers (2024) 的指定树提取泽泻目，输出到 stdout。

原数据 CC BY 4.0，https://doi.org/10.5281/zenodo.10778207
仅识别该版本的科级树格式。来源、字段及再现方法见 docs/research/02-phylogeny.md。
"""
import argparse
import hashlib
import io
import json
import math
from pathlib import Path
import re
import sys
from zipfile import ZipFile

SHA256 = "a13734f0549661ee4a1273b3ef61b4326da29789d3b3ce7b1723f362dee65f66"
MEMBER = "Trees/2_global_family_level.tre"
FAMILIES = set("""
Alismataceae Aponogetonaceae Araceae Butomaceae Cymodoceaceae Hydrocharitaceae
Juncaginaceae Maundiaceae Posidoniaceae Potamogetonaceae Ruppiaceae
Scheuchzeriaceae Tofieldiaceae Zosteraceae
""".split())
KEYS = ("q1", "q2", "q3", "pp1")
# 数值可能含负指数，不能直接按连字符切开。
FIELD = re.compile(r"(?:^|-)(q[123]|pp1)=([0-9.]+(?:E[-+]?\d+)?)")


def extract(path):
    raw = path.read_bytes()
    if hashlib.sha256(raw).hexdigest() != SHA256:
        raise ValueError("Trees.zip 与 Zenodo 10778207 v1 不符，请复核来源和版本")
    with ZipFile(io.BytesIO(raw)) as archive:
        tree = archive.read(MEMBER).decode().strip()

    # 每个栈元素是 (后代科名集合, 输出节点)。只保留完整匹配的单系群。
    stack = []
    matches = []
    for token in re.findall(r"[(),;]|[^(),;]+", tree):
        if token in ("(", ",", ")"):
            continue
        if token == "Root":
            break
        label, _length = token.rsplit(":", 1)
        if label.startswith("'["):
            right, left = stack.pop(), stack.pop()
            names = left[0] | right[0]
            children = [left[1], right[1]]
            metrics = {k: float(v) for k, v in FIELD.findall(label[2:-2])}
            if names <= FAMILIES and (
                len(names) != len(left[0]) + len(right[0])
                or metrics.keys() != set(KEYS)
                or not all(0 <= v <= 1 for v in metrics.values())
                or not math.isclose(sum(metrics[k] for k in KEYS[:3]), 1)
            ):
                raise ValueError(f"科名重复或分支注释异常 {label}")
            name = None
        else:
            name = label
            names, children = {name}, []
            metrics = dict.fromkeys(KEYS)
        node = {"name": name, "children": children, **metrics}
        if names == FAMILIES:
            node["name"] = "Alismatales"
            matches.append(node)
        stack.append((names, node))
    if len(matches) != 1:
        raise ValueError("没有唯一匹配的泽泻目子树")
    return matches[0]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path, help="Zenodo 10778207 v1 Trees.zip")
    json.dump(extract(parser.parse_args().archive), sys.stdout, indent=2, allow_nan=False)
    print()
