"""保留两种根约束下完整的 PAFTOL 9,511 末端时间树。

Zuntini & Carruthers (2024)，CC BY 4.0，https://doi.org/10.5281/zenodo.10778207
范围和字段语义见 docs/research/21-global-times.md。
"""
import argparse
import csv
import gzip
import io
from pathlib import Path
import re

if __package__:
    from . import extract_global_times as times
else:
    import extract_global_times as times


def topology(text, lookup):
    """直接从校准 Newick 读出左右分叉，用完整后代样本集合标识每个节点。"""
    children = {}
    stack = []
    for token in re.findall(r"[()]|[^(),;]+", text):
        if token == "(":
            stack.append(None)
        elif token == ")":
            right, left = stack.pop(), stack.pop()
            times.require(stack.pop() is None and left.isdisjoint(right), "分叉解析异常")
            members = left | right
            children[members] = (left, right)
            stack.append(members)
        elif not token.startswith(":"):
            label = token.split(":")[0]
            members = frozenset([lookup[label]])
            children[members] = ()
            stack.append(members)
    times.require(len(stack) == 1 and len(children) == 19021, "时间树节点数异常")
    return stack[0], children


def extract(folder, directory=times.DATA, fetch=False):
    lookup, clades = times.nuclear(directory)
    source = {members: key for key, members in clades.items()}
    times.require(len(source) == len(clades), "原核树后代集合不唯一")
    names = {r["sample"]: r["scientific_name"]
             for r in times.read_tsv(directory / "nuclear_samples.tsv.gz")}
    young = times.member(folder, 154, fetch)
    old = times.member(folder, 247, fetch)
    present, a = times.calibrations(young, lookup, 154)
    other, b = times.calibrations(old, lookup, 247)
    root, children = topology(young, lookup)
    times.require((root, children) == topology(old, lookup), "校准文件的分叉或同胞次序不同")
    times.require(root == present == other and children.keys() == a.keys() == b.keys(),
                  "校准节点集合不匹配")
    times.require(len(source.keys() & children.keys()) == 19009 and root not in source,
                  "时间树与原核树的对应范围异常")
    tree, material = [], []

    def visit(members, parent):
        identifier = f"d24-{len(tree)+1:05}"
        sample = ""
        if not children[members]:
            sample, = members
            times.require(names[sample] and a[members] == b[members] == 0, "末端记录异常")
            material.append((sample, names[sample]))
        tree.append((identifier, parent, sample, f"{a[members]/times.SCALE:.6f}",
                     f"{b[members]/times.SCALE:.6f}", source.get(members, "")))
        for child in children[members]:
            times.require(a[members] > a[child] and b[members] > b[child], "父子节点年龄倒置")
            visit(child, identifier)

    visit(root, "")
    times.require(len(tree) == 19021 and len(material) == 9511, "输出范围异常")
    return tree, material


def write(path, header, records):
    with path.open("wb") as raw, gzip.GzipFile(filename="", fileobj=raw, mode="wb", mtime=0) as gz:
        with io.TextIOWrapper(gz, encoding="utf-8", newline="") as stream:
            writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
            writer.writerow(header.split())
            writer.writerows(records)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache", type=Path, help="两份发表的时间树所在的缓存目录")
    parser.add_argument("output", type=Path)
    parser.add_argument("--data", type=Path, default=times.DATA)
    parser.add_argument("--fetch", action="store_true", help="按需取回两份原始时间树")
    args = parser.parse_args()
    tree, material = extract(args.cache, args.data, args.fetch)
    args.output.mkdir(parents=True, exist_ok=True)
    write(args.output / "tree.tsv.gz", "id parent sample age154 age247 source_node", tree)
    write(args.output / "material.tsv.gz", "sample scientific_name", material)
