"""按精确后代样本集合映射 PAFTOL 时间树，输出压缩 TSV 到 stdout。

Zuntini & Carruthers (2024), CC BY 4.0, https://doi.org/10.5281/zenodo.10778207
见 docs/research/21-global-times.md。--fetch 仅取两个已核验的树成员。
"""
import argparse
import csv
import gzip
from hashlib import sha256
import io
from pathlib import Path
import re
import subprocess
import sys
import zlib

DATA = Path(__file__).resolve().parents[1] / "data" / "genetic"
URL = "https://zenodo.org/records/10778207/files/Analyses.zip?download=1"
# 在 v1 ZIP 中的原始 DEFLATE 负载偏移、压缩长度、解压后的 SHA256。
FILES = {
    154: ("young_tree_smoothing_10.tre", 758675703, 207516,
          "9be5b2e66e100e61c3be2cf0ce55cf520dd1315f40bdec1bfa6d50f098bf1b45"),
    247: ("old_tree_smoothing_10.tre", 759091325, 209577,
          "a980200557ad7ad28b27e5a13e428455cf97c6362b94aaf1513e5ca065ea52f9"),
}
# 补充表 1 的 F/G/H/I 对应校准树，AE 对应核树，A 对应唯一样本编号。
RENAMED = {
    "s11077": ("Dioscoreales_Burmanniaceae_Thismia_rodwayi",
               "Dioscoreales_Thismiaceae_Thismia_rodwayi"),
    "s29933": ("Lamiales_Paulowniaceae_Wightia_borneensis",
               "Lamiales_Wightiaceae_Wightia_borneensis"),
}
SCALE = 1_000_000


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def member(folder, root, fetch):
    name, offset, size, digest = FILES[root]
    path = folder / name
    if path.exists():
        raw = path.read_bytes()
    elif fetch:
        packed = subprocess.check_output([
            "curl", "-fsSL", "--max-time", "90", "--retry", "2", "--max-filesize", str(size),
            "--range", f"{offset}-{offset+size-1}", URL,
        ])
        require(len(packed) == size, "归档版本或 Range 响应异常")
        raw = zlib.decompress(packed, -15)
    else:
        raise FileNotFoundError(f"未找到 {path}，可用 --fetch 取回两棵树")
    require(sha256(raw).hexdigest() == digest, f"来源树校验失败 {name}")
    if not path.exists():
        folder.mkdir(parents=True, exist_ok=True)
        with path.open("xb") as out:
            out.write(raw)
    return raw.decode().strip()


def read_tsv(path):
    with gzip.open(path, "rt", encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def nuclear(directory):
    rows = read_tsv(directory / "nuclear_samples.tsv.gz")
    samples = {r["sample"]: r for r in rows}
    require(len(samples) == len(rows) == len({r["label"] for r in rows}) == 9512,
            "核树样本表重复或缺失")
    for sid, (old, new) in RENAMED.items():
        row = samples[sid]
        fields = "_".join([row["order"], row["family"], row["scientific_name"].replace(" ", "_")])
        require(row["label"] == old and fields == new, f"样本标签不匹配 {sid}")
    lookup = {RENAMED[s][1] if s in RENAMED else row["label"]: s for s, row in samples.items()}
    require(len(lookup) == len(rows), "校准树样本标签发生碰撞")

    nodes = read_tsv(directory / "nuclear.tsv.gz")
    tree = {n["id"]: n["sample"] for n in nodes}
    require(len(tree) == len(nodes) == 19023, "核树节点编号重复或缺失")
    children = {n: [] for n in tree}
    children[""] = []
    for row in nodes:
        children[row["parent"]].append(row["id"])
    clades = {}

    def visit(node):
        require(node not in clades, "核树重复节点")
        if tree[node]:
            require(not children[node], "核树末端含子节点")
            members = frozenset([tree[node]])
        else:
            require(len(children[node]) == 2, "核树分叉异常")
            a, b = map(visit, children[node])
            require(a.isdisjoint(b), "核树样本重复")
            members = a | b
        clades[node] = members
        return members

    require(len(children[""]) == 1 and visit(children[""][0]) == samples.keys()
            and len(clades) == len(tree), "核树不连通或样本范围不符")
    return lookup, {n: clades[n] for n in tree}


def calibrations(text, lookup, root):
    """解析固定版本的二叉 Newick。整数单位为年，全部树龄相对现生。"""
    tokens = iter(re.findall(r"[(),;]|[^(),;]+", text))

    def expect(symbol):
        require(next(tokens, None) == symbol, f"预期符号 {symbol}")

    def read(is_root=False):
        tag = next(tokens)
        if tag == "(":
            a = read()
            expect(",")
            b = read()
            expect(")")
            children, sid = [a, b], None
            if is_root:
                return children, sid, 0
            edge = next(tokens)
        else:
            label, edge = tag.split(":")
            children, sid = [], lookup[label]
            edge = ":" + edge
        require(re.fullmatch(r":\d+\.\d{6}", edge), "枝长格式不符")
        duration = int(edge[1:].replace(".", ""))
        require(duration > 0, "枝长必须为正")
        return children, sid, duration

    tree = read(True)
    expect(";")
    require(next(tokens, None) is None, "树尾存在额外内容")
    anchor = lookup["Amborellales_Amborellaceae_Amborella_trichopoda"]
    require(([], anchor, root * SCALE) in tree[0], "冠节点位置或根龄不符")
    ages, residuals = {}, []

    def visit(node, start):
        children, sid, duration = node
        age = start - duration
        if children:
            require(age > 0, "内部节点年龄必须为正")
            a, b = (visit(c, age) for c in children)
            require(a.isdisjoint(b), "样本标签重复")
            members = a | b
        else:
            members = frozenset([sid])
            residuals.append(age)
            age = 0
        require(members not in ages, "同一后代集合重复出现")
        ages[members] = age
        return members

    present = visit(tree, root * SCALE)
    require(max(map(abs, residuals)) <= 10 and max(residuals) - min(residuals) <= 10,
            "超度量核验未通过")
    require(set(lookup.values()) - present == {"s24257"}, "校准样本缺失集合异常")
    return present, ages


def extract(directory, folder, fetch=False):
    lookup, nuclear_clades = nuclear(directory)
    present, young = calibrations(member(folder, 154, fetch), lookup, 154)
    other, old = calibrations(member(folder, 247, fetch), lookup, 247)
    require(present == other and young.keys() == old.keys(), "情景间后代集合不一致")
    for node, members in nuclear_clades.items():
        if members in young:
            yield (node, f"{young[members]/SCALE:.6f}", f"{old[members]/SCALE:.6f}", "exact")
        elif not members <= present:
            yield node, "", "", "sample_absent"
        else:
            yield node, "", "", "clade_absent"


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path, help="两份原始时间树所在的缓存目录")
    parser.add_argument("--fetch", action="store_true", help="仅在缓存缺失时按范围读取原树")
    parser.add_argument("--data", type=Path, default=DATA)
    args = parser.parse_args()
    rows = list(extract(args.data, args.folder, args.fetch))
    with gzip.GzipFile(filename="", fileobj=sys.stdout.buffer, mode="wb", mtime=0) as gz:
        with io.TextIOWrapper(gz, encoding="utf-8", newline="") as f:
            writer = csv.writer(f, delimiter="\t", lineterminator="\n")
            writer.writerow(("id", "age154", "age247", "status"))
            writer.writerows(rows)
