"""Read only the public, dated TREE1 summary, never its accompanying alignment."""
import hashlib
import json
from pathlib import Path
import re
import sys
import tarfile

ARCHIVE = "683caf6ed8527a4dd1d9ba51ca8ef9ab5280bdd00cbea9e8c8cc089739ef8d4b"
LABELS = "a38fd175b7697fa2a90fdf00ce0064acb0c94bdfeb9844fae5432ebb11ad93b1"
MEMBER = "6_divergence_time/alismatales_40genes_1000M_generations_fix_hypothesis1.10percent.tre"
KEEP = set("""tofi16023 spolyrhiza290 lemnmino alis16021 butos318 halo16018 enha16003 najamino
apon20128364 sches319 trigmari maunchen cymonodo posiocea potacris zmarina324 zostmuel zostjapo""".split())


def extract(archive, names):
    for path, sha in ((archive, ARCHIVE),(names, LABELS)):
        if hashlib.sha256(path.read_bytes()).hexdigest() != sha:
            raise ValueError("unrecognised Figshare file")
    with tarfile.open(archive,"r:gz") as tar:
        data = tar.extractfile(MEMBER).read().decode()
    taxa = dict(line.split() for line in names.read_text().splitlines() if line.strip())
    ids = dict(re.findall(r"^\s*(\d+) (\w+)", data, re.M))
    if len(ids) != 95 or not KEEP <= set(ids.values()) <= taxa.keys():
        raise ValueError("translation table")
    raw = data.split("tree TREE1 = ")[1].split(";")[0]
    tokens = iter(re.findall(r"\[&[^\]]+\]|[(),]|:[0-9.eE+-]+|\d+", raw))
    selected = set()

    def parse():
        token = next(tokens)
        kids = []
        if token == "(":
            kids.append(parse())
            if next(tokens) != ",":
                raise ValueError("expected binary tree")
            kids.append(parse())
            if next(tokens) != ")":
                raise ValueError("unbalanced")
        annotation = next(tokens)
        if not next(tokens).startswith(":"):
            raise ValueError("missing edge length")
        if not kids:
            code = ids[token]
            if code not in KEEP:
                return None
            selected.add(code)
            return {"sample":code,"name":taxa[code].replace("_"," "),"children":[],"age":0}
        kids = [k for k in kids if k]
        if len(kids) < 2:
            return kids[0] if kids else None
        value = float(re.search(r"[,\x26]height=([^,]+)",annotation)[1])
        bounds = re.search(r"[,\x26]height_95%_HPD=\{([^,]+),([^}]+)\}",annotation)
        lo, hi = map(float,bounds.groups())
        if not (0 <= lo <= value <= hi and all(k["age"] < value for k in kids)):
            raise ValueError("time or HPD")
        return {"children":kids,"age":value,"younger":lo,"older":hi}
    tree = parse()
    if selected != KEEP or next(tokens,None) is not None:
        raise ValueError("tree not fully consumed")
    return tree


if __name__ == "__main__":
    print(json.dumps(extract(*map(Path,sys.argv[1:])), indent=2))
