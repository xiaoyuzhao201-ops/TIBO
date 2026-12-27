"""Join attested Chinese lookup labels to the APG V name list. See docs/research/09-zh.md."""
import csv
import hashlib
from pathlib import Path
import re
import sys

import pymupdf

ROOT = Path(__file__).resolve().parents[1]
LIU_SHA256 = "43f82fbd32e504e32af101e4204985fd8884d875ac11f737eb3d234c2202d772"
# Individual name attestations checked outside Fig. S1. No automatic spelling conversions.
ADDITIONAL = {
    "Cardiopteridales": ("心翼果目", "kib26", "2）目级调整"),
    "Stemonuraceae": ("金檀木科", "kib26", "2）目级调整"),
    "Asphodelaceae": ("阿福花科", "ipzh", "Aloe vera · 分类路径"),
    "Viburnaceae": ("荚蒾科", "ipzh", "Viburnaceae · 科名标题"),
    "Nyssaceae": ("蓝果树科", "focny", "13: 300 · NYSSACEAE"),
    "Francoaceae": ("花莖草科", "sheue20", "v2 · Geraniales · Francoaceae"),
    "Ripogonaceae": ("菝葜藤科", "sheue20", "v2 · Liliales · Ripogonaceae"),
}


def extract(pdf):
    if hashlib.sha256(pdf).hexdigest() != LIU_SHA256:
        raise ValueError("Expected Liu et al. 2015 Fig. S1, pinned PDF")
    with (ROOT / "data/taxonomy/apgv.tsv").open(encoding="utf-8") as f:
        ranks = {r["name"]: r["rank"] for r in csv.DictReader(f, delimiter="\t")}
    if list(ranks.values()).count("order") != 66 or list(ranks.values()).count("family") != 407:
        raise ValueError("Review changed APG V reference list")
    with pymupdf.open(stream=pdf, filetype="pdf") as doc:
        lines = doc[0].get_text().splitlines()
    labels = {}
    for line in lines:
        match = re.fullmatch(r"([一-龥]+[科目]) *([A-Za-z]+)", line)
        if match and match[2] in ranks:
            zh, name = match.groups()
            if name in labels:
                raise ValueError(f"Ambiguous PDF label for {name}")
            labels[name] = [(zh, "liu", f"Fig. S1 · p. 1 · {name}")]
    if len(labels) != 466:
        raise ValueError("Unexpected number of Liu matches")
    for name, row in ADDITIONAL.items():
        labels.setdefault(name, []).append(row)
    if set(labels) != set(ranks) - {"Tiganophytaceae"}:
        raise ValueError("Review coverage and unresolved names")
    for name, rank in ranks.items():
        for zh, source, locator in labels.get(name, []):
            if not zh.endswith({"family": "科", "order": "目"}[rank]):
                raise ValueError(f"Rank mismatch for {name}")
            yield name, zh, source, locator


if __name__ == "__main__":
    rows = list(extract(Path(sys.argv[1]).read_bytes()))
    writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    writer.writerow(("latin", "zh", "source", "locator"))
    writer.writerows(rows)
