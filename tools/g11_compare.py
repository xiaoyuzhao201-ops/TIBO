"""Recompute the G11 protocol gates and the subsequent G23 membership comparison.

Uses standard Python only. The crosswalk is based on registered descendant sets.
"""
from collections import Counter
from pathlib import Path
from hashlib import sha256
from fractions import Fraction
import argparse
import gzip
import json
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from tibo.systematics import ensure, rows, tsv, dump
from tibo.systematics.tree import Index
from tibo.systematics.compare import signature

EXTERNAL = {"nuclear": ("z24", "z24retained", "z24cut", "z24raw"),
            "chen": ("chen", "chen50"), "onekp": ("onekp", "onekpraw")}
STAGES = ("fixed", "neighbourhood", "oriented", "held_out", "locus_review", "original_rule")


def assess(r):
    fixed = ("-" not in r["ties"] and int(r["forced"]) == 353 and
             r["halves"] == "FF" and r["tenths"] == "F" * 10)
    neighbourhood = r["local"] == "1" and r["endpoints"] == "P"*5 and r["ties"] == "PP"
    oriented = not r["broken"]
    held_out = r["train0"] == r["train1"] == "pass"
    conflict = [s for s in EXTERNAL if r["tree_" + s] == "conflict"]
    contrary = []
    supporting = []
    for s, columns in EXTERNAL.items():
        votes = {r[k] for k in columns}
        if votes == {"ab"}:
            supporting.append(s)
        if votes in ({"ac"}, {"bc"}):
            contrary.append(s)
    return (fixed, neighbourhood, oriented, held_out, not contrary, not conflict), conflict, contrary, supporting


def heldout(source):
    meta = json.loads((source/"inputs.json").read_text())["heldout"]
    paired = list(rows(source/"heldout.tsv"))
    ensure(len(paired) == len({r["locus"] for r in paired}) == 353, "wrong locus panel")
    results = {}
    for fold in ("0","1","all"):
        subset = [r for r in paired if fold=="all" or r["training_fold"] == fold]
        total, a, b = (sum(int(r[key]) for r in subset) for key in ("total","g10","g11"))
        values = [Fraction(int(r["g11"])-int(r["g10"]), int(r["total"])) for r in subset]
        if fold != "all":
            v = meta[int(fold)]
            ensure((total,b,len(values)) == (v["denominator"],v["heldout"],v["test"]),
                   "held-out score or denominator mismatch")
        results[fold] = dict(loci=len(values), total=total, g10=a, g11=b, delta=b-a,
                             increased=sum(q>0 for q in values), unchanged=values.count(0),
                             pooled=float(Fraction(b-a,total)), equal=float(sum(values)/len(values)))
    return results


def compare(source, out):
    g = ROOT/"study/g23"
    raw = list(rows(g/"inputs/scaffold.tsv.gz"))
    register = {r["sample"]: r["id"] for r in raw if r["sample"]}
    tree = Index(dict(id=r["node"], parent=r["parent"], sample=r["sample"]) for r in rows(source/"tree.tsv.gz"))
    ensure(set(tree.tips) == set(register) and len(register) == 20475, "membership register mismatch")
    baseline = {r["id"]: r for r in rows(g/"results/decisions.tsv.gz")}
    prior = {r["id"]: r for r in rows(g/"controls.tsv")}
    treatment = {k:{i for i,r in baseline.items() if r[k]=="1"} for k in ("working","replicated","challenged")}
    treatment["crossed31"] = treatment["challenged"] & set(prior)
    treatment["halves20"] = {i for i in treatment["crossed31"] if prior[i]["halves"] == "supports"}
    treatment["published322"] = set(prior)
    treatment["high94"] = {i for i,r in prior.items() if int(r["prior_genetic"])}
    treatment["all"] = baseline.keys()
    levels = {"candidate":set(), **{k:set() for k in STAGES}}
    details = []
    root_failures = Counter()
    isolated = Counter()
    pos = [k for k in tree.pre if k != tree.root and tree.children[k]]
    for node, r in zip(pos, rows(source/"measurements.tsv.gz"), strict=True):
        ensure(node == r["node"], "measurement order")
        group = list(tree.descendants(node))
        uid = "tbc" + signature(register[s] for s in group)
        mask = sum(1 << (int(s[4:])-1) for s in group)
        ensure(len(group) == int(r["samples"]) and uid == r["id"] and uid not in levels["candidate"]
               and sha256(mask.to_bytes(2560,"little")).hexdigest() == r["split"], "clade not verified")
        levels["candidate"].add(uid)
        checks, crossings, counter, supports = assess(r)
        if r["broken"]:
            root_failures["missing_in_tie" if "@absent" in r["broken"] else "root_sensitive"] += 1
        flags = {}
        survive = True
        for stage, passed in zip(STAGES, checks, strict=True):
            isolated[stage] += int(passed)
            survive = survive and passed
            flags[stage] = int(survive)
            if survive:
                levels[stage].add(uid)
        details.append(dict(node=node,id=uid,previous=baseline.get(uid,{}).get("node",""),
                            samples=len(group),**flags,tree_conflict=",".join(crossings),
                            opposite=",".join(counter),corroborating=",".join(supports)))
    ensure(len(levels["candidate"]) == 20473, "incomplete screen")
    details_by_id = {r["id"]:r for r in details}
    results = []
    for uid, r in prior.items():
        new = details_by_id.get(uid,{})
        results.append(dict(previous=r["node"],id=uid,prior_genetic=r["prior_genetic"],g23=r["main"],
                            g23_halves=r["halves"],node=new.get("node",""),
                            **{k:int(uid in v) for k,v in levels.items()},
                            opposite=new.get("opposite",""),corroborating=new.get("corroborating","")))
    summary = dict(non_root=len(pos), direction=dict(root_failures), heldout=heldout(source),
                   single_conditions=dict(isolated),
                   cumulative={k:len(v) for k,v in levels.items()}, overlap={
                     q:{"original":len(r), **{k:len(r&v) for k,v in levels.items()}} for q,r in treatment.items()})
    products = {"comparison.tsv":tsv(results), "summary.json":dump(summary), "decisions.tsv.gz":tsv(details)}
    for key in ("locus_review","original_rule"):
        keep = {r["node"] for r in details if r[key]}
        products[key+".nwk"] = tree.newick(keep=keep,tip_labels=register)
    for name, contents in products.items():
        path = (out or source)/name
        if out:
            raw = contents.encode()
            if path.suffix == ".gz":
                raw = gzip.compress(raw, compresslevel=7, mtime=0)
                raw = raw[:9] + b"\xff" + raw[10:]
            with path.open("xb") as f:
                f.write(raw)
        else:
            raw = path.read_bytes()
            if path.suffix == ".gz":
                raw = gzip.decompress(raw)
            ensure(raw.decode() == contents, f"changed {name}")
    return summary


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source",type=Path,default=ROOT/"study/g11")
    p.add_argument("--output",type=Path,help="write new results, otherwise verify")
    a = p.parse_args()
    s = compare(a.source, a.output)
    print(s["cumulative"])
    print("G23 × 31", s["overlap"]["crossed31"])
