"""Recheck the conflicting Restionaceae triplet, including all five focal run labels."""
import argparse
from collections import defaultdict
from itertools import combinations
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from tibo.systematics import DATA,GEN,rows,ensure
from tibo.systematics.tree import Index
from tibo.systematics.interrogate import observation

FIVE=("k4-s03019","k4-s03034","k4-s03036","k4-s03037","k4-s03035")
FOUR=("s26449","s07045","s28199","s20137")
ARCHIVE=DATA/"registry/restio.tsv"


def audit(raw=None):
    if raw:
        lines=ARCHIVE.read_text().splitlines()
        for line in lines[1:]:
            accession=line.split("\t")[0]
            ensure((raw/(accession+".tsv")).read_text().splitlines()==[lines[0],line],"archive field drift")
    samples={r["sample"]:r for r in rows(DATA/"kew4/kew4_samples.tsv.gz")}
    peers={r["sample"]:r for r in rows(GEN/"nuclear_samples.tsv.gz")}
    catalog={r["run_accession"]:r for r in rows(ARCHIVE)}
    ensure(len(catalog)==5,"bad focal register")
    for i,s in enumerate(FIVE):
        k=samples[s]
        ena=catalog[k["accession"]]
        ensure(ena["scientific_name"]==k["scientific_name"],"registrations differ")
        if i<len(FOUR):
            z=peers[FOUR[i]]
            ensure(z["accession"]==k["accession"] and z["scientific_name"]==k["scientific_name"],"mismatched peers")
        else:
            ensure(not any(r["accession"]==k["accession"] for r in peers.values()),"missing Z24 match")
        print(s,k["scientific_name"],k["accession"],ena["sample_accession"],FOUR[i] if i<4 else "Kew only")
    kew=Index(rows(DATA/"kew4/kew4.tsv.gz"))
    z=Index(rows(GEN/"nuclear.tsv.gz"))
    raw=kew.records["k4-n06070"]
    ensure(set(kew.descendants("k4-n06070"))==set(FIVE[1:]) and float(raw["q1"])==0.989063,"Kew contrast")
    ensure(set(z.descendants("z24-8153b365ae4e192e"))==set(FOUR)-{FOUR[1]},"Z24 contrast")
    registry={r["sample"]:r["id"] for r in rows(DATA/"reference/registry4.tsv.gz")}
    sets={}
    for kind in ("registry","synthesis","balanced"):
        tree=Index(rows(DATA/kind/"hierarchy.tsv.gz"))
        sets[kind]=tree
    for subset in combinations(range(4),3):
        a=[FIVE[i] for i in subset]
        b=[FOUR[i] for i in subset]
        coord=[registry[x] for x in a]
        calls=[observation(kew,a)["state"],observation(z,b)["state"]]+[
            observation(t,coord)["state"] for t in sets.values()]
        print("".join("FAGM"[i] for i in subset),*calls)
        if subset==(0,1,2):
            ensure(calls==["bc|a","ac|b","fan","ac|b","fan"],"unexpected focal comparison")
    return True


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--reports",type=Path,help="optional directory of the five archived public file reports")
    audit(p.parse_args().reports)
