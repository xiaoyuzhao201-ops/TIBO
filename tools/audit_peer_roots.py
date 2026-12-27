"""Audit Z24 / OneKP differences by paired branching vertices, without enumerating triples."""
from collections import Counter, defaultdict
from math import comb, isclose
from pathlib import Path
import argparse
import csv
import gzip
import re

DATA = Path(__file__).resolve().parents[1] / "data"
GEN = DATA / "genetic"


def rows(path):
    with (gzip.open if path.suffix == ".gz" else open)(path, "rt", encoding="utf-8") as f:
        yield from csv.DictReader(f, delimiter="\t")


def require(ok, message):
    if not ok:
        raise ValueError(message)


def paired(z, o):
    # Only singleton non-reused ERS codes may bridge the two systems.
    registry = list(rows(DATA/"registry/ena.tsv"))
    aliases = {}
    for row in registry:
        for field in ("run_accession", "sample_accession", "secondary_sample_accession"):
            key = row[field]
            require(key and key not in aliases, "ambiguous ENA alias")
            aliases[key] = "sample:" + row["secondary_sample_accession"]
    codes = {k[4:]: r["accession"].split(",") for k, r in o.items() if re.fullmatch("1kp-[A-Z]{4}", k)}
    usage = Counter(s for values in codes.values() for s in values)
    right = {}
    for code, values in codes.items():
        if len(values) == 1 and usage[values[0]] == 1:
            token = aliases[values[0]]
        else:
            token = "onekp:" + code
        require(token not in right, "repeated key")
        right[token] = "1kp-" + code
    left = defaultdict(list)
    for k, row in z.items():
        acc = row["accession"]
        if row["source"].lower() == "onekp" and acc in codes:
            left[acc].append(k)
        elif acc in aliases and aliases[acc] in right:
            left[right[aliases[acc]][4:]].append(k)
        elif "_" in acc:
            require(not any(aliases.get(t) in right for t in acc.split("_")), "inspect composite run")
    token_for = {v: t for t, v in right.items()}
    return sorted((samples[0], "1kp-"+code, token_for["1kp-"+code])
                  for code, samples in left.items() if len(samples)==1)


def forks(data, tips, keep):
    # Push a collapsed vertex's children upward, including all surviving forks.
    root, = (v for v, r in data.items() if not r["parent"])
    kids = defaultdict(list)
    for v, r in data.items():
        kids[r["parent"]].append(v)
    order = [root]
    for v in order:
        order.extend(kids[v])
    require(len(order)==len(data), "missing vertices")
    out, masks = {}, {}
    for v in reversed(order):
        r = data[v]
        if r["sample"]:
            masks[v] = [tips[r["sample"]]] if r["sample"] in tips else []
            continue
        parts = [m for y in kids[v] for m in masks[y]]
        if v == root or keep(r):
            if len(parts)>1:
                out[v] = (sum(parts), tuple(parts))
            masks[v] = [sum(parts)] if parts else []
        else:
            masks[v] = parts
    require(masks[root]==[(1<<len(tips))-1], "missing terminal")
    return out


def tally(a, b):
    # In each pair of forks, rows and columns are immediate daughter clades.
    discord = Counter()
    same = 0
    for x, (X, xs) in a.items():
        for y, (Y, ys) in b.items():
            xy = X & Y
            size = xy.bit_count()
            if size < 3:
                continue
            for u in xs:
                row = u & xy
                m = row.bit_count()
                if m < 2 or m == size:
                    continue
                for v in ys:
                    cell = (row & v).bit_count()
                    if not cell:
                        continue
                    n = (v & xy).bit_count()
                    discord[x, y] += cell*(m-cell)*(n-cell)
                    same += comb(cell, 2)*(size-m-n+cell)
    return same, +discord


def explain(A, B, left, right, pairs, z, o, counts):
    ac = {m: k for k, (m, _) in A.items()}
    bc = {m: k for k, (m, _) in B.items()}
    root = (1<<len(pairs))-1
    outer = 0
    for _ in range(2):
        x, y = ac[root], bc[root]
        require(set(A[x][1])==set(B[y][1]), "root partition mismatch")
        root, small = sorted(A[x][1], key=int.bit_count, reverse=True)
        if not outer:
            outer = small
        print("shared basal split", x, y, root.bit_count(),
              [(a,b,z[a]["scientific_name"]) for i,(a,b,_) in enumerate(pairs) if (1<<i)&small])
    print("discordant fork pairs", len(counts))
    edges = set()
    for (x,y), count in counts.most_common(3):
        X, xs = A[x]
        Y, ys = B[y]
        require(X==Y and not X & outer, "not a shared enclosing clade with an external witness")
        blocks = [u&v for u in xs for v in ys if u&v]
        require(len(blocks)==3 and all(m in ac and m in bc for m in blocks), "not three shared clades")
        # A+B in Z24, A+C in OneKP. A fourth sample outside X witnesses an unrooted disagreement.
        common, = [m for m in blocks if m not in xs and m not in ys]
        only_z, = [m for m in blocks if m in ys]
        only_o, = [m for m in blocks if m in xs]
        p, q = ac[common | only_z], bc[common | only_o]
        require(left[p]["parent"]==x and right[q]["parent"]==y, "check collapsed edge chain")
        edges.add(p)
        sizes = [m.bit_count() for m in (common, only_z, only_o)]
        require(count==sizes[0]*sizes[1]*sizes[2], "fork decomposition")
        print("fork", x, y, count, sizes)
        print("  Z24", p, "q1", left[p]["q1"], "pp1", left[p]["pp1"],
              "OneKP", q, "LPP%", right[q]["lpp_percent"])
        for letter, m in zip("ABC", (common, only_z, only_o)):
            group = [(a,b) for i, (a,b,_) in enumerate(pairs) if m & (1<<i)]
            matched = [(a,b) for a,b in group if z[a]["scientific_name"]==o[b]["scientific_name"]]
            a,b = matched[0]
            print(" ", letter, ac[m], bc[m], len(group), "same spelling", len(matched),
                  "example", a, b, z[a]["scientific_name"])
            print("   ", dict(Counter(z[a]["order"] for a,b in group)))
            print("   ", dict(Counter(o[b]["very_classification"] for a,b in group)))


    return edges


def posterior_example(A, B, left, right, pairs, z, o, counts):
    print("paired LPP conflicts", counts.most_common())
    (x, y), _ = counts.most_common(1)[0]
    X, xs = A[x]
    Y, ys = B[y]
    for u in xs:
        for v in ys:
            cells = u & v, u & Y & ~v, v & X & ~u
            if not all(cells):
                continue
            p, = [k for k,(m,_) in A.items() if m==u]
            q, = [k for k,(m,_) in B.items() if m==v]
            print("  retained clades", p, left[p]["q1"], left[p]["pp1"], q, right[q]["lpp_percent"])
            for m in cells:
                example = next((a,b,z[a]["scientific_name"]) for i,(a,b,_) in enumerate(pairs)
                               if m & (1<<i) and z[a]["scientific_name"]==o[b]["scientific_name"])
                print(" ", m.bit_count(), example)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--index", type=Path, help="optional G5 peer-index.tsv to cross-check")
    args = parser.parse_args()
    z, o = [{r["sample"]:r for r in rows(GEN/(key+"_samples.tsv.gz"))}
            for key in ("nuclear", "onekp")]
    pairs = paired(z, o)
    require(len(pairs)==537 and len({v for _,v,_ in pairs})==537, "pairing drift")
    if args.index:
        expected = [(r["sample"],r["peer"],r["keys"]) for r in rows(args.index)
                    if r["left"]=="nuclear" and r["right"]=="onekp"]
        require(sorted(expected)==pairs, "G5 pairing disagreement")
    print("pairs", len(pairs), Counter((k.split(":")[0], "ERR" if z[u]["accession"].startswith("ERR")
                                        else "four-letter") for u, _, k in pairs))
    left, right = [{r["id"]:r for r in rows(GEN/(key+".tsv.gz"))} for key in ("nuclear","onekp")]
    for r in left.values():
        if not r["sample"]:
            require(isclose(sum(float(r[k]) for k in ("q1","q2","q3")), 1) and
                    isclose(float(r["q1"]),float(r["f1"])/float(r["EN"])) and
                    0<=float(r["pp1"])<=1, "Z24 scale")
    lpp = [float(r["lpp_percent"]) for r in right.values() if not r["sample"]]
    require(min(lpp)==13 and max(lpp)==100, "OneKP scale")
    a,b = [{r[k]:1<<i for i,r in enumerate(pairs)} for k in (0,1)]
    A = forks(left, a, lambda r: True)
    B = forks(right, b, lambda r: True)
    Z = forks(left, a, lambda r: float(r["q1"])>.5)
    P = forks(left, a, lambda r: float(r["pp1"])>=.95)
    O = forks(right, b, lambda r: float(r["lpp_percent"])>=95)
    same, counts = tally(A, B)
    require(same+counts.total()==comb(len(pairs),3), "binary resolution mismatch")
    edges = explain(A, B, left, right, pairs, z, o, counts)
    T = forks(left, a, lambda r: r["id"] not in edges)
    # Restrict an already matched set for diagnostic purposes only.
    literal = [(u,v,k) for u,v,k in pairs if z[u]["scientific_name"]==o[v]["scientific_name"]]
    la,lb = [{r[k]:1<<i for i,r in enumerate(literal)} for k in (0,1)]
    F, G = forks(left,la,lambda r: True), forks(right,lb,lambda r: True)
    print("scenario n same discordant unresolved")
    for label,x,y in (("full",A,B),("three_only",T,B),("q1",Z,B),("LPP",A,O),("q1+LPP",Z,O),
                      ("pp1",P,B),("pp1+LPP",P,O),("spelling",F,G)):
        n = max(m.bit_count() for m,_ in x.values())
        s,c = (same,counts) if label=="full" else tally(x,y)
        print(label, n, s, c.total(), comb(n,3)-s-c.total())
        if label == "pp1+LPP":
            posterior_example(x, y, left, right, pairs, z, o, c)


if __name__ == "__main__":
    main()
