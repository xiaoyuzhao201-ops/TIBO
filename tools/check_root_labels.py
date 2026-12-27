"""Offline edge audit. Only standard-library reads, no production parser or tree code."""
import csv
from collections import Counter
from fractions import Fraction
import gzip
from hashlib import sha256
import json
from math import fsum, prod
from pathlib import Path
import re

csv.field_size_limit(1_000_000)
HOME = Path(__file__).resolve().parents[1]
DATA = HOME / "data"
LOCI = DATA / "loci"


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def table(path):
    with (gzip.open if path.suffix == ".gz" else open)(path, "rt", newline="") as f:
        yield from csv.DictReader(f, delimiter="\t")


def read_tree(path, checksum):
    """Recursive descent on the actual Kew grammar, including quoted semicolons."""
    raw = path.read_bytes()
    require(sha256(raw).hexdigest() == checksum, path.name)
    text = raw.decode().strip()
    pos = 0
    token = re.compile(r"'[^']*'|[^'(),;:]+")
    nodes = []

    def read():
        nonlocal pos
        i = len(nodes)
        nodes.append(None)
        children = []
        if text[pos] == "(":
            while True:
                pos += 1
                children.append(read())
                if text[pos] != ",":
                    break
            require(text[pos] == ")" and len(children) == 2, "nonbinary species tree")
            pos += 1
        m = token.match(text, pos)
        value = ""
        if m:
            value = m[0]
            pos = m.end()
        require(value or children, "missing terminal label")
        nodes[i] = (value, tuple(children))
        return i

    require(read() == 0 and text[pos:] == ";", "trailing text")
    return nodes


def fields(label):
    if not label:
        return {}
    require(label.startswith("'[") and label.endswith("]'"), label)
    pairs = [x.split("=") for x in label[2:-2].split(";")]
    require(len(dict(pairs)) == len(pairs), "repeated annotation")
    return dict(pairs)


def original():
    checksums = {Path(r["url"]).name:r["sha256"] for r in
                 json.loads((DATA/"kew4/manifest.json").read_text())["source_files"]}
    trees = []
    for kind in ("all_support_values.", "", "wastral."):
        name = "treeoflife." + kind + "4.0.tree"
        trees.append(read_tree(HOME/".work/pristine/kew"/name, checksums[name]))
    t, iv, w = trees
    require(len(t) == len(iv) == len(w) == 40969, "tree size")
    for a,b,c in zip(t,iv,w):
        require(a[1] == b[1] == c[1] and (a[1] or a[0] == b[0] == c[0]), "order mismatch")
    require(all(not a[0][0] for a in trees), "outer root")
    g, start = t[0][1]
    outside = {r["label"]:int(r["tip"]) for r in table(LOCI/"outgroups.tsv")}
    samples = list(table(DATA/"kew4/kew4_samples.tsv.gz"))
    require([a[0] for a in t[start:] if not a[1]] == [r["label"] for r in samples], "sample order")
    require(set(a[0] for a in t[g:start] if not a[1]) == outside.keys(), "outgroups")
    leaves = [x[0] for x in t if not x[1]]
    require(len(set(leaves)) == len(leaves) == 20485, "nonunique leaf")
    parent, children, values = {}, {}, {}
    def key(i):
        return f"k4-n{i-start+1:05}"
    parent[key(start)] = ""
    rows = list(table(DATA/"kew4/kew4.tsv.gz"))
    require(len(rows) == len(t)-start, "Kew table length")
    n = 0
    for i, row in enumerate(rows, start):
        k = key(i)
        label, ch = t[i]
        children[k] = [key(j) for j in ch]
        for c in children[k]:
            parent[c] = k
        if not ch:
            n += 1
            require(samples[n-1]["sample"] == f"k4-s{n:05}", "sample numbering")
        parsed = fields(label) if ch else {}
        values[k] = parsed
        original_columns = {f:v for f,v in row.items() if f not in
            ("id","parent","sample","scope","support_flag","astral_iv","wastral") and v}
        require(original_columns == parsed, "detailed label "+k)
        weighted = w[i][0] if ch else ""
        require((row["id"],row["parent"],row["sample"],row["astral_iv"],row["wastral"]) ==
                (k,parent[k],"" if ch else samples[n-1]["sample"],iv[i][0] if ch else "",
                 "" if weighted == "-nan" else weighted), "identity or simple labels "+k)
        require((weighted == "-nan") == (row["support_flag"] == "wastral_nan"), "NaN flag")
    first, second = t[g][1]
    split = [{outside[a] for a,ch in part if not ch} for part in (t[first:second],t[second:start])]
    require(t[start][1][0] == start+1 and not t[start+1][1], "single first angiosperm")
    outers = [(split[0],split[1],{1},fields(t[g][0]))]
    tips = {}
    for i in reversed(range(g,start)):
        label, kids = t[i]
        tips[i] = set().union(*(tips[c] for c in kids)) if kids else {outside[label]}
        for j in kids:
            if t[j][1]:
                left,right = t[j][1]
                other, = (c for c in kids if c != j)
                outers.append((tips[left],tips[right],tips[other],fields(t[j][0])))
    return parent,children,values,outers,samples[0]["label"]


def components(s, wanted):
    """For each of <=11 special tips keep intervals of its ancestors and itself."""
    paths = {}
    stack = []
    total = 0
    for c in re.findall(r"[()]|[0-9]+", s):
        if c == "(":
            stack.append([total, None])
        elif c == ")":
            stack.pop()[1] = total
        else:
            x = int(c)
            if x in wanted:
                require(x not in paths, "duplicate special tip")
                paths[x] = stack + [[total,total+1]]
            total += 1
    require(not stack and s.endswith(";"), "locus encoding")
    return paths, total


def median_sides(paths, tips, total):
    # The median of three leaves is the deepest of their three pairwise LCAs.
    p = [paths[t] for t in tips]
    def common(a,b):
        return next(i for i,(x,y) in enumerate(zip(a,b)) if x is not y)
    depth = max(common(p[i],p[i-1]) for i in range(3))-1
    median = next(a[depth] for i,a in enumerate(p) if common(a,p[i-1]) == depth+1)
    sides = []
    for path in p:
        if len(path)>depth and path[depth] is median:
            lo,hi = path[depth+1]
            sides.append((lo,hi,False))
        else:
            lo,hi = median
            sides.append((lo,hi,True))
    def size(lo,hi,complement):
        return (total-hi+lo if complement else hi-lo) - sum(
            (lo <= a[-1][0] < hi) != complement for a in paths.values())
    ans = [size(*x) for x in sides]
    require(min(ans)>=0 and sum(ans) == total-len(paths), "median partition")
    return ans


def check_outer(outers):
    # A and B are the two outgroup parts, C is Amborella, D all other flowering tips.
    contributions = [[] for _ in outers]
    wanted = set.union(*outers[0][:3])
    first = None
    loci = []
    for row in table(LOCI/"topologies.tsv.gz"):
        loci.append(row["locus"])
        s = row["tree"]
        if not first:
            first = (row["locus"],int(re.search(r"\d+",s)[0]))
        paths,n = components(s,wanted)
        for (a,b,c,_),bucket in zip(outers,contributions):
            p = {k:paths[k] for k in (a|b|c) & paths.keys()}
            denom = prod(len(g & p.keys()) for g in (a,b,c)) * (n-len(p))
            if not denom:
                continue
            counts = [0,0,0]
            for x in a & p.keys():
                for y in b & p.keys():
                    for z in c & p.keys():
                        ad,bd,cd = median_sides(p,(x,y,z),n)
                        counts[0] += cd
                        counts[1] += bd
                        counts[2] += ad
            require(sum(counts) == denom, "root quartet count")
            bucket.append([v/denom for v in counts])
    require(loci == (LOCI/"genes.txt").read_text().splitlines() and len(loci)==353, "locus order")
    results = []
    for bucket,(_,_,_,label) in zip(contributions,outers):
        scores = [fsum(z) for z in zip(*bucket)]
        means = [v/len(bucket) for v in scores]
        for prefix,values in (("q",means),("f",scores)):
            require(rounded([values[0],*sorted(values[1:])])==published(label,prefix),
                    f"outgroup difference {prefix} {label} vs {values}")
        results.append(dict(decisive=len(bucket), f=scores, q=means))
    return dict(first=first,root_split=results[0],outgroup_descendants=results[1:])


def published(attributes, prefix):
    x,y,z = [float(attributes[prefix+i]) for i in "123"]
    return [x,*sorted([y,z])]


def scored(row, prefix):
    x,y,z = [float(row[prefix+"_"+i]) for i in ("ab","ac","bc")]
    return [x,*sorted([y,z])]


def rounded(values):
    return [float(format(v,".6g")) for v in values]


def exact_audit(selected, evidence):
    checked = {}
    for r in table(LOCI/"quartets.tsv.gz"):
        k = r["node"]
        if k not in selected:
            continue
        scores = [Fraction(0)]*3
        active = 0
        entries = r["ordered_counts"].split(";")
        require(len(entries)==353 and k not in checked,k)
        for line in entries:
            v = list(map(int,line.split(",")))
            total = prod(v[:4])
            require(len(v)==7 and min(v)>=0 and sum(v[4:])==total,k)
            if total:
                active += 1
                for j in range(3):
                    scores[j] += Fraction(v[j+4],total)
        scores[1:] = sorted(scores[1:])
        require(active==int(evidence[k]["decisive"]),k)
        means = [v/active for v in scores]
        for prefix, actual in (("f",scores),("q",means)):
            require(max(abs(float(x)-y) for x,y in zip(actual,scored(evidence[k],prefix)))<2e-12,k)
        checked[k] = {"q":means,"f":scores}
    require(checked.keys()==selected,"incomplete quartet records")
    return checked


def main():
    parent,children,values,outers,c_tip = original()
    external = outers[0][3]
    records = list(table(LOCI/"evidence.tsv.gz"))
    evidence = {r["node"]:r for r in records}
    require(len(evidence)==len(records),"duplicate summary")
    require(set(evidence)=={k for k in parent if parent[k] and children[k]},"branch scope")
    missing = [k for k in evidence if not values[k].get("q1")]
    last, = missing
    path = []
    current = last
    while parent[current]:
        path.append(current)
        current = parent[current]
    path.reverse()
    different = {k for k,r in evidence.items() if k in missing or
                 abs(scored(r,"q")[0]-float(values[k]["q1"]))>5.001e-7}
    require(different==set(path),"anomalies are not exactly the path")
    outer = check_outer(outers)
    report = dict(raw_trees=3,ordered_species_nodes=40969,angiosperm_nodes=len(parent),
                  angiosperm_edges=len(evidence),tip_c=c_tip,outer=outer,
                  outside_label=external,inside_label=values[current],end_label=values[last],
                  path=[],strict_majority_changes=[],nonzero_rounding=[])
    signatures = Counter(tuple(published(r,"q")+published(r,"f")) for r in values.values() if "q1" in r)
    deviations = {"q":set(),"f":set()}
    for k,r in evidence.items():
        source = parent[k] if k in different else k
        label = values[source]
        for prefix in deviations:
            if rounded(scored(r,prefix)) != published(label,prefix):
                deviations[prefix].add(k)
        if k in different:
            require(signatures[tuple(published(label,"q")+published(label,"f"))]==1,k)
            q = float(values[k]["q1"]) if "q1" in values[k] else None
            if q is not None and (q>0.5)!=(float(r["q_ab"])>0.5):
                report["strict_majority_changes"].append(k)
    require(not different & (deviations["q"]|deviations["f"]),"path mismatch")
    for k in path:
        a = parent[k]
        orders = [order for order in (("ab","ac","bc"),("ab","bc","ac"))
                  if all(rounded([float(evidence[k][m+"_"+v]) for v in order]) ==
                         [float(values[a][m+j]) for j in "123"] for m in ("q","f"))]
        require(len(orders)==1,k)
        report["path"].append(dict(target=k,observed=values[k].get("q1"),source=a,
                published_order=orders[0],
                q1=values[a]["q1"],decisive=evidence[k]["decisive"],q_ab=evidence[k]["q_ab"]))
    selected = different|deviations["q"]|deviations["f"]
    exact = exact_audit(selected,evidence)
    for metric,keys in deviations.items():
        zs, residuals = set(), []
        for k in sorted(keys):
            original_values = published(values[k],metric)
            for i,(u,v) in enumerate(zip(exact[k][metric],original_values)):
                if rounded([float(u)])[0]==v:
                    continue
                if not u:
                    zs.add(k)
                    residuals.append(v)
                else:
                    report["nonzero_rounding"].append(dict(node=k,metric=metric,main=i==0,
                        exact=str(u) if u.denominator<100000000 else float(u),published=v))
        report[metric+"_rounding"] = dict(edges=len(keys),zero_edges=len(zs),
            residual_cells=len(residuals),negative=sum(u<0 for u in residuals),
            max_abs=max(map(abs,residuals)))
    report["rational_checks"] = len(exact)
    report["joint_deviations"] = len(deviations["q"] & deviations["f"])
    print(json.dumps(report,indent=2))


if __name__=="__main__":
    main()
