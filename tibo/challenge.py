"""G23 – public, name-blind adjudication of competing sampled groups.

The ledger treats a published conflict as a question, never as a vote.
All selected hierarchies contract a common candidate tree; selection cannot
invent an edge or move an unsampled species onto a supported branch.
"""
import argparse
from collections import Counter, defaultdict
from fractions import Fraction
import gzip
from hashlib import sha256
import json
from math import fsum, prod
from pathlib import Path
import struct

from . import ROOT
from .systematics import check_file, dump, ensure, rows, tsv
from .systematics.compare import signature
from .systematics.extent import _write
from .systematics.tree import Index

ROOT23 = ROOT / "study/g23"
VERSION = "g20261227.23"
PAIRS = ("xz", "xy", "yz")
CELL = struct.Struct("<4H4Q")
VIEWS = ("working", "replicated", "challenged")
MAIN = {"same_unit", "literal_runs"}
PEERS = ("nuclear", "chen", "onekp")
PROFILES = ("main", "raw_mask", "raw")


def ratio(x):
    return "" if x is None else format(x, ".15g")


def decision(sums, maxima, cells):
    """Strict majority after each leave-one-locus-out, exact near ties."""
    n = len(cells)
    if not n:
        return "missing"
    if n == 1:
        return "single"
    for i, code in enumerate(PAIRS):
        margin = sums[i] - maxima[i] - (n-1)/2
        if abs(margin) < 1e-10:
            terms = [Fraction(r[4+i], prod(r[:4])) for r in cells]
            if 2*(sum(terms)-max(terms)) > n-1:
                return code
        elif margin > 0:
            return code
    return "mixed"


def measures(cells):
    """Each eligible locus has weight one, with unresolved observations in its denominator."""
    useful = [r for r in cells if prod(r[:4])]
    n = len(useful)
    rates = [tuple(v/prod(r[:4]) for v in r[4:]) for r in useful]
    sums = [fsum(col) for col in zip(*rates)] if n else [0.0]*4
    maxima = [max(col) for col in zip(*rates)] if n else [0.0]*4
    return n, decision(sums,maxima,useful), sums, maxima


def summarize(cells):
    ensure(all(sum(r[4:]) == prod(r[:4]) for r in cells), "quartet counts do not sum to opportunities")
    n, vote, sums, maxima = measures(cells)
    record = dict(loci=len(cells), usable=n, vote=vote)
    for i, code in enumerate((*PAIRS,"unresolved")):
        record[code] = ratio(sums[i]/n if n else None)
        record["count_"+code] = sum(r[4+i] for r in cells)
        if i < 3:
            record["min_"+code] = ratio((sums[i]-maxima[i])/(n-1) if n > 1 else None)
    for i in (0,1):
        part = measures(cells[i::2])
        record["half"+str(i)] = part[1]
        record["n"+str(i)] = part[0]
    return record


def read_transcript(path, trial):
    name = trial["file"]
    ensure(Path(name).name == name and name.endswith(".bin.gz"), "bad transcript path")
    with gzip.open(path / name, "rb") as src:
        buf = src.read()
    ensure(sha256(buf).hexdigest() == trial["sha256"] and len(buf) == trial["bytes"],
           "transcript checksum mismatch")
    return buf


def iter_trials(inputs, directory):
    info = json.loads((directory/"trials.json").read_text())
    ensure(info["inputs"] == check_file(inputs/"manifest.json"), "different input ledger")
    tests = defaultdict(list)
    for r in rows(inputs/"comparisons.tsv.gz"):
        tests[r["peer"],r["policy"]].append(r["test"])
    seen = set()
    for trial in info["trials"]:
        peer, policy, profile, side = (trial[k] for k in ("peer","policy","profile","side"))
        key = peer, policy, profile, side
        ensure(key not in seen and profile in PROFILES and side in ("left","right","pair"),
               "unrecognized or repeated trial")
        seen.add(key)
        ensure(trial["tests"] == tests[peer,policy] and trial["tests"], "test index mismatch")
        sides = ["left","right"] if side == "pair" else [side]
        width = len(sides) * len(trial["tests"]) * CELL.size
        data = read_transcript(directory,trial)
        ensure(len(data) == width*len(trial["loci"]) and len(set(trial["loci"])) == len(trial["loci"]),
               "missing or repeated locus")
        for i, ident in enumerate(trial["tests"]):
            start = i * len(sides) * CELL.size
            for off, which in enumerate(sides):
                cells = [CELL.unpack_from(data,j) for j in range(start+off*CELL.size,len(data),width)]
                if side == "pair":
                    if which == "left":
                        sizes = [v[:4] for v in cells]
                    else:
                        ensure(sizes == [v[:4] for v in cells], "unpaired observations")
                yield dict(test=ident,profile=profile,side=which,**summarize(cells))


def outcome(a, b):
    if a in ("xy","yz") or b in ("xy","yz"):
        return "counter"
    if a == b == "xz":
        return "supports"
    if a in ("missing","single") or b in ("missing","single"):
        return "insufficient"
    return "unresolved"


def index_evidence(evidence):
    lookup = {}
    for r in evidence:
        key = (r["test"], r["profile"], r["side"])
        ensure(key not in lookup, "duplicate vote")
        ensure(r["side"] in ("left","right") and r["profile"] in PROFILES, "unknown scope")
        n = int(r["usable"])
        ensure(0 <= n <= int(r["loci"]) and n == int(r["n0"])+int(r["n1"]), "locus total")
        if n:
            parts = [float(r[s]) for s in (*PAIRS,"unresolved")]
            ensure(all(0 <= q <= 1 for q in parts) and abs(sum(parts)-1) < 1e-11, "invalid fractions")
        else:
            ensure(all(r[s] == "" for s in (*PAIRS,"unresolved")), "invented zero")
        if n < 2:
            ensure(r["vote"] == ("single" if n else "missing"), "unsupported direction")
        else:
            ensure(r["vote"] in (*PAIRS, "mixed"), "unknown vote")
            for code in PAIRS:
                minimum = float(r["min_"+code])
                # A rounded tie can only be resolved from the full transcript.
                ensure(0 <= minimum <= 1 and
                       (abs(minimum-.5)<1e-12 or (minimum > .5) == (r["vote"]==code)), "bad majority")
        lookup[key] = r
    return lookup


def assess(inputs, evidence):
    lookup = index_evidence(evidence)
    for r in rows(inputs/"comparisons.tsv.gz"):
        peer, policy, kind = r["peer"],r["policy"],r["kind"]
        ensure(peer in PEERS and policy in MAIN | {"overlap"} and kind in ("all","three"),
               "unrecognized comparison")
        for profile in PROFILES if peer == "nuclear" else ("main",):
            a,b = [lookup.pop((r["test"],profile,s)) for s in ("left","right")]
            ensure(peer != "nuclear" or (a["usable"],a["n0"],a["n1"]) == (b["usable"],b["n0"],b["n1"]),
                   "unpaired locus totals")
            main = kind == "all" and policy in MAIN and profile == "main"
            result = outcome(a["vote"],b["vote"])
            halves = [outcome(a["half"+i],b["half"+i]) for i in ("0","1")]
            yield dict(**r,profile=profile,primary=int(main),a=a["vote"],b=b["vote"],
                       a_loci=a["usable"],b_loci=b["usable"],verdict=result,
                       first=halves[0],second=halves[1])
    ensure(not lookup, "unexpected evidence row")


def adjudicate(r, tests):
    """Publication status is never a negative weight. Direct contrary votes are."""
    relevant = [c for c in tests if int(c["primary"])]
    status = Counter(c["verdict"] for c in relevant)
    old_crossing = any(r["tree_"+s]=="conflict" for s in PEERS)
    ensure(r["no_contrary"] == str(int(r["local"]=="1" and not r["opposing"])),
           "inconsistent prior genetic verdict")
    ensure(r["published"] == str(int(r["local"]=="1" and not old_crossing)),
           "inconsistent prior published verdict")
    ensure(r["genetic"] == str(int(r["no_contrary"]=="1" and bool(r["confirming"]))),
           "inconsistent prior replication")
    working = r["no_contrary"]=="1" and not status["counter"]
    replicated = working and r["genetic"]=="1"
    positive = status["supports"] == len(relevant) and (bool(relevant) or not old_crossing)
    challenged = replicated and positive
    reason = ("local_gate" if not int(r["local"]) else "original_counter" if r["opposing"] else
              "quartet_counter" if status["counter"] else
              "all_supported" if relevant and positive else
              "open_challenge" if relevant or old_crossing else "no_challenge")
    return dict(node=r["node"], id=r["id"], working=int(working),replicated=int(replicated),
                challenged=int(challenged), crossed=int(old_crossing), reason=reason,
                comparisons=len(relevant), support=status["supports"],counter=status["counter"],
                unresolved=status["unresolved"],insufficient=status["insufficient"],
                stable_support=sum(c["verdict"]==c["first"]==c["second"]=="supports" for c in relevant),
                stable_counter=sum(c["verdict"]==c["first"]==c["second"]=="counter" for c in relevant))


def build_tree(scaffold, selected):
    active = selected | set(scaffold.leaf.values()) | {scaffold.root}
    labels = {k:r["label"] for k,r in scaffold.records.items()}
    tree = Index(dict(id=labels[r["id"]],parent=labels.get(r["parent"],""),
                      sample=labels[r["id"]] if r["sample"] else "", source=r["id"])
                 for r in scaffold.contraction(active))
    ensure(len(tree.tips)==20475 and len(tree.records)==20476+len(selected), "wrong G23 hierarchy size")
    for key in tree.pre:
        if tree.children[key]:
            ensure(key == "tbc"+signature(tree.descendants(key)), "member identity changed")
    return tree


def tables(inputs,evidence):
    tests = list(assess(inputs,evidence))
    groups = defaultdict(list)
    for c in tests:
        groups[c["node"]].append(c)
    decisions = [adjudicate(r,groups.pop(r["node"],[])) for r in rows(inputs/"candidates.tsv.gz")]
    tree = Index(dict(id=r["node"],parent=r["parent"],sample=r["sample"],label=r["id"])
                 for r in rows(inputs/"scaffold.tsv.gz"))
    ensure(not groups and len(decisions) == 20473 and
           {r["node"] for r in decisions} == set(tree.pre)-set(tree.leaf.values())-{tree.root},
           "candidate roster mismatch")
    ensure(all(tree.records[r["node"]]["label"] == r["id"] for r in decisions), "branch ID mismatch")
    views = {name:build_tree(tree,{r["node"] for r in decisions if r[name]}) for name in VIEWS}
    return decisions, tests, views


def stats(decisions, tests, trees):
    selected = [c for c in tests if int(c["primary"])]
    local = [r for r in decisions if r["reason"] != "local_gate"]
    return dict(version=VERSION, terminals=len(trees["working"].tips),
                comparisons=len(selected), candidates_with_comparisons=sum(r["comparisons"]>0 for r in local),
                local=len(local), reasons=dict(Counter(r["reason"] for r in local)),
                primary=dict(Counter(c["verdict"] for c in selected)),
                treatments={view:dict(nonroot=len(t.records)-len(t.tips)-1,
                       published_conflicts=sum(r[view] and r["crossed"] for r in decisions),
                       root_fan=len(t.children[t.root]),largest_fan=max(map(len,t.children.values())))
                            for view,t in trees.items()})


def products(inputs,evidence):
    decisions,tests,trees = tables(inputs,evidence)
    yield "decisions.tsv.gz", tsv(decisions)
    yield "comparisons.tsv.gz", tsv(tests)
    for view,t in trees.items():
        yield view+".tsv.gz", tsv(t.records[k] for k in t.pre)
        yield view+".nwk", t.newick()
    yield "summary.json", dump(stats(decisions,tests,trees))


def check_manifest(folder):
    spec = json.loads((folder/"manifest.json").read_text())
    ensure({x.name for x in folder.iterdir() if x.is_file() and not x.name.startswith(".")}
           == set(spec)|{"manifest.json"}, "unexpected inventory")
    for name,r in spec.items():
        ensure(name==Path(name).name and check_file(folder/name)==r["sha256"], "digest mismatch "+name)
        if name.endswith(".tsv.gz"):
            ensure(sum(1 for _ in rows(folder / name))==r["count"],"row count mismatch")


def make(inputs, transcript, output):
    check_manifest(inputs)
    output.mkdir(parents=True, exist_ok=False)
    _write(output / "evidence.tsv.gz", tsv(iter_trials(inputs,transcript)))
    for name, content in products(inputs, rows(output/"evidence.tsv.gz")):
        if name.endswith(".gz"):
            _write(output/name,content)
        else:
            (output/name).write_text(content,encoding="utf-8")
    manifest = {}
    for f in sorted(output.iterdir()):
        record = dict(sha256=check_file(f))
        if f.name.endswith(".tsv.gz"):
            record["count"] = sum(1 for _ in rows(f))
        manifest[f.name] = record
    (output/"manifest.json").write_text(dump(manifest),encoding="utf-8")


def verify(inputs, results, transcript=None):
    check_manifest(inputs)
    check_manifest(results)
    if transcript:
        with gzip.open(results/"evidence.tsv.gz","rt") as f:
            ensure(f.read() == tsv(iter_trials(inputs,transcript)), "recalculated vote mismatch")
    for name,content in products(inputs,rows(results/"evidence.tsv.gz")):
        if name.endswith(".gz"):
            with gzip.open(results/name,"rt") as f:
                ensure(f.read()==content,"different projection "+name)
        else:
            ensure((results/name).read_text()==content,"different projection "+name)


def find(results, target, inputs=None):
    candidates = list(rows((inputs or results.parent/"inputs")/"candidates.tsv.gz"))
    decisions = list(rows(results/"decisions.tsv.gz"))
    hit = [(r,d) for r,d in zip(candidates,decisions,strict=True) if target in (r["id"], r["node"])]
    ensure(len(hit)==1,"provide one G10 node ID or a TIBO branch ID")
    r,d = hit[0]
    comparisons = [c for c in rows(results/"comparisons.tsv.gz") if c["node"]==r["node"]]
    ids = {k["test"] for k in comparisons}
    evidence = [e for e in rows(results/"evidence.tsv.gz") if e["test"] in ids]
    return dict(version=VERSION, candidate=r,decision=d,comparisons=comparisons,evidence=evidence)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--inputs",type=Path,default=ROOT23/"inputs")
    p.add_argument("--results",type=Path,default=ROOT23/"results")
    p.add_argument("--cells",type=Path,help="recompute every vote from a G23 transcript directory")
    p.add_argument("--output",type=Path,help="write a new result from --cells; must not yet exist")
    p.add_argument("--verify",action="store_true")
    p.add_argument("target",nargs="?",help="G10 source branch or TIBO clade ID")
    args = p.parse_args()
    if args.output:
        if not args.cells or args.verify or args.target:
            p.error("a fresh --output requires --cells and is separate from querying and verification")
        make(args.inputs,args.cells,args.output)
        args.results = args.output
    elif args.verify or args.cells:
        verify(args.inputs,args.results,args.cells)
        print("verified", VERSION)
    if args.target:
        print(dump(find(args.results,args.target,args.inputs)),end="")
    else:
        print((args.results/"summary.json").read_text(),end="")


if __name__=="__main__":
    main()
