"""Read only Chen et al. v9 tree members. No network, archive extraction or alignment reader.

With --archive - an outer tar.gz stream is traversed once. Only allowlisted tree
members are opened, and only after checking the path, size and regular-file type.
The alternative input is a directory already containing the original pure trees.
"""
import argparse
from collections import Counter
from gzip import GzipFile
from hashlib import sha256
from io import BytesIO
import json
from math import isfinite
from pathlib import Path
import re
import sys
import tarfile

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from tibo.systematics import DATA, rows, ensure, tsv
from tibo.systematics.tree import Index

BASE = "2_MO_alignment_trees/"
GENES = BASE + "MO_1005genes_trees/"
ASTRAL = BASE + "MO_1005genes_astral_speciestree"
CONCAT = BASE + "RAxML_bipartitions.MO_1005genes_concatinated.raxml.tre"
MEMBER = re.compile(re.escape(GENES) + r"cluster[0-9]+_[0-9]+\.raxml_bs\.tre")
ARCHIVE_SHA = "4b3701d8f4d0ec0d3faa220628e5372a9a1f219caa82de9c4ebf001cfeec925b"
TREES_SHA = "b2766402a55aaf4b46576ed9bc700d970d39223e62bbc12391aab54d50d0a38f"
OUT = {"acoramer", "atri291", "austscan", "nympcolor"}
NUMBER = re.compile(r"[-+]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[Ee][-+]?[0-9]+)?")
TIP = re.compile(r"[A-Za-z0-9_-]+")


def allowed(name):
    return name in (ASTRAL,CONCAT) or bool(MEMBER.fullmatch(name))


class Digest:
    def __init__(self, stream):
        self.stream = stream
        self.sha = sha256()

    def read(self, n):
        b = self.stream.read(n)
        self.sha.update(b)
        return b


def streamed(stream):
    src = Digest(stream)
    trees = {}
    with tarfile.open(fileobj=src, mode="r|gz", bufsize=65536) as archive:
        for item in archive:
            if not allowed(item.name):
                continue
            ensure(item.isfile() and 0 < item.size < 100000 and item.name not in trees, item.name)
            with archive.extractfile(item) as f:
                trees[item.name] = f.read()
    while src.read(65536):
        pass
    ensure(src.sha.hexdigest()==ARCHIVE_SHA,"wrong Figshare v9 object 31388767")
    return trees


def directory(folder):
    paths = [folder/ASTRAL,folder/CONCAT] + list((folder/GENES).glob("*.tre"))
    return {p.relative_to(folder).as_posix():p.read_bytes() for p in paths
            if allowed(p.relative_to(folder).as_posix())}


def parse(data, lookup):
    """Return ordered child tuples, exact edge labels keyed by leaf sets, and seen codes."""
    s = data.decode("ascii").strip()
    pos = 0
    seen = set()
    edges = {}

    def number():
        nonlocal pos
        m = NUMBER.match(s,pos)
        ensure(m and isfinite(float(m[0])),"invalid numeric field")
        pos = m.end()
        return m[0]

    def visit():
        nonlocal pos
        if s[pos]=="(":
            children = []
            codes = set()
            while True:
                pos += 1
                subtree,subcodes = visit()
                children.append(subtree)
                codes.update(subcodes)
                if s[pos]!=",":
                    break
            ensure(s[pos]==")" and len(children)>=2,"invalid internal node")
            pos += 1
            tags = frozenset(codes)
            edges[tags] = "" if s[pos] in ":,);" else number()
            node = tuple(children)
        else:
            m = TIP.match(s,pos)
            ensure(m and m[0] in lookup and m[0] not in seen,"unknown or repeated tip")
            pos = m.end()
            seen.add(m[0])
            tags = frozenset([m[0]])
            node = lookup[m[0]]
        if s[pos]==":":
            pos += 1
            number()
        return node,tags

    top,all_codes = visit()
    ensure(s[pos:]==";" and len(all_codes)>=4 and isinstance(top,tuple),"not one complete tree")
    edges.pop(all_codes)
    if len(top)==2:
        left,right = top
        top = (*left,right) if isinstance(left,tuple) else (left,*right)
    ensure(len(top)>=3,"unresolved top representation")
    return top,edges,seen


def write_tree(node):
    if isinstance(node,int):
        return str(node)
    return "(" + ",".join(map(write_tree,node)) + ")"


def restricted(data,lookup):
    """Orient complete unrooted splits by the side without any of the four outgroups."""
    top,edges,seen = parse(data,lookup)
    ensure(seen==lookup.keys(),"wrong species tree universe")
    result = {}
    for group,label in edges.items():
        others = frozenset(seen-group)
        if group & OUT and others & OUT:
            continue
        key = others if group & OUT else group
        if len(key)>1:
            ensure(key not in result or not label or result[key] in ("",label),"ambiguous split")
            result[key] = label or result.get(key,"")
    ensure(len(result)==90 and frozenset(seen-OUT) in result,"missing 91-tip clade")
    return result


def contract_edges(top, edges, lookup, cutoff):
    """Flatten precisely the selected inner edges without changing leaf order."""
    reverse = {i:code for code,i in lookup.items()}
    def visit(node, root=False):
        if isinstance(node,int):
            return [node], {reverse[node]}
        kept = []
        codes = set()
        for child in node:
            pieces,tips = visit(child)
            kept.extend(pieces)
            codes.update(tips)
        if not root:
            value = edges[frozenset(codes)]
            ensure(value.isdigit() and 0<=int(value)<=100, "expected integer bootstrap")
            if int(value)<=cutoff:
                return kept,codes
        return [tuple(kept)],codes
    return visit(top,True)[0][0]


def extract(trees,contract=None):
    hashes = {name:sha256(data).hexdigest() for name,data in trees.items()}
    digest = sha256("".join(f"{hashes[k]}  {k}\n" for k in sorted(hashes)).encode()).hexdigest()
    ensure(digest==TREES_SHA and len(trees)==1007,"tree member set differs from v9")
    ref = Index(rows(DATA/"genetic/chen.tsv.gz"))
    codes = {r["sample"]:r["sample_code"] for r in rows(DATA/"genetic/chen_samples.tsv.gz")}
    ensure(codes.keys()==ref.leaf.keys() and len(set(codes.values()))==91 and
           OUT.isdisjoint(codes.values()),"reference codes")
    labels = [codes[s] for s in ref.tips]+sorted(OUT)
    lookup = {v:i for i,v in enumerate(labels,1)}
    astral,concat = (restricted(trees[k],lookup) for k in (ASTRAL,CONCAT))
    node_keys = {k:frozenset(codes[s] for s in ref.descendants(k))
                 for k in ref.pre if ref.children[k]}
    ensure(set(node_keys.values())==astral.keys(),"ASTRAL and Chen figure split sets differ")
    summary = dict(astral_splits=len(astral),concat_shared=len(astral.keys() & concat.keys()),
                   crown=astral[node_keys[ref.root]],support_differences=[])
    support = []
    for k in ref.pre:
        value = astral[node_keys[k]] if k in node_keys and k!=ref.root else ""
        support.append(dict(id=k,LPP=value))
        current = ref.records[k]["LPP"]
        if value!=current:
            summary["support_differences"].append(dict(id=k,figure=current,archive=value))

    counts,coverage,external,bs = [],Counter(),Counter(),Counter()
    output = BytesIO()
    with GzipFile(filename="",mode="wb",compresslevel=6,mtime=0,fileobj=output) as z:
        z.write(b"locus\ttree\n")
        for i,name in enumerate(sorted(k for k in trees if MEMBER.fullmatch(k)),1):
            b = trees[name]
            top,edges,seen = parse(b,lookup)
            bs.update(edges.values())
            if contract is not None:
                ensure(len(edges)==write_tree(top).count("(")-1, "unexpected degree-two root in input")
                top = contract_edges(top,edges,lookup,contract)
            raw = write_tree(top)+";"
            internal = raw.count("(")-1
            unresolved = len(seen)-3-internal
            ensure(unresolved>=0,name)
            z.write(f"{i}\t{raw}\n".encode())
            counts.append(dict(locus=i,file=Path(name).name,bytes=len(b),sha256=hashes[name],
                               tips=len(seen),reference=len(seen-OUT),external=len(seen&OUT),
                               internal=internal,unresolved=unresolved))
            coverage.update(seen)
            external[len(seen&OUT)] += 1
    ensure(len(counts)==1005 and set(coverage)==set(lookup),"incomplete gene trees")
    summary.update(loci=len(counts),tips=sum(coverage.values()),external=external,
                   internal=sum(r["internal"] for r in counts),
                   unresolved=sum(r["unresolved"] for r in counts),
                   low_bs=sum(n for x,n in bs.items() if x and float(x)<=50))
    files = {"topologies.tsv.gz":output.getvalue(), "manifest.tsv":tsv(counts).encode(),
             "outgroups.tsv":tsv((dict(tip=lookup[x],label=x) for x in sorted(OUT)),
                                  fields=["tip","label"]).encode()}
    if contract is None:
        files["astral.tsv"] = tsv(support).encode()
    else:
        summary["contract_le"] = contract
        ensure(summary["unresolved"]==summary["low_bs"],"incorrect contraction count")
    return files,summary


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    group = cli.add_mutually_exclusive_group()
    group.add_argument("--folder",type=Path,default=ROOT/".work/chen-genes",
                       help="directory holding original 2_MO_alignment_trees/ tree members")
    group.add_argument("--archive",choices=["-"],help="read Figshare file 31388767 from stdin")
    cli.add_argument("--contract",type=int,choices=[50],help="collapse BS <= 50 in gene trees only")
    cli.add_argument("--output",type=Path,help="new directory only. Default checks frozen files")
    opt = cli.parse_args()
    if opt.output is not None and opt.output.exists():
        cli.error("output directory already exists")
    files,report = extract(streamed(sys.stdin.buffer) if opt.archive else directory(opt.folder),opt.contract)
    if opt.output is not None:
        opt.output.mkdir(parents=True,exist_ok=False)
        for name,content in files.items():
            with (opt.output/name).open("xb") as f:
                f.write(content)
    else:
        dest = DATA/("chen-loci" if opt.contract is None else "chen-contracted")
        for name,content in files.items():
            ensure((dest/name).read_bytes()==content,"file mismatch "+name)
    print(json.dumps(report,indent=2))


if __name__=="__main__":
    main()
