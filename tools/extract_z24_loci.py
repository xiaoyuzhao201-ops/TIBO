"""Read archived Zuntini, Carruthers et al. (2024) trees only. No network or alignments."""
import argparse
from collections import Counter
from gzip import GzipFile
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path
import re
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from tibo.systematics import DATA, rows, tsv, ensure
from tibo.systematics.tree import Index

OUT = dict(zip("s17275 s17409 s17419 s17711 s17789 s18015 s18047 s18137 s18215 s18225 s18411 s18419".split(),
               (267,238,162,255,269,257,222,179,116,259,234,245)))
NUMBER = rb"[-+]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[Ee][-+]?[0-9]+)?"
TOKEN = re.compile(rb"[,(;]|(\)(?:"+NUMBER+rb")?|s[0-9]{5})(?::"+NUMBER+rb")?")


def reference():
    tree = Index(rows(DATA/"genetic/nuclear.tsv.gz"))
    occupancy = {r["sample"]:int(r["combined_astral_occupancy"])
                 for r in rows(DATA/"genetic/nuclear_samples.tsv.gz")}
    ensure(len(occupancy)==9512 and occupancy.keys()==tree.leaf.keys() and
           OUT.keys().isdisjoint(occupancy),"wrong Z24 scope")
    keys = [*tree.tips,*sorted(OUT)]
    return {code:i for i,code in enumerate(keys,1)}, {**occupancy,**OUT}


def parse(raw,lookup):
    """Preserve all original polytomies. Only suppress a two-child serialization root."""
    s = raw.strip()
    pos = 0
    stack = []
    seen = set()
    expect_node = True
    top = None
    labels = Counter()
    for m in TOKEN.finditer(s):
        ensure(m.start()==pos,"unexpected text in Newick")
        pos = m.end()
        token = m[1] or m[0]
        if token==b"(":
            ensure(expect_node and top is None,"unexpected '('")
            stack.append([])
        elif token==b",":
            ensure(stack and not expect_node,"missing subtree")
            expect_node = True
        elif token.startswith(b")"):
            ensure(stack and not expect_node and len(stack[-1])>=2,"invalid vertex")
            node = tuple(stack.pop())
            if stack:
                labels[token[1:]] += 1
                stack[-1].append(node)
            else:
                top = node
        elif token==b";":
            ensure(not stack and top and pos==len(s),"premature terminator")
        else:
            ensure(expect_node and stack,"misplaced tip")
            code = token.decode("ascii")
            ensure(code in lookup and code not in seen,"unknown or repeated tip: "+code)
            seen.add(code)
            stack[-1].append(lookup[code])
            expect_node = False
    ensure(pos==len(s) and s.endswith(b";") and top and len(seen)>=4,"incomplete Newick")
    if len(top)==2:
        left,right = top
        top = (*left,right) if isinstance(left,tuple) else (left,*right)
    ensure(len(top)>=3,"invalid unrooted vertex")
    result = []
    todo = [top]
    internal = -1
    while todo:
        item = todo.pop()
        if isinstance(item,tuple):
            internal += 1
            result.append("(")
            todo.append(")")
            for idx in range(len(item)-1,-1,-1):
                todo.append(item[idx])
                if idx:
                    todo.append(",")
        else:
            result.append(str(item))
    ensure(0<=internal<=len(seen)-3,"branch count")
    return "".join(result)+";",seen,internal,labels


def source(folder,row):
    tag = row["tree_sha256"]
    ensure(re.fullmatch("[a-f0-9]{64}",tag),"missing tree checksum")
    b = (folder/"pure"/tag).read_bytes()
    ensure(len(b)==int(row["bytes"]) and sha256(b).hexdigest()==tag,"tree digest "+row["path"])
    return b


STAGES = {
    "raw": "06_gene_trees/g{}-fasttree.tre",
    "contracted": "07_treeshrink/genes/g{}/input.tre",
    "final": "07_treeshrink/genes/g{}/output.tre",
}
LIST_SHA = "3e10cf54a5f5f5eae1fa07202e45fe36a212e591409deea445e1706b49885737"


SET_SHA = {
    "raw": "f294d5ae2193166ca68eedee667c404d50e9506d7490229646560039c872d1eb",
    "contracted": "e5de380ec9dc91cef5dce017a497b6a7f18d6477a7eaf51f95222972db5a88ca",
    "final": "3b69e3b1d1f86c4c79f757b6ff6622e15a797a7920bf8c1d4c28a2fa970f415c",
}


def entries(folder,stage):
    pattern = re.compile(re.escape(STAGES[stage]).replace(r"\{\}", r"([0-9]+)"))
    found = {}
    for row in rows(folder/"paths.tsv"):
        match = pattern.fullmatch(row["path"])
        if not match:
            continue
        key = match[1]
        ensure(key not in found, "duplicate locus "+key)
        found[key] = row
    ordered = {k:found[k] for k in sorted(found)}
    digest = sha256("".join(r["tree_sha256"]+"  "+r["path"]+"\n" for r in ordered.values()).encode())
    ensure(digest.hexdigest()==SET_SHA[stage],"archive member list changed for "+stage)
    return ordered


def extract(folder,stage):
    items = entries(folder,stage)
    ensure(sha256("".join("g"+k+"\n" for k in items).encode()).hexdigest()==LIST_SHA,
           "different or incomplete gene set")
    lookup,counts = reference()
    manifest = []
    occupancy = Counter()
    labels = Counter()
    stream = BytesIO()
    with GzipFile(filename="",mode="wb",compresslevel=6,mtime=0,fileobj=stream) as z:
        z.write(b"locus\ttree\n")
        for locus,row in items.items():
            raw = source(folder,row)
            try:
                tree,seen,internal,bs = parse(raw,lookup)
            except ValueError as e:
                raise ValueError(row["path"]+": "+str(e)) from e
            labels.update(bs)
            occupancy.update(seen)
            z.write(f"{locus}\t{tree}\n".encode())
            external = len(OUT.keys() & seen)
            manifest.append(dict(locus=locus,file=row["path"],bytes=len(raw),
                                 sha256=row["tree_sha256"],tips=len(seen),
                                 reference=len(seen)-external,external=external,
                                 internal=internal,unresolved=len(seen)-3-internal))
    missing = counts.keys()-occupancy.keys()
    mismatch = sum(occupancy[k]!=n for k,n in counts.items())
    ensure(not missing,"missing reference or outgroup tips")
    if stage=="final":
        ensure(mismatch==0,"final sample counts differ from Supplementary Table 1")
    tags = [float(k) for k in labels if k]
    report = dict(stage=stage,loci=len(manifest),occupancy_mismatch=mismatch,
                  distinct=len(occupancy),nonempty_label_range=[min(tags),max(tags)] if tags else [],
                  blank_labels=labels[b""],exact_0_1=sum(v for k,v in labels.items() if k and float(k)==0.1))
    for key in ("tips","reference","external","internal","unresolved"):
        vv = [r[key] for r in manifest]
        report[key] = dict(total=sum(vv),minimum=min(vv),maximum=max(vv))
    out = [dict(tip=lookup[k],label=k) for k in sorted(OUT)]
    return {"topologies.tsv.gz":stream.getvalue(),"manifest.tsv":tsv(manifest).encode(),
            "outgroups.tsv":tsv(out).encode()},report


def splits(s,lookup,scope=None):
    """Orient each bipartition away from the first retained tip, independent of root."""
    stack = []
    seen = set()
    values = []
    for token in re.findall(rb"\(|\)[0-9.]*|s[0-9]{5}",s):
        if token==b"(":
            stack.append(0)
        elif token.startswith(b")"):
            mask = stack.pop()
            if stack:
                values.append((mask,token[1:]))
                stack[-1] |= mask
            else:
                full = mask
        else:
            k = lookup[token.decode()]
            ensure(k not in seen,"duplicate tip")
            seen.add(k)
            stack[-1] |= 1<<k
    ensure(not stack and full.bit_count()==len(seen),"invalid tip mask")
    if scope is not None:
        ensure(scope & full == scope,"unknown projected tip")
        full = scope
    base = full & -full
    result = {}
    for mask,label in values:
        side = mask & full
        if side & base:
            side ^= full
        if side.bit_count()>1 and (side^full).bit_count()>1:
            if side not in result or label:
                result[side] = label
    return full,result


def audit(folder):
    lookup,_ = reference()
    raw,contracted,final = [entries(folder,x) for x in ("raw","contracted","final")]
    ensure(raw.keys()==contracted.keys()==final.keys(),"different gene sets")
    archival = {r["path"]:r for r in rows(folder/"paths.tsv") if r["path"].startswith("08_astral/")}
    global_tree = source(folder,archival["08_astral/astral.tre"])
    ensure(sha256(global_tree).hexdigest()=="145d2a1790612fdc6c1c023edd6292dde4bcd91b8ccdc88f2c26d955ccbda9cf",
           "original global species tree mismatch")
    combined = BytesIO(source(folder,archival["08_astral/input.trees"]))
    rooted = BytesIO(source(folder,archival["08_astral/rooted_input.trees"]))
    ensure(sha256(rooted.getbuffer()).hexdigest()=="628edc302f4da81dd6fc949cf5e9fe5c922ab8ba9907898bbe5f3c82fdd863fe",
           "rooted aggregate mismatch")
    summary = Counter()
    for locus in raw:
        r = source(folder,raw[locus])
        c = source(folder,contracted[locus])
        f = source(folder,final[locus])
        before,rb = splits(r,lookup)
        same,cb = splits(c,lookup)
        after,fb = splits(f,lookup)
        ensure(before==same and after & same==after,"incompatible tip sets "+locus)
        good = set()
        for edge,value in rb.items():
            if not value:
                summary["blank"] += 1
            elif float(value)>0.1:
                good.add(edge)
            elif float(value)==0.1:
                summary["equal"] += 1
            else:
                summary["below"] += 1
        ensure(good==cb.keys(),"unexpected contraction "+locus)
        ensure(splits(c,lookup,after)[1].keys()==fb.keys(),"unexpected pruning "+locus)
        ensure(combined.readline()==f,"changed aggregate input "+locus)
        mask,tree = splits(rooted.readline(),lookup)
        ensure(mask==after and tree.keys()==fb.keys(),"changed rooted topology "+locus)
        summary["verified"] += 1
        summary["raw_edges"] += len(rb)
        summary["contracted_edges"] += len(cb)
        summary["final_edges"] += len(fb)
        summary["removed_tips"] += (before^after).bit_count()
    ensure(not combined.read(1) and not rooted.read(1),"trailing aggregate trees")
    return summary


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--folder",type=Path,default=ROOT/".work/z24-genes",
                     help="tree-only source cache with paths.tsv and pure/<sha256>")
    cli.add_argument("--audit",action="store_true",help="compare raw, contracted, and final unrooted splits")
    cli.add_argument("--stage",choices=STAGES,default="final")
    cli.add_argument("--output",type=Path,help="create a new directory without overwriting")
    cli.add_argument("--check",type=Path,help="check a previously exported directory")
    opts = cli.parse_args()
    if opts.audit:
        if opts.output or opts.check:
            cli.error("--audit does not write or compare output files")
        print(json.dumps(audit(opts.folder),indent=2))
        sys.exit(0)
    if opts.output and opts.check:
        cli.error("--output and --check are mutually exclusive")
    if opts.output and opts.output.exists():
        cli.error("output directory already exists")
    products,report = extract(opts.folder,opts.stage)
    if opts.output:
        opts.output.mkdir(parents=True,exist_ok=False)
        for name,data in products.items():
            with (opts.output/name).open("xb") as dest:
                dest.write(data)
    else:
        target = opts.check or DATA/("z24-loci" if opts.stage=="final" else "z24-"+opts.stage)
        for name,data in products.items():
            ensure((target/name).read_bytes()==data,"different "+name)
    print(json.dumps(report,indent=2))
