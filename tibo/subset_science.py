"""TEL register reduction before re-estimation, for binary anchored ensembles.

Loci are ordered as in the parent. Original orientation and child order
are retained (apart from contraction of unaries and the suppressed root).
"""
from hashlib import sha256
from pathlib import PurePosixPath
import re
from .systematics import check_file,rows
from .validate import require

TOKEN=re.compile(r"\d+|[()]")


def declaration(e,source,reference,whole):
    require(e["format"]==source["format"]=="local-quartets-1" and
            not any(k in source for k in ("recountOf","selectedFrom","inducedFrom","contractionOf")) and
            e["locusCount"]==source["locusCount"]>=2 and e["externalCount"]==source["externalCount"]
            and reference["sampleCount"]<whole["sampleCount"] and
            reference["scope"]=="derived" and whole["id"] in reference.get("uses",()),
            "a coverage-restricted panel needs a binary parent and a strictly smaller derived roster")
    f=e["coverage"]["file"]
    p=PurePosixPath(f)
    require(p.parts and not p.is_absolute() and f==p.as_posix() and ".." not in p.parts and
            ":" not in f and chr(92) not in f and chr(0) not in f and
            all(f!=v["file"] for v in e["files"].values()),"unsafe or reused coverage record")


def induced(text,mapping,seen):
    """Reduce in the input order. Suppress an artificial degree-two root."""
    stack=[[]]
    for token in TOKEN.findall(text):
        if token=="(":
            stack.append([])
        elif token==")":
            children=stack.pop()
            if len(children)>1:
                stack[-1].append("("+",".join(children)+")")
            elif children:
                stack[-1].append(children[0])
        else:
            k=int(token)
            seen[k]+=1
            if k in mapping:
                stack[-1].append(str(mapping[k]))
    require(len(stack)==1 and len(stack[0])==1,"empty or interrupted reduced topology")
    raw=stack[0][0]
    if not raw.startswith("("):
        raise ValueError("less than three tips in a coverage reduction")
    # Only the old root might have retained two children. Count its direct commas.
    depth=0
    top=[]
    for i,c in enumerate(raw):
        if c=="(":
            depth+=1
        elif c==")":
            depth-=1
        elif c=="," and depth==1:
            top.append(i)
    require(len(top) in (1,2),"binary reduction required")
    if len(top)==1:
        a,b=raw[1:top[0]],raw[top[0]+1:-1]
        if a.startswith("("):
            a=a[1:-1]
        else:
            require(b.startswith("("),"fewer than three surviving tips")
            b=b[1:-1]
        raw="("+a+","+b+")"
    return raw+";"


def manifest(locus,tree,n):
    seq=tree.encode("ascii")
    amount=tree.count(",")+1
    size=sum(int(x)<=n for x in re.findall(r"\d+",tree))
    return dict(locus=locus,file=locus+".induced.nwk",bytes=len(seq),sha256=sha256(seq).hexdigest(),
            tips=amount,flowering=size,external=amount-size,integer=0,decimal=0,blank=amount-3)


def subset(e,source,cache,paths,base):
    from .locus_science import checked_paths,content
    parent=checked_paths(source,base)
    original=cache[source["reference"]][0]
    t=cache[e["reference"]][0]
    selected=ordinals(original,t)
    F,N,Q=len(original.tips),len(t.tips),e["externalCount"]
    reg=e["coverage"]
    p=(base/reg["file"]).resolve()
    require(p.is_relative_to(base) and p.is_file() and check_file(p)==reg["digest"],"invalid coverage receipt")
    sub={original.position[s]+1:j for j,s in enumerate(selected,1)}
    external={F+i:N+i for i in range(1,Q+1)}
    mapped={**sub,**external}
    for left,right in zip(rows(parent["outgroups"]),rows(paths["outgroups"]),strict=True):
        require(external[int(left["tip"])]==int(right["tip"]) and left["label"]==right["label"],
                "exterior reference changed in reduction")
    counts=[[0]*(F+Q+1) for _ in range(2)]
    sizes=[0,0]
    for i,((key,raw),(locus,tree),record) in enumerate(zip(content(parent["topologies"],"locus\ttree"),
            content(paths["topologies"],"locus\ttree"),rows(paths["manifest"]),strict=True)):
        sizes[i%2]+=1
        require(key==locus and tree==induced(raw,mapped,counts[i%2]),"selected topology is not a direct pruning")
        require(record=={k:str(v) for k,v in manifest(locus,tree,N).items()},"incorrect derived genealogy manifest")
    for i,r in zip(range(1,F+Q+1),rows(p),strict=True):
        expected=all(2*counts[b][i]>sizes[b] for b in (0,1))
        require(i>F or expected==(i in sub),"material subset did not follow the declared criterion")
        role="external" if i>F else "restricted" if expected else "omitted"
        require(r==dict(tip=str(i),even=str(counts[0][i]),odd=str(counts[1][i]),label=str(mapped.get(i,"")),
                role=role),"incorrect per-material count or coordinate")
    lookup={k:i for i,k in enumerate(selected,1)}
    return [lookup[s] for s in t.tips]


def ordinals(original,t):
    require(t.leaf.keys()<original.leaf.keys(),"a coverage reduction changed terminal identity")
    return [s for s in original.tips if s in t.leaf]
