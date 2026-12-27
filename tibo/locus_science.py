"""Versioned TEL binding of unrooted gene tree ensembles to reference edges."""
from array import array
from collections import defaultdict
import gzip
from itertools import accumulate
from pathlib import PurePosixPath
import re

from . import ROOT
from .catalog import pair
from .systematics import check_file, rows
from .systematics.loci import LOCI, FOCAL, summary, sides
from .systematics import panels
from .validate import require,dag

PATHS={"manifest":"manifest.tsv","outgroups":"outgroups.tsv",
       **{k:k+".tsv.gz" for k in ("evidence","quartets","topologies")}}
MEASURE={"q1":"q_ab","q2":"q_ac","q3":"q_bc","gCF":"gcf","qU":"q_u"}


def check_declarations(doc,idx,kinds):
    dag(((e[field],e["id"]) for e in doc.get("ensembles",())
         for field in ("contractionOf","inducedFrom","recountOf","selectedFrom") if field in e),"tree transformation")
    for e in doc.get("ensembles",()):
        ref=idx[e["reference"]]
        require(ref["sampleCount"]>=3 and ref["nodeCount"]==2*ref["sampleCount"]-1,
                "binary reference with at least 3 tips required")
        if "selectedFrom" in e:
            from .subset_science import declaration
            source=idx[e["selectedFrom"]]
            declaration(e,source,ref,idx[source["reference"]])
        if "recountOf" in e:
            source=idx[e["recountOf"]]
            require(source["format"]==e["format"]=="local-quartets-1" and
                    "recountOf" not in source and "selectedFrom" not in source and e["reference"]!=source["reference"] and
                    all(source[k]==e[k] for k in ("locusCount","externalCount")) and
                    all(source["files"][k]==e["files"][k] for k in ("manifest","topologies","outgroups")) and
                    idx[source["reference"]]["sampleDigest"]==ref["sampleDigest"],
                    "recount needs the same terminal registry, original trees and locus order")
        if "contractionOf" in e:
            original=idx[e["contractionOf"]]
            require("contractionOf" not in original and original["format"]==e["format"]=="local-quartets-2"
                    and all(e[k]==original[k] for k in ("reference","locusCount","externalCount")),
                    "a contraction requires its full panel on the same reference and sample universe")
        if "inducedFrom" in e:
            whole=idx[e["inducedFrom"]]
            require(whole["format"]==e["format"]=="local-quartets-2" and
                    all(whole[k]==e[k] for k in ("reference","locusCount","externalCount")) and
                    e.get("contractionOf")!=e["inducedFrom"],
                    "an induced panel must use a distinct parent in the same universe")
        paths=[f["file"] for f in e["files"].values()]
        require(len(set(paths))==len(PATHS),"reused ensemble resource")
        for path in paths:
            p=PurePosixPath(path)
            require(not p.is_absolute() and p.as_posix()==path and ".." not in p.parts and
                    ":" not in path and "\\" not in path,"unsafe ensemble resource path")
    keys=set()
    for m in doc["metrics"]:
        if "ensemble" not in m:
            continue
        e=idx[m["ensemble"]]
        t=idx[m["target"]]
        require(kinds[m["target"]]=="lineages" and t.get("genealogy")==e["reference"] and
                "anchor" in t,"ensemble metric must refer to the same reference tree")
        require(m["measure"]!="qU" or e["format"]=="local-quartets-2",
                "unresolved fractions require local-quartets-2")
        key=(m["ensemble"],t["anchor"],m["measure"])
        require(key not in keys,"duplicate ensemble metric")
        keys.add(key)


def parse_tree(s,bound,partitions=None):
    """Binary by default. Supply a set for multifurcations and unrooted split masks."""
    masks=[]
    groups=[]
    require(s.startswith("(") and s.endswith(";"),"bad Newick envelope")
    active=[]
    need=True
    seen=set()
    i=0
    while i<len(s)-1:
        c=s[i]
        i+=1
        if need:
            if c=="(":
                active.append(1)
                if partitions is not None:
                    masks.append(0)
                continue
            require(active and "1"<=c<="9","need a positive terminal")
            start=i-1
            while "0"<=s[i]<="9":
                i+=1
            k=int(s[start:i])
            require(k<=bound and k not in seen,"invalid or repeated terminal")
            seen.add(k)
            if partitions is not None:
                masks[-1]|=1<<(k-1)
            need=False
        elif c==",":
            require(active,"misplaced comma")
            active[-1]+=1
            need=True
        else:
            minimum=3 if len(active)==1 else 2
            require(c==")" and active and (active[-1]==minimum if partitions is None else active[-1]>=minimum),
                    "unrooted gene tree arity or annotation error")
            active.pop()
            if partitions is not None:
                mask=masks.pop()
                if masks:
                    groups.append(mask)
                    masks[-1]|=mask
                else:
                    bit=mask&-mask
                    partitions.update(mask^m if bit&m else m for m in groups)
    require(not active and not need and len(seen)>=3,"incomplete gene tree")
    return seen


def checked_paths(e,base):
    paths={}
    for k,f in e["files"].items():
        p=(base/f["file"]).resolve()
        require(p.is_relative_to(base) and p.is_file() and check_file(p)==f["digest"],
                f"missing or changed ensemble resource {k}")
        paths[k]=p
    return paths


def content(path,header):
    with (gzip.open if path.suffix==".gz" else open)(path,"rt",encoding="ascii") as f:
        require(f.readline().rstrip("\n")==header,"wrong table header in "+str(path))
        for line in f:
            fields=line.rstrip("\n").split("\t")
            require(len(fields)==2,"expected two fields")
            yield fields


def verify_inputs(e,t,paths,offsets,ordinals=None):
    other=list(rows(paths["outgroups"]))
    n=len(t.tips)
    require(len(other)==e["externalCount"] and len(set(x["label"] for x in other))==len(other)
            and all(x["label"] and x["tip"]==str(i) for i,x in enumerate(other,n+1)),
            "wrong external terminal list")
    if ordinals is None:
        ordinals=range(1,n+1)
    manifest=list(rows(paths["manifest"]))
    names=[x["locus"] for x in manifest]
    require(len(set(names))==len(names)==e["locusCount"] and all(names) and
            len(set(r["file"] for r in manifest))==len(names),"wrong locus manifest")
    for rec,(locus,s) in zip(manifest,content(paths["topologies"],"locus\ttree"),strict=True):
        require(locus==rec["locus"] and re.fullmatch("[0-9a-f]{64}",rec["sha256"]) and
                rec["file"] and int(rec["bytes"])>0,"bad locus manifest entry")
        parts=set() if e["format"]=="local-quartets-2" else None
        tips=parse_tree(s,n+len(other),parts)
        inside=sum(i<=n for i in tips)
        inside_key="flowering" if parts is None else "reference"
        require(int(rec["tips"])==len(tips) and int(rec[inside_key])==inside and
                int(rec["external"])==len(tips)-inside,"wrong reference coverage")
        if parts is None:
            labels=[int(rec[k]) for k in ("integer","decimal","blank")]
            require(min(labels)>=0 and sum(labels)==len(tips)-3,"wrong annotation count")
        else:
            require(int(rec["internal"])==len(parts) and int(rec["unresolved"])==len(tips)-3-len(parts),
                    "wrong number of resolved or absent splits")
        offsets.append((len(tips),array("I",accumulate((int(i in tips) for i in ordinals),initial=0))))
        yield locus,tips,parts


def metric_value(row,measure):
    value=row[MEASURE[measure]]
    if not value:
        return None
    if measure=="gCF":
        return 100*int(row["ab"])/int(row["decisive"])
    return float(value)


def verify_counts(e,t,paths,offsets,metrics):
    """Cross-check every integer, sum, coverage, derived summary and bound TEL metric.

    The independent tree-to-quartet recomputation is a separate, slower audit.
    """
    poly=e["format"]=="local-quartets-2"
    summarize=panels.summary if poly else summary
    groups=(k for k in t.pre if k!=t.root and t.children[k])
    packed=content(paths["quartets"],"node\tordered_counts")
    checked=0
    for node,row,(k,line) in zip(groups,rows(paths["evidence"]),packed,strict=True):
        require(row["node"]==node==k,"incomplete or unordered edge table")
        values=[tuple(map(int,item.split(","))) for item in line.split(";")]
        (i,j),(_,m),(s,u),(h,z)=(t.bounds[v] for v in sides(t,k))
        for part,(size,prefix) in zip(values,offsets,strict=True):
            expected=(prefix[j+1]-prefix[i],prefix[m+1]-prefix[j+1],
                      prefix[u+1]-prefix[s],size-prefix[z+1]+prefix[h])
            require(len(part)==(8 if poly else 7) and part[:4]==expected,"incorrect counts of represented terminals "+node)
        calc={key:str(val) for key,val in summarize(k,values).items()}
        require(calc==row,"inconsistent gene-tree summary "+node)
        for metric in metrics.pop(node,()):
            require(metric["value"]==metric_value(row,metric["measure"]),"wrong declared locus metric")
        checked+=len(values)
        yield k,values
    require(not metrics and checked==(len(t.tips)-2)*e["locusCount"],"unscored target edge or missing comparisons")


def restricted_splits(splits,tips):
    """Induce an unrooted split set. Never allow pruning to resolve a polytomy."""
    mask=sum(1<<(i-1) for i in tips)
    first=mask&-mask
    restricted=set()
    for split in splits:
        x=split&mask
        if x&first:
            x^=mask
        if 2<=x.bit_count()<=len(tips)-2:
            restricted.add(x)
    return restricted


def compare_inputs(kind,left,right):
    locus,old,a=left
    key,new,b=right
    require(locus==key,"different panel locus order")
    if kind=="contractionOf":
        require(old==new and b<=a,"contraction altered a leaf set or created a split")
    else:
        require(new<=old and b==restricted_splits(a,new),"pruning added tips or changed an induced split")


def compare_rows(kind,left,right):
    require(left[0]==right[0],"unaligned reference branches")
    for full,reduced in zip(left[1],right[1],strict=True):
        if kind=="contractionOf":
            panels.contraction(full,reduced)
        else:
            require(all(a>=b for a,b in zip(full,reduced,strict=True)),
                    "pruning cannot add a representative, quartet or unresolved instance")
            require(full[:4]!=reduced[:4] or full==reduced,
                    "unchanged sampling cannot change quartet counts on pruning")


def walk_pairs(streams,links,check):
    # Only one locus (or one reference branch) per member of a connected
    # component is in memory. No complete panel is parsed twice.
    for values in zip(*streams.values(),strict=True):
        current=dict(zip(streams,values,strict=True))
        for relation,x,y in links:
            check(relation,current[x],current[y])


def check_ensembles(doc,cache,base):
    lineages={l["id"]:l for l in doc.get("lineages",())}
    specs={e["id"]:e for e in doc.get("ensembles",())}
    connected=defaultdict(set)
    links=[]
    for key,e in specs.items():
        for kind in ("contractionOf","inducedFrom"):
            if kind in e:
                parent=e[kind]
                connected[key].add(parent)
                connected[parent].add(key)
                links.append((kind,parent,key))
    result={}
    for first in specs:
        if first in result:
            continue
        stack=[first]
        nodes=set()
        while stack:
            k=stack.pop()
            if k not in nodes:
                nodes.add(k)
                stack.extend(connected[k])
        pairs=[r for r in links if r[1] in nodes]
        inputs={}
        counts={}
        externals=None
        for key in sorted(nodes):
            e=specs[key]
            paths=checked_paths(e,base)
            t=cache[e["reference"]][0]
            require(all(len(ch) in (0,2) for ch in t.children.values()),"nonbinary reference tree")
            labels=list(rows(paths["outgroups"]))
            require(externals is None or externals==labels,"different external samples")
            externals=labels
            target=defaultdict(list)
            for m in doc["metrics"]:
                if m.get("ensemble")==key:
                    target[lineages[m["target"]]["anchor"]].append(m)
            ordinals=None
            if "selectedFrom" in e:
                from .subset_science import subset
                ordinals=subset(e,specs[e["selectedFrom"]],cache,paths,base)
            if "recountOf" in e:
                original=cache[specs[e["recountOf"]]["reference"]][0]
                require(t.leaf.keys()==original.leaf.keys(),"recount changed sample universe")
                ordinals=[original.position[s]+1 for s in t.tips]
            offsets=[]
            inputs[key]=verify_inputs(e,t,paths,offsets,ordinals)
            counts[key]=verify_counts(e,t,paths,offsets,target)
            result[key]=(len(t.tips)-2)*e["locusCount"]
        walk_pairs(inputs,pairs,compare_inputs)
        walk_pairs(counts,pairs,compare_rows)
    return result


ROOT_PATH=("k4-n00003","k4-n00035","k4-n00055","k4-n08561","k4-n08562","k4-n08576","k4-n08726",
           "k4-n08727","k4-n08741","k4-n08742","k4-n08746","k4-n08748","k4-n08750","k4-n08752",
           "k4-n08754","k4-n08756","k4-n08758")
TEL_EDGES=set(FOCAL)|set(ROOT_PATH)|{"k4-n20095"}


def add_loci(doc,citation,evidence):
    citation(doc,"kew4.gene","Kew Tree of Life Explorer 4.0 · gene trees",
        "Board of Trustees of the Royal Botanic Gardens, Kew",2026,
        "https://sftp.kew.org/pub/paftol/releases/4.0/tree/gene/",
        "Release 4.0 · 2026-04 · Baker et al. (2022) https://doi.org/10.1093/sysbio/syab035",
        "CC BY 4.0 https://creativecommons.org/licenses/by/4.0/ · numeric relabelling and topology extraction",
        ("按完整标签对应，保留无根拓扑和外群。未对内部标记或枝长加权。",
         "Full-label matching. Unrooted topologies including external tips, ignoring internal marks and lengths."),
        ("353 棵核基因树，末端覆盖因树而异。","353 nuclear gene trees with variable tip coverage."),
        "paftol",("kew4",))
    citation(doc,"minh20","New Methods to Calculate Concordance Factors for Phylogenomic Datasets",
        "Bui Quang Minh, Matthew W. Hahn, Robert Lanfear",2020,"10.1093/molbev/msaa106",
        "Molecular Biology and Evolution 37(9), 2727–2733","Method citation only. No distributed text.",
        ("比较四组均有取样的基因树所显示的分割。",
         "Compare bipartitions of gene trees representing all four sides."),
        ("基因一致因子的定义。","Gene concordance factor definition."))
    citation(doc,"tibo.loci","TIBO local quartet and split census","TIBO project, computational analysis",2026,
        "urn:tibo:local-quartets-1.kew4","local-quartets-1 · 2026-12-26",
        "Kew 4.0 source terms retained, CC BY 4.0. Local derived statistics.",
        ("各基因的无根四元组精确计数、等基因均值和完整分割分别计算。",
         "Exact unrooted quartets, equal-locus means and full splits tabulated separately."),
        ("20,473 条非根内枝与 353 份基因拓扑。","20,473 non-root internal branches by 353 loci."),
        "tibo",("kew4.gene","minh20"))
    evidence(doc,"ev.genetrees","kew4.gene","data/loci/manifest.tsv · data/loci/topologies.tsv.gz",
        ("编号 1–20,475 对应被子植物树的末端顺序，另保留 10 个外群编号。",
         "1–20,475 follow angiosperm leaf order. Ten additional labels represent outgroups."),
        basis="metadata",stance="context",extraction="programmatic")
    evidence(doc,"ev.gcf","minh20","pp. 2727–2729 · Gene Concordance Factor",
        ("以可判基因树为分母。可判但不完整显示三种局部分割之一者仍在分母中。",
         "Decisive trees remain in the denominator even when none of the three splits is displayed."),
        basis="interpretation",stance="context")
    evidence(doc,"ev.loci","tibo.loci","tools/score_loci.py · data/loci/quartets.tsv.gz · data/loci/evidence.tsv.gz",
        ("四组齐全时计入整树比较和每基因归一的四元组均值。不将同一项目的树作为外部重复。",
         "Genes with all four sides contribute both full-split tests and normalized quartet fractions. No external replication."),
        extraction="programmatic")
    eid="loci.kew4"
    ev=["ev.genetrees","ev.gcf","ev.loci"]
    files={k:dict(file=(LOCI/v).relative_to(ROOT).as_posix(),digest=check_file(LOCI/v)) for k,v in PATHS.items()}
    doc["ensembles"].append(dict(id=eid,format="local-quartets-1",reference="gen.kew4",
        locusCount=353,externalCount=10,files=files,evidence=ev,assumptions=pair(
        "局部四组由原枝定义。备选按本表子节点次序命名。每个基因的拓扑和原参考树均可能有误。",
        "Four sides defined by reference edges. Alternatives follow local child order. Both gene and reference trees can be wrong.")))
    anchors={r["anchor"]:r["id"] for r in doc["lineages"] if r.get("genealogy")=="gen.kew4"}
    found={}
    for r in rows(LOCI/PATHS["evidence"]):
        node=r["node"]
        if node not in TEL_EDGES:
            continue
        found[node]=r
        if node not in anchors:
            anchors[node]="lin."+node
            doc["lineages"].append(dict(id=anchors[node],genealogy="gen.kew4",anchor=node,evidence=ev,
                label=pair("Kew 4.0 原枝 "+node,"Kew 4.0 source branch "+node),
                scope=pair("仅限原树上该枝及其取样。","The sampled reference edge only.")))
        for code,split in (("gCF","AB|CD"),("q1","AB|CD"),("q2","AC|BD"),("q3","BC|AD")):
            what=pair("可判树中完整显示 AB|CD 的百分数。","Percentage of decisive trees displaying AB|CD.") if code=="gCF" else pair(
                "逐基因归一后等权平均的 "+split+" 比例，方向取本地次序。",
                "Equal-locus mean fraction for "+split+" under local ordering.")
            doc["metrics"].append(dict(id="loci."+node+"."+code.lower(),target=anchors[node],ensemble=eid,
                axis="concordance",measure=code,value=metric_value(r,code),method="local-quartets-1",
                definition=what,evidence=ev))
    require(found.keys()==TEL_EDGES,"incomplete focal branches")
    from .registered_science import linked_hierarchy
    from .systematics.locus_backbone import VERSION
    citation(doc,"tibo.locus","TIBO sampled genetic backbone from locus-level counts",
        "TIBO project, computational analysis",2026,"urn:tibo:"+VERSION,VERSION,
        "Local derivative. Source terms retained.",
        ("逐枝按基因等权，任删一个可判基因后仍过半，无共有材料的反例。",
         "Equal gene weights. Require majority after any one deletion, and no crossing on shared material."),
        ("Kew 原始 20,475 个取样末端，其他三项核树逐对检查。",
         "20,475 sampled Kew terminals with three pairwise nuclear checks."),
        "tibo",("tibo.loci","tibo.ena"))
    evidence(doc,"ev.g9","tibo.locus","tibo/systematics/locus_backbone.py · data/loci/hierarchy.tsv.gz",
        ("12,051 个等权过半且无交叉的非根内枝，11,956 个任删一个可判基因仍过半。",
         "Of 12,051 internal non-root majorities without crossings, 11,956 survive every one-gene deletion."),
        extraction="programmatic")
    evidence(doc,"ev.qshift","tibo.loci","tools/check_root_labels.py · tools/check_locus_quartets.py --path",
        ("连续 17 枝的局部分数组与父标记在印刷精度吻合。重新定根时的关联错误是待查解释。",
         "17 adjacent edge scores match the parent labels at source precision. Rerooting is one possible explanation."),
        stance="support",extraction="programmatic")
    g=linked_hierarchy(doc,"locus",("G9 逐基因核对树","G9 locus-checked backbone"),"loci",
        ("使用 353 棵基因树的局部四元组，保守取样分类。","Conservative classification using local quartets on 353 gene trees."),
        "ev.g9",["gen.kew4","gen.nuclear","gen.chen","gen.onekp"])
    require(len(g.pre)==32432 and len(g.tips)==20475,"changed G9 hierarchy")
    doc["hypotheses"].append(dict(id="hyp.reroot",basis="open",evidence=["ev.loci","ev.qshift"],
        targets=[anchors[k] for k in ROOT_PATH],
        title=pair("沿根路径复核支持值与边的对应","Are support labels attached to the intended edges?"),
        claim=pair("原树内部标记可能在定根过程中保留于顶点，沿根路径与分割错位。",
                   "Internal marks may have remained at vertices through rerooting, shifting their incident splits."),
        prediction=pair("若此解释成立，旧根到新根路径上应出现连续逐边的单步偏移。",
                        "A continuous one-edge shift is expected on the path between roots."),
        test=pair("需取得计分后的未定根树及定根脚本逐分割复核，当前只确认数值对应。",
                  "Compare the scored unrooted tree and rerooting script by split. Only numerical alignment is established.")))
