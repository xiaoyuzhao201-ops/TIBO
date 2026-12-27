"""Conditional plastid forests. Never join components with a taxonomy edge."""
from collections import defaultdict,Counter
import re
from . import ROOT
from .catalog import pair
from .forest import FORMAT,Forest
from .systematics import DATA,check_file,ensure,rows,tsv,dump

DIR=DATA/"j20"
PAPER="10.3897/BDJ.8.e39677"
FILES={"dated":("tree.tsv.gz","material.tsv.gz"),"common":("strict.tsv.gz","strict-material.tsv.gz")}
SIZES={"dated":(283,35081,69879),"common":(242,24191,35498)}
IDS={"dated":"gen.j20","common":"gen.j20common"}


def register(where,view):
    return {r["sample"]:r for r in rows(where/FILES[view][1])}


def load(where,view):
    return Forest(rows(where/FILES[view][0]))


def audit(where=DIR):
    a,b=(load(where,k) for k in FILES)
    b.restriction(a)
    source=register(where,"dated")
    strict=register(where,"common")
    ensure(len(source)==35081 and source.keys()==a.leaf.keys() and strict.keys()==b.leaf.keys() and
           {k:r for k,r in source.items() if r["strict"]=="1"}==strict,"registration subset changed")
    bounds={r["s2_node"]:r for r in rows(where/"constraints.tsv")}
    blocks={r["block"]:r for r in rows(where/"blocks.tsv")}
    ensure(len(bounds)==471 and len(blocks)==360 and
           a.roots.keys()=={k for k,v in blocks.items() if v["decision"]=="included"} and
           b.roots.keys()=={k for k,v in blocks.items() if v["strict"]=="1"},"different block roster")
    for name,tree in (("dated",a),("common",b)):
        ensure((len(tree.roots),len(tree.tips),len(tree.pre))==SIZES[name],"incorrect forest size")
        for k,v in tree.roots.items():
            entry=blocks[k]
            constraint=bounds[entry["s2_node"]]
            ensure(constraint["kind"]=="terminal_star" and
                   int(constraint["tips"])==int(constraint["children"])==tree.n(v)==int(entry["tips"])>=4 and
                   entry["s5_status"]=="exact" and entry["strict"]==str(int(entry["s4_status"]=="exact"))
                   and int(entry["s5_mrca"])==int(v[5:]),"invalid disconnected block")
    other={r["id"]:r for r in rows(where/"edges.tsv.gz")}
    ensure(other.keys()=={k for k in a.pre if a.children[k]},"missing internal evidence")
    for k,r in other.items():
        keep=r["block"] in b.roots and r["s4_status"]=="exact"
        ensure(a.block[k]==r["block"] and a.n(k)==int(r["tips"]) and
               r["constraint"]==("within_star" if a.parent[k] else "boundary_removed") and
               keep==(k in b.records)==(r["strict"]=="1") and r["support"]=="no_usable_support",
               "inconsistent boundary, edge evidence or support interpretation")
    return a,b,source,blocks,other


def select(name,key,value,n):
    file=DIR/name
    return dict(file=file.relative_to(ROOT).as_posix(),digest=check_file(file),column=key,equals=value,rows=n)


def add(doc,citation,evidence):
    title="A large-scale species level dated angiosperm phylogeny for evolutionary and ecological analyses"
    citation(doc,"j20",title,"Steven B. Janssens et al.",2020,PAPER,"Biodiversity Data Journal 8, PMC6987248.1",
             "CC BY 4.0. Local extraction of disconnected blocks. Higher constraints removed from output.",
             ("两种质体标记。在约束树的末层星形块内对照两份结果。",
              "Two plastid markers. Compare results within terminal stars of the constraint tree."),
             ("块内关系仍以外围约束为条件。","Within-block relationships remain conditional on external constraints."))
    for i,what in [(1,"Specimen labels and accessions"),(2,"Constraint tree"),
                   (4,"Consensus tree"),(5,"Dated tree")]:
        key="j20.s"+str(i)
        citation(doc,key,title+" · Supplement "+str(i),"Steven Janssens",2020,PAPER+".suppl"+str(i),
             "Supplement "+str(i)+", PMC6987248.1","CC BY 4.0. Extraction and format changes described in research 103.",
             ("读取作者的附件。",what+"."),("仅用于块内核查。","Conditional within-block analysis."),"j20",("j20",))
    evidence(doc,"ev.j20.register","j20.s1","Table S1 A–F, original rows retained",
        ("保留缺测和重复登记。同名不合并，不推定同一凭证。","Preserve missing and repeated accessions. No identity inferred from names."),
        "metadata",extraction="programmatic")
    evidence(doc,"ev.j20.bounds","j20.s2","S2 terminal stars, data/j20/constraints.tsv and blocks.tsv",
        ("只选直接子节点均为叶的块。所有上游边切断。","Only terminal stars are eligible. All upstream edges removed."),
        extraction="programmatic")
    doc["evidence"][-1]["records"]=[select("blocks.tsv","decision","included",283),
        select("constraints.tsv","kind","terminal_star",360),
        select("excluded.tsv.gz","reason","not_exact_s5",781)]
    evidence(doc,"ev.j20.dated","j20.s5","S5 topology and Translate, within selected components only",
        ("未引入定年、边长和支持。原图关系保留单独查询。","Topology alone. No dates, lengths or support imported."),
        extraction="programmatic")
    doc["evidence"][-1]["records"]=[select("edges.tsv.gz","constraint","within_star",34515)]
    evidence(doc,"ev.j20.common","j20.s4","S4 and S5 identical leaf sets, block boundaries and internal descendants",
        ("同一研究两份结果的交集。单个块根不带入边。","Same-study intersection. Block roots have no incoming edge."),
        extraction="programmatic")
    doc["evidence"][-1]["records"]=[select("edges.tsv.gz","strict","1",11307),select("blocks.tsv","strict","1",242)]
    for view,(tree,material) in FILES.items():
        count,n,size=SIZES[view]
        common=view=="common"
        title=pair("质体局部树 · 两份结果共有分组","Plastid components · common groups") if common else pair(
                   "质体局部树 · 定年树的块内拓扑","Plastid components · topology of the dated tree")
        ev=["ev.j20.bounds","ev.j20.register","ev.j20.dated"]+(["ev.j20.common"] if common else [])
        doc["genealogies"].append(dict(id=IDS[view],title=title,format=FORMAT,scope="plastid",
            boundary="no_interblock_ancestry",blockCount=count,sampleCount=n,nodeCount=size,evidence=ev,
            treeFile=(DIR/tree).relative_to(ROOT).as_posix(),treeDigest=check_file(DIR/tree),
            sampleFile=(DIR/material).relative_to(ROOT).as_posix(),sampleDigest=check_file(DIR/material),
            interpretation=pair("只保留取样完全吻合的约束块内部。不能据此连接块间关系或验证块本身。",
             "Relationships within exactly matched blocks, conditional on the original constraints. No between-block links."),
            **({"uses":[IDS["dated"]],"restrictionOf":IDS["dated"]} if common else {})))


def marker_audit(source):
    """Associate marker labels, never merge specimens or treat a missing marker as absence."""
    counts={field:Counter(r[field].strip() for r in source.values()) for field in ("matK","rbcL")}
    for sid,r in source.items():
        result=dict(sample=sid,block=r["block"],common=r["strict"],name=r["scientific_name"])
        reported=0
        for field in counts:
            key=r[field].strip()
            value="missing" if key in ("--","") else "reused" if counts[field][key]>1 else (
                "single" if re.fullmatch("[A-Z_]+[0-9]+([.][0-9]+)?",key) else "review")
            reported+=value!="missing"
            result[field]=key
            result[field+"_status"]=value
        yield dict(**result,reported=reported)


def publication():
    a,b,source,blocks,other=audit()
    audit_rows=list(marker_audit(source))
    yield "plastids/j20-accessions.tsv",tsv(audit_rows)
    def table():
        for block,root in a.roots.items():
            common=b.components.get(block)
            dated=a.components[block]
            counts=Counter(other[k]["s4_status"] for k in dated.pre if dated.children[k] and k!=root)
            yield dict(block=block,root=root,samples=len(dated.tips),s4=blocks[block]["s4_status"],
                       included_in_common=int(bool(common)),internal=sum(counts.values()),
                       exact=counts["exact"],unresolved=counts["unresolved"],incompatible=counts["incompatible"],
                       kept=(len(common.pre)-len(common.tips)-1 if common else 0),
                       reference_families=blocks[block]["families"])
    report=list(table())
    yield "plastids/j20-blocks.tsv",tsv(report)
    for view,t in (("dated",a),("common",b)):
        yield "plastids/j20-"+view+".tsv",tsv(dict(block=k,root=r,newick=t.components[k].newick().strip())
                                                   for k,r in t.roots.items())
    yield "plastids/j20-summary.json",dump(dict(source=PAPER,dated=SIZES["dated"],common=SIZES["common"],
             dimensions=["components","terminals","nodes"],internal=sum(r["internal"] for r in report),
             shared=sum(r["kept"] for r in report),labels_reported=dict(Counter(r["reported"] for r in audit_rows)),
             status={s:dict(Counter(r[s+"_status"] for r in audit_rows)) for s in ("matK","rbcL")},
             interpretation="No inter-component topology. Marker fields are accession labels, not new evidence."))
def query(terms=(),view="common",limit=30,offset=0,newick=False):
    """Always surface terminals excluded by the requested stricter view."""
    ensure(view in FILES and 1<=limit<=500 and offset>=0,"invalid forest view or page")
    a,b,source,blocks,other=audit()
    forest=b if view=="common" else a
    result=dict(doi=PAPER,genealogy=IDS[view],blocks=len(forest.roots),samples=len(forest.tips),
                internal=len(forest.pre)-len(forest.tips)-len(forest.roots),
                boundary="每块内作比较。原研究有外围约束，块间关系不在本数据中。")
    if not terms:
        result["page"]=[dict(block=k,root=forest.roots[k],samples=forest.n(forest.roots[k]),
                       reference_families=blocks[k]["families"]) for k in sorted(forest.roots)[offset:offset+limit]]
        return result
    resolved=[]
    for term in terms:
        if term in a.roots:
            found=[a.roots[term]]
        elif term in a.records:
            found=[term]
        else:
            found=[s for s,r in source.items() if any(term.casefold()==r[k].strip().casefold()
                   and r[k].strip() not in ("","--") for k in ("scientific_name","matK","rbcL","s5_label"))]
        if not found:
            excluded=[r for r in rows(DIR/"excluded.tsv.gz") if term.casefold() in
                      [r[k].strip().casefold() for k in ("species_raw","key","matK","rbcL","s5_label")]
                      and term not in ("","--")]
            return dict(**result,status="excluded" if excluded else "no_match",term=term,records=excluded)
        if len(found)>1:
            return dict(**result,status="ambiguous",term=term,records=[source[s] for s in found])
        resolved.append(found[0])
    unknown=[k for k in resolved if k not in forest.records]
    if unknown:
        return dict(**result,status="not_retained",omitted=unknown,
             reasons={k:dict(block=a.block[k],block_status=blocks[a.block[k]]["s4_status"],
                             edge_status=other.get(k,{}).get("s4_status")) for k in unknown})
    parts={forest.block[k] for k in resolved}
    if len(parts)>1:
        return dict(**result,status="different_components",components={k:forest.block[k] for k in resolved},mrca=None)
    block,=parts
    t=forest.components[block]
    root=t.mrca(s for k in resolved for s in t.descendants(k))
    branch=t.records[root]
    group=t.descendants(root)
    result.update(status="block_boundary" if root==t.root else ("sample" if branch["sample"] else "within_block"),
                  block=block,boundary_record=blocks[block],requested=resolved,mrca=root,path=t.path(root),
                  children=t.children[root][:limit],child_count=len(t.children[root]),edge_evidence=other.get(root),
                  sampled=len(group),offset=offset,records=[source[k] for k in group[offset:offset+limit]])
    if newick:
        result["block_newick"]=t.newick().strip()
    return result
