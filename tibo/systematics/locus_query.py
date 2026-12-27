"""Read-only access to any tested Kew branch, including collapsed edges."""
from . import check_file, rows, ensure
from .loci import LOCI, STATES, DETAIL, mark
from .inferred import DIR,SCORES
from .. import ROOT
from ..locus_science import content
from ..validate import read


STATE_NAMES=dict(zip(STATES,("missing","AB|CD","AC|BD","BC|AD","mixed")))
URL="https://sftp.kew.org/pub/paftol/releases/4.0/tree/gene/"


def branch_info(root,node,manifest=None):
    manifest=manifest or read(root/"manifest.json")
    fitted=node.startswith("i10-")
    panel="candidate" if fitted else "kew4"
    name=("inference" if fitted else "loci")+"/branches.tsv"
    path=root/name
    ensure(name in manifest["outputs"] and check_file(path)==manifest["outputs"][name],
           "locus report missing or changed, rebuild before querying")
    edge=next((r for r in rows(path) if r["node"]==node),None)
    ensure(edge,"need a non-root internal Kew edge with its original source topology")
    def optional(k):
        return float(edge[k]) if edge[k] else None
    result=dict(reference="gen."+panel,node=node,id=edge["id"],ensemble="loci."+panel,
        groups={x.upper():dict(node=edge[x],tips=int(edge["total_"+x])) for x in ("a","b","c")}|
            {"D":dict(outside=edge["outside"],tips=int(edge["total_d"]),includes_external=10)},
        split=dict(ab="AB|CD",ac="AC|BD",bc="BC|AD"),
        genes=int(edge["genes"]),decisive=int(edge["decisive"]),
        missing=int(edge["genes"])-int(edge["decisive"]),
        complete_splits={x:int(edge[x]) for x in ("ab","ac","bc","other")},
        gcf_percent=100*int(edge["ab"])/int(edge["decisive"]) if int(edge["decisive"]) else None,
        mean_by_gene={x:optional("q_"+x) for x in ("ab","ac","bc")},
        quartets={x:int(edge["quartets_"+x]) for x in ("ab","ac","bc")},
        pooled_ab=optional("pooled_q_ab"),
        range_omitting_one_ab=[optional("min_without_one"),optional("max_without_one")],
        g9=edge["g9_decision"],crossing=bool(int(edge["peer_crossing"])))
    if fitted:
        return dict(**result,fit="fit.g10",published_same_descendants=edge["published"] or None,
            g10=edge["g10_decision"],retained=bool(int(edge["g10_retained"])),gate=edge["local_gate"],
            starts={k:int(edge[k]) for k in ("starts","matching_sides","passing_starts")},
            fixed_space=dict(cluster=int(edge["cluster"]),forced=int(edge["forced"]),
                conditional=int(edge["conditional"]),absent=int(edge["absent"]),
                halves=edge["halves"],tenths=edge["tenths"],codes={"F":"forced","C":"optional","-":"absent"}),
            interpretation="按重估二分候选树的邻接取样。同一套基因用于搜索与重数。删基因复算沿用全数据候选集合，"
                "F 表示全部最优树都有该分组，C 表示部分有，- 表示均无。局部得分不可外推到收缩后的新邻接。")
    return dict(**result,g5=edge["g5_decision"],g9_full=bool(int(edge["g9_full_retained"])),
        printed_agreement=edge["published_match"],
        parent_label_agreement=edge["parent_match"] or None,
        published_q=[optional("original_q"+str(i)) for i in (1,2,3)],
        interpretation="按 Kew 原树四侧取样，缺任一组不计分。完整分割百分数与逐基因归一的四元组均值分列。"
            "备选按本地次序，印刷数字对照仅限该枝。收缩或重排后不能套用到新邻接。")


def checked(manifest,file,directory=LOCI):
    path=directory/file
    ensure(manifest["inputs"].get(path.relative_to(ROOT).as_posix())==check_file(path),"changed locus data: "+file)
    return path


def detail(q,root,term,gene=None,grouped=False,all_genes=False,panel=None):
    ensure(q.anchor=="kew4","requires the expanded Kew 4.0 index")
    panel=panel or ("candidate" if term.startswith("i10-") else "kew4")
    node=q.resolve(term,panel)
    folder=SCORES if panel=="candidate" else LOCI
    manifest=read(root/"manifest.json")
    answer=branch_info(root,node,manifest)
    answer["source"]=URL
    if not (gene or grouped or all_genes):
        return answer
    genes=list(rows(checked(manifest,"manifest.tsv")))
    deletion={}
    if panel=="candidate":
        r=next(r for r in rows(checked(manifest,"omissions/branches.tsv.gz",DIR)) if r["node"]==node)
        deletion=dict(zip((g["locus"] for g in genes),r["loo"],strict=True))
        if grouped:
            answer["omissions"]={k:[g for g,s in deletion.items() if s==k] for k in "FC-"}
        answer["solutions"]=[r for r in rows(checked(manifest,"starts.tsv.gz",SCORES)) if r["node"]==node]
    report=next(r for r in rows(checked(manifest,"evidence.tsv.gz",folder)) if r["node"]==node)
    paired=list(zip(genes,report["states"],strict=True))
    if grouped:
        answer["states"]={v:[r["locus"] for r,c in paired if c==k] for k,v in STATE_NAMES.items()}
    if gene or all_genes:
        ensure(all_genes or any(r["locus"]==gene for r in genes),"unknown locus")
        packed=content(checked(manifest,"quartets.tsv.gz",folder),"node\tordered_counts")
        cells=next(line for k,line in packed if k==node).split(";")
        results=[]
        for (entry,state),cell in zip(paired,cells,strict=True):
            if not all_genes and gene!=entry["locus"]:
                continue
            values=tuple(map(int,cell.split(",")))
            ensure(mark(values)==state,"corrupt locus state")
            n=sum(values[4:])
            results.append(dict(locus=entry["locus"],url=URL+entry["file"],sha256=entry["sha256"],
                     tips=int(entry["tips"]),state=STATE_NAMES[state],counts=dict(zip(DETAIL,values,strict=True)),
                     fractions=None if not n else {x:v/n for x,v in zip(("ab","ac","bc"),values[4:])}))
        if deletion:
            for r in results:
                r["without_locus"]=deletion[r["locus"]]
        answer["records"]=results
    return answer
