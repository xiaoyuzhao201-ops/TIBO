"""Compare public nuclear topology statistics to six-significant-digit source labels."""
from collections import Counter
from math import floor, log10
from . import DATA, ensure, rows, tsv, dump
from .loci import LOCI, FOCAL, sides
from .tree import Index


def rounded(got,label):
    """Same value printed at six significant digits, including half-step ties."""
    a=float(got)
    b=float(label)
    if a==0 or b==0:
        return a==b
    return abs(a-b)<=(.5+1e-8)*10**(floor(log10(a))-5)


def agreement(edge,source):
    """Use both f and q and explicitly consider a local orientation reversal."""
    if not all(source[x] for x in ("q1","q2","q3","f1","f2","f3")):
        return "unlabelled"
    if not int(edge["decisive"]):
        return "undecidable"
    def match(i,code):
        return all(rounded(edge[k+"_"+code],source[k+i]) for k in ("f","q"))
    if not match("1","ab"):
        return "primary_mismatch"
    order1=match("2","ac") and match("3","bc")
    order2=match("2","bc") and match("3","ac")
    return ("either" if order1 and order2 else "q2_ac" if order1 else
            "q2_bc" if order2 else "alternatives_mismatch")


def contrast(edge,source):
    n=int(edge["decisive"])
    flag=agreement(edge,source)
    f=sum(float(source[k]) for k in ("f1","f2","f3")) if source["f1"] else None
    return dict(original_q1=source["q1"],original_q2=source["q2"],original_q3=source["q3"],
        f_total_delta=format(f-n,".10g") if f is not None else "",
        q1_delta=format(float(edge["q_ab"])-float(source["q1"]),".10g") if n and source["q1"] else "",
        published_match=flag)


def records(ena,loc=LOCI):
    t=Index(rows(DATA/"kew4/kew4.tsv.gz"))
    decisions={r["node"]:r for r in rows(ena/"branches.tsv") if r["decision"] not in ("root","sample")}
    stable={r["node"]:r for r in rows(ena.parent/"locus"/"branches.tsv")}
    nodes=(k for k in t.pre if k!=t.root and t.children[k])
    for k,r in zip(nodes,rows(loc/"evidence.tsv.gz"),strict=True):
        ensure(k==r["node"],"unmatched reference branch")
        a,b,c,p=sides(t,k)
        g=decisions[k]
        stable_row=stable[k]
        same=agreement(r,t.records[k])
        up=agreement(r,t.records[p]) if same in ("primary_mismatch","unlabelled") else ""
        ensure(stable_row["q1"]==r["q_ab"],"locus hierarchy and per-edge score drift")
        yield dict(node=k,id=g["id"],a=a,b=b,c=c,outside=p,
            total_a=t.n(a),total_b=t.n(b),total_c=t.n(c),total_d=20485-t.n(p),
            g5_decision=g["decision"],g5_retained=g["retained"],
            g9_decision=stable_row["decision"],g9_retained=stable_row["retained"],
            g9_full_retained=stable_row["full_retained"],peer_crossing=stable_row["conflict"],parent_match=up,
            **{key:x for key,x in r.items() if key not in ("node","states")},**contrast(r,t.records[k]))


def statistics(edges):
    items=list(edges)
    tally=Counter()
    for e in items:
        n=int(e["decisive"])
        g5=e["g5_retained"]=="1"
        g9=e["g9_retained"]=="1"
        if not n:
            tally["no_information"]+=1
            continue
        majority=e["strict_mean"]=="1"
        pooled=2*int(e["quartets_ab"])>sum(int(e[x]) for x in ("quartets_ab","quartets_ac","quartets_bc"))
        robust=e["strict_after_any_one"]=="1"
        top=float(e["q_ab"])>max(float(e["q_ac"]),float(e["q_bc"]))
        full=int(e["ab"])*2>n
        tally["g9"]+=g9
        tally["g9_full"]+=e["g9_full_retained"]=="1"
        tally["g9_no_full_split"]+=g9 and not int(e["ab"])
        tally["g9_under_20"]+=g9 and n<20
        tally["g9_pooled_not_majority"]+=g9 and not pooled
        tally["g9_gcf_majority"]+=g9 and full
        tally["g5"]+=g5
        tally["mean_majority"]+=majority
        tally["pooled_majority"]+=pooled
        tally["mean_only"]+=majority and not pooled
        tally["pooled_only"]+=pooled and not majority
        tally["no_full_split"]+=not int(e["ab"])
        tally["no_full_resolution"]+=int(e["other"])==n
        tally["no_full_g5"]+=g5 and not int(e["ab"])
        tally["gcf_majority"]+=full
        tally["g5_gcf_majority"]+=full and g5
        tally["g5_low_support"]+=g5 and not majority
        tally["g5_pooled_not_majority"]+=g5 and not pooled
        tally["g5_unstable"]+=g5 and majority and not robust
        tally["g5_stable"]+=g5 and robust
        tally["stable"]+=robust
        tally["g5_no_top"]+=g5 and not top
        tally["raw_q1_different_side"]+=bool(e["original_q1"]) and (float(e["original_q1"])>.5)!=majority
        tally["g5_small"]+=g5 and n<20
        tally["primary_leads"]+=top
        tally["primary_below_third"]+=float(e["q_ab"])<1/3
    return dict(edges=len(items),tally=dict(sorted(tally.items())),
        match=dict(sorted(Counter(e["published_match"] for e in items).items())),
        min_decisive=min(int(e["decisive"]) for e in items),max_decisive=max(int(e["decisive"]) for e in items),
        states={k:sum(int(r[k]) for r in items) for k in ("genes","decisive","ab","ac","bc","other")},
        quartets=sum(int(r["quartets_"+k]) for r in items for k in ("ab","ac","bc")))


def publication(ena):
    data=list(records(ena))
    from ..locus_science import ROOT_PATH
    contexts=[r for r in data if r["parent_match"]]
    ensure(tuple(r["node"] for r in contexts)==ROOT_PATH and
           all(r["parent_match"] in ("q2_ac","q2_bc") for r in contexts),"unexpected root-path comparison")
    yield "loci/root-path.tsv",tsv(contexts)
    yield "loci/one-locus.tsv",tsv(r for r in data if r["g9_full_retained"]=="1" and r["g9_retained"]=="0")
    yield "loci/summary.json",dump(statistics(data))
    yield "loci/branches.tsv",tsv(data)
    yield "loci/focus.tsv",tsv(r for r in data if r["node"] in FOCAL)
    yield "loci/sensitivity.tsv",tsv(r for r in data if r["g5_retained"]=="1" and
                                    r["strict_after_any_one"]!="1")
    yield "loci/differences.tsv",tsv(r for r in data if r["published_match"] not in ("q2_ac","q2_bc","either"))
