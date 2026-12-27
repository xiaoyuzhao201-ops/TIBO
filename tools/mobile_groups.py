"""Test fixed-placement hypotheses along every realized and every optimal single move."""
import argparse
from collections import Counter, defaultdict
from itertools import groupby
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE),str(HERE.parent)]
from free_ports import (initial,projection,restrict,choose,moved,Index,DATA,rows,ensure,check_file,
                        dump,PANELS,path)
from extend_roster import stores
from tibo.systematics.conditional import variants
from tibo.validate import read


class Windows:
    def __init__(self,t):
        self.t=t
        self.left={x:i for i,x in enumerate(t.pre,1)}
        self.right={v:self.left[v] for v in t.pre}
        for v in reversed(t.pre):
            for c in t.children[v]:
                self.right[v]=max(self.right[v],self.right[c])

    def region(self,ids):
        """Intersection is a clade iff its inclusive window contains 2k-1 nodes."""
        a=min(self.left[x] for x in ids)
        b=max(self.left[x] for x in ids)
        v=self.t.pre[a-1]
        while self.right[v]<b:
            v=self.t.parent[v]
        return self.left[v],self.right[v]

    def disrupted(self,a,b,tip,edge):
        if a<=self.left[tip]<=b:
            return not a<=edge<=b
        return a<edge<=b


def check_step(t,proposals,observed,label,key,step,tests):
    w=Windows(t)
    others=[(r["tip"],e) for r in tests for e in map(int,r["best"].split(",")) if e!=r["original"]]
    for k,members in proposals.items():
        ids=observed[k]
        if len(ids)<2:
            continue
        a,b=w.region(ids)
        present=b-a==2*len(ids)-2
        blocked=0
        witness=target=""
        if present:
            for tip,edge in others:
                if w.disrupted(a,b,tip,edge):
                    if not blocked:
                        witness=tip
                        target=edge
                    blocked+=1
        yield dict(id=k,fit=label,panel=key,step=step,tips=len(ids),complete=int(len(members)==len(ids)),
                   ancestor=a,last=b,observed=int(present),other_optima=len(others),disrupting=blocked,
                   tip=witness,target=target)


def audit(ports,positions,mobile,panel,label,proposals):
    _,study,n,external,nloci=PANELS[panel]
    folder=mobile/panel
    regfile=positions/(study+"-registry.tsv")
    reg=list(rows(regfile))
    link={r["unit"]:int(r["entry"]) for r in reg}
    by_name={r["sample"]:int(r["entry"]) for r in reg}
    observed={k:{link[x] for x in members if x in link} for k,members in proposals.items()}
    queries={int(r["query"]):int(r["entry"]) for r in reg if r["query"]}
    frozen=ports/panel/"tree.tsv.gz"
    init=Index(rows(frozen))
    t=initial(init,by_name,n)
    base=projection(positions,study,reg)
    start=restrict(t,base)
    summary=read(folder/"summary.json")
    ensure([summary[k] for k in ("labels","tree","inputs","panel","loci","queries","ingroup","exterior")]==
           [check_file(regfile),check_file(frozen),check_file(path(panel)/"topologies.tsv.gz"),panel,nloci,
            len(queries),n,external],"unexpected mobile input")
    scans=int(summary["scans"])
    scores=groupby(rows(folder/"scores.tsv.gz"),key=lambda r:int(r["step"]))
    history=groupby(rows(folder/"paths.tsv.gz"),key=lambda r:int(r["step"]))
    by_locus=None
    expected=summary["first"]
    count=0
    for i,r,(number,current),(s,table) in zip(range(scans),rows(folder/"summary.tsv"),history,scores,strict=True):
        status={a:int(b) for a,b in r.items()}
        ensure(i==number==s==status["step"] and status["score"]==expected,"step mismatch")
        cells=list(table)
        constant=[(x["locus"],int(x["tips"]),int(x["opportunities"]),int(x["unresolved"])) for x in cells]
        ensure(len(cells)==nloci and len(set(x[0] for x in constant))==nloci and
               (by_locus is None or by_locus==constant),"change to observable quartets")
        by_locus=constant
        ensure(sum(int(x["agree"]) for x in cells)==expected and all(
               int(x["agree"])+int(x["differ"])+int(x["unresolved"])==int(x["opportunities"]) for x in cells),
               "objective mismatch")
        target=restrict(t,base)
        tests=[]
        for q,c in zip(range(1,len(queries)+1),current,strict=True):
            item={a:(b if a=="best" or b=="" else int(b)) for a,b in c.items()}
            x=queries[q]
            edges=list(map(int,c["best"].split(",")))
            own=item["original"]
            ensure(item["query"]==q and item["tip"]==x and item["edge"]==target[x] and item["base"]==start[x],
                   "placement or label mismatch")
            ensure(1<=own<=len(t.pre) and t.pre[own-1]==t.parent[x] and item["gain"]>=0 and
                   ((own in edges)==(not item["gain"])) and item["best_edge"]==edges[0] and
                   edges==sorted(set(edges)) and all(1<=e<=len(t.pre) and t.parent[t.pre[e-1]]!=t.parent[x]
                                                     for e in edges),"invalid proposal")
            tests.append(item)
        moves,gain,positive=choose(t,tests)
        ensure(len(moves)==status["moved"]==sum(r["move"] for r in tests) and all(r["move"]==1 for r in moves)
               and gain==status["gain"] and positive==status["positive"] and
               (not gain)==(i==scans-1) and status["changed"]==sum(start[x]!=target[x] for x in queries.values())
               and status["ties"]==sum("," in r["best"] for r in tests),"change in path assignment")
        yield from check_step(t,proposals,observed,label,panel,i,tests)
        t=moved(t,moves)
        expected+=gain
        count+=len(moves)
    ensure(t.newick()+"\n"==(folder/"solution.nwk").read_text() and expected==summary["last"]
           and expected-summary["first"]==summary["gain"] and count==summary["moves"]
           and summary["changes"]==status["changed"] and summary["final_ties"]==status["ties"]
           and summary["tested"]==scans*len(queries)*(2*n-3),"endpoint differs")


def select(ext,conditional,ports,positions,mobile,out):
    prior=Index(rows(conditional/"hierarchy.tsv.gz"))
    records=list(rows(conditional/"decisions.tsv.gz"))
    cases={r["id"]:set(r["members"].split(",")) for r in records}
    reasons=defaultdict(set)
    folders=list(variants(ext,ports))
    def all_checks():
        for label,folder in folders:
            sub="" if label=="solution" else label
            for panel in PANELS:
                for x in audit(folder,positions/sub,mobile/sub,panel,label,cases):
                    if not x["observed"]:
                        reasons[x["id"]].add("mobile_crossing")
                    if x["disrupting"]:
                        reasons[x["id"]].add("optimal_move_breaks")
                    yield x
    stores(out/"checks.tsv.gz",all_checks())
    results=[]
    removed=set()
    selected=set()
    for r in records:
        k=r["id"]
        original=r["decision"]=="conditional"
        kept=original and not reasons[k]
        if original:
            (selected if kept else removed).add(k)
            ensure(cases[k]==set(prior.descendants(k)),"lost input group")
        results.append(dict(id=k,preliminary=r["decision"],failures=",".join(sorted(reasons[k])),
                            decision="conditional" if kept else "withheld"))
    stores(out/"decisions.tsv.gz",results)
    new=[]
    for v in prior.pre:
        if v in removed:
            continue
        p=prior.parent[v]
        while p in removed:
            p=prior.parent[p]
        new.append(dict(prior.records[v],parent=p))
    result=Index(new)
    ensure(result.tips==prior.tips and all(set(prior.descendants(k))==set(result.descendants(k))
           for k in result.pre if not result.records[k]["sample"]),"unexpected topology change")
    stores(out/"hierarchy.tsv.gz",new)
    report=dict(method="trajectory-veto-1",preliminary=check_file(conditional/"hierarchy.tsv.gz"),
                representatives=len(folders),proposals=len(cases),withheld_more=len(removed),
                conditional=len(selected),internal=len(new)-len(result.tips)-1,
                members=len(set().union(*(cases[k] for k in selected))),
                largest=max((len(cases[k]) for k in selected),default=0),
                largest_fan=max(map(len,result.children.values())),
                overlapping_failures=dict(sorted(Counter(x for k in removed for x in reasons[k]).items())))
    (out/"summary.json").write_text(dump(report))
    print(report)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("series",type=int,choices=(10,11))
    for item in ("extensions","conditional","ports","positions","mobile","output","verify"):
        p.add_argument("--"+item,type=Path)
    a=p.parse_args()
    name="g"+str(a.series)
    sources=[getattr(a,k) or DATA/k/name for k in ("extensions","conditional","ports","positions","mobile")]
    with TemporaryDirectory() as d:
        out=a.output or Path(d)
        if a.output:
            out.mkdir(parents=True)
        select(*sources,out)
        if not a.output:
            expected=a.verify or DATA/"screened"/name
            ensure({x.name:check_file(x) for x in expected.iterdir()}=={x.name:check_file(x) for x in out.iterdir()},
                   "mobile classification differs")
            print("verified")
