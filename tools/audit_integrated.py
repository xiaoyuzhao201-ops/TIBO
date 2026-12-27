"""Read the generated index via public query functions. Require real evidence for each example."""
from pathlib import Path
import argparse,sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from tibo.systematics import ensure
from tibo.systematics.query import open_index
from tibo.systematics.integrated import BASES,VIEWS,BUNDLES,JOINT_BASES
from tibo.systematics.domain_query import integrated,placements,tree_query


def rejects(fn):
    try:
        fn()
    except ValueError:
        return
    raise AssertionError("invalid query was accepted")


def audit(q,basis):
    def test(*ids,**kw):
        return integrated(q,basis,ids,**kw)
    strict=tree_query(q,basis,"strict")
    ordinary=set(strict.pre)
    for mode in VIEWS:
        args={} if mode=="strict" else {"bundled":BUNDLES[mode]} if mode in BUNDLES else {mode:True}
        tree=tree_query(q,basis,mode)
        ensure(ordinary<=set(tree.pre) and all(set(tree.descendants(k))==set(strict.descendants(k))
                   for k in strict.pre),"strict clade lost")
        branch=test("root",offset=22728,members=True,limit=1,**args)
        ensure(branch["matches"]==len(tree.tips)==22729 and branch["additional"]==0
               and branch["page"]["items"][0]["id"]==tree.tips[-1] and branch["model"]==mode,
               "wrong root membership")
        ensure(branch["evidence"]["occurrences"]=="30770","incomplete occurrence detail")
        if mode!="strict" and set(tree.pre)-ordinary:
            node=next(k for k in tree.pre if k not in ordinary)
            record=test(node,members=True,newick=True,**args)
            ensure(record["page"]["total"]==tree.n(node) and record["newick"].rstrip().endswith(";")
                   and record["newick"].count("tbu")==tree.n(node),"wrong subgroup export")
            rejects(lambda:test(node))
            if mode=="conditional":
                ensure(record["node"]["kind"]=="supplemental" and
                       record["evidence"]["trajectory_tests"] and not record["evidence"]["trajectory_failures"],
                       "missing terminal checks")
        if mode in BUNDLES:
            candidate=next((k for k in tree.pre if tree.records[k]["kind"]=="co_insertion"),None)
            if candidate:
                proof=test(candidate,**args)["evidence"]["dependence"]
                ensure(proof["components"] and int(proof["minimum"])>=1,"missing co-insertion condition")
                case=proof["components"][0][0]
                info=test(case,**args)["evidence"]
                ensure(info["common_edges"] and info["impact"]["id"]==case,"missing inverse dependence")
                limit=placements(q,basis,candidate,**args)
                ensure(limit["tests"] and any(x["id"]==candidate for x in limit["candidates"]),
                       "missing group under conditional placement")
        print(basis,mode,len(tree.pre)-len(tree.tips)-1,"internal, root degree",len(tree.children[tree.root]),flush=True)

    if basis in JOINT_BASES:
        from tibo.systematics.joint_review import overview,history
        from argparse import Namespace
        stats=overview(q,basis)["report"]
        trial=test("root",jointfit=True)
        ensure(trial["matches"]==22729 and trial["evidence"]["occurrences"]=="30770" and
               trial["evidence"]["decision"]["decision"]=="root" and stats["groups"]==7149,"joint root")
        refuted=test("tbg3fb9e3bca1556d6fcae0",jointfit=True)
        ensure(len(refuted["evidence"]["witnesses"])==4 and refuted["evidence"]["prior"]["result"]=="refuted",
               "missing contradicting triples")
        ensure(test("s18639",jointfit=True)["placement"]["fixed"] is False and
               test("k4-s00100",jointfit=True)["placement"]["fixed"],"joint fixed or supplemental")
        ensure(test("泽泻目",jointfit=True)["matches"]==388,"focal joint register")
        opts=dict(field="marine",scope="all",ordered=False,root="0",audit=None,case="forward-pooled",ratio="9")
        items=history(q,Namespace(**opts))["cases"][opts["case"]]
        ensure(len(items)==1 and items[0]["pairs"]=="1/11 2/2","joint cost breakpoint")
        opts.update(field="author_form",root="free",ratio=None)
        items=history(q,Namespace(**opts))["cases"][opts["case"]]
        ensure(len(items)==3 and all(x["entries"]=="2" for x in items),"wrong four-state entries")
        print(basis,"joint assembly, placement records, conflicts and histories OK",flush=True)
    first=test("泽泻目",members=True,limit=7)
    other=test("Alismatales",members=True,limit=7,offset=6)
    ensure(first["reference_test"]==other["reference_test"] and first["matches"]==388 and
           first["page"]["items"][-1]==other["page"]["items"][0],"paging/alias drift")
    naming=test("Myodocarpaceae")
    ensure(naming["reference_test"]["status"]=="no_unanimous_label" and "node" not in naming
           and naming["excluded_labels"]["n"]==1,"unknown label treated as negative")
    left=test("s03957")
    right=test("k4-s06578")
    both=test("s03957","k4-s06578")
    ensure(left["node"]["id"]!=right["node"]["id"] and both["matches"]==2 and
           both["node"]["id"]==test("Tetracarpaeaceae")["node"]["id"],"false coidentification")
    if basis=="g10":
        ensure(first["reference_test"]["status"]=="unresolved" and both["additional"]==153 and
               test("四心木科")["sensitivity"][0]["minimum"]==149,"G10 wrong displayed label test")
        marine=placements(q,basis,"i10-n00092",unit="1kp-BYQM")
        b=marine["limits"]["D"]
        ensure(b["must"]["total"]==9 and b["optional"]["total"]==2 and
               marine["tests"][0]["anchor_tips"]==25,"G10 wrong placement bounds")
        ensure(marine["limits"]==placements(q,basis,marine["anchor"]["anchor_id"])["limits"],
               "placement alias")
    sample="c22-limn2cly19018"
    ind=test(sample,newick=True)
    fits=placements(q,basis,sample,limit=2)["fits"]
    ensure(ind["matches"]==1 and ind["node"]["id"]==ind["unit"]["unit"] and ind["newick"].rstrip().endswith(";")
           and len(fits)==len(q.info["integrated"][basis]["anchors"]["representatives"])
           and all(r["total"]>=len(r["positions"]) and r["panels"] for r in fits),"individual lookup")
    for t in fits:
        for panel in t["panels"]:
            ensure(panel["node"] and panel["relocations"] and panel["evidence"]["unit"]==ind["unit"]["unit"],
                   "missing provenance")
    rejects(lambda:test("tbg_NOT_PRESENT"))
    rejects(lambda:placements(q,basis,"root",unit="k4-s06578"))
    rejects(lambda:placements(q,basis,sample,variant="absent"))
    print(basis,"queries OK",flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--basis",action="append",choices=BASES)
    a=p.parse_args()
    with open_index() as q:
        for name in a.basis or BASES:
            audit(q,name)
