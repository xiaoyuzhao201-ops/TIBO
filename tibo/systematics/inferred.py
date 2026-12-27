"""G10. Derive a conservative hierarchy from re-estimation and actual shared specimens.

Candidate branch IDs index one fitted tree. Stable IDs use the *set* of
registered samples; equal sets need not have the same incident sides.
"""
from collections import Counter
from . import DATA,rows,tsv,ensure
from .tree import Index
from .compare import Crossings,overlap
from .registry import registered_inputs
from .materials import Materials,STUDIES
from .genetic import match

VERSION="g20261226.10"
DIR=DATA/"inference"
SCORES=DIR/"scores"
FIXED=DIR/"hierarchy.tsv.gz"
STARTS=("guided","average","nj")


def numeric():
    return Index(rows(SCORES/"candidate.tsv.gz"))


def criteria(t):
    keys=[k for k in t.pre if k!=t.root and t.children[k]]
    evidence=rows(SCORES/"evidence.tsv.gz")
    deletions=rows(DIR/"omissions/branches.tsv.gz")
    alternatives=iter(rows(SCORES/"starts.tsv.gz"))
    trials={k:[] for k in keys}
    for seed in STARTS:
        for k in keys:
            other=next(alternatives)
            ensure((other["start"],other["node"])==(seed,k),"misaligned search branch")
            ensure(bool(other["edge"])==bool(other["cells_sha256"]),"unlocated search result")
            trials[k].append(other)
    ensure(next(alternatives,None) is None,"excess search rows")
    for k,r,d in zip(keys,evidence,deletions,strict=True):
        ensure(k==r["node"]==d["node"] and t.records[k]["q1"]==r["q_ab"] and int(r["genes"])==353,
               "inconsistent fitted branch score")
        tests=d["loo"]
        ensure(len(tests)==353 and set(tests)<=set("FC-") and
               [tests.count(s) for s in "FC-"]==[int(d[x]) for x in ("forced","conditional","absent")],
               "invalid leave-one-out results")
        group=trials.pop(k)
        present=sum(bool(x["edge"]) for x in group)
        robust=sum(x["strict_after_any_one"]=="1" for x in group)
        stable=r["strict_after_any_one"]=="1"
        if not stable:
            outcome=("one_locus_sensitive" if r["strict_mean"]=="1" else "no_majority")
            if int(r["decisive"])<=1:
                outcome="no_leave_one_test"
        elif present!=len(STARTS):
            outcome="start_sensitive"
        elif robust!=len(STARTS):
            outcome="neighbour_sensitive"
        elif d["forced"]!="353":
            outcome="global_omission_sensitive"
        else:
            outcome="candidate"
        yield k,dict(local_gate=outcome,decisive=r["decisive"],ab=r["ab"],gcf=r["gcf"],
                 pooled_q_ab=r["pooled_q_ab"],min_without_one=r["min_without_one"],
                 starts=present,matching_sides=sum(x["same_arms"]=="1" for x in group),
                 passing_starts=robust,forced=d["forced"],conditional=d["conditional"],
                 absent=d["absent"],halves=d["halves"],tenths=d["tenths"])


class Inferred(Materials):
    def __init__(self,trees,keys,register,literal,archive):
        raw=trees["kew4"]
        self.raw=raw
        scores=dict(criteria(raw))
        eligible={raw.root,*raw.leaf.values(),*(k for k,v in scores.items() if v["local_gate"]=="candidate")}
        super().__init__(trees,keys,register,VERSION,eligible)
        self.keys=keys
        # Avoid dating a clade using an inferred identifier alias alone.
        direct=match(literal["kew4"],literal["nuclear"],complete=True)
        self.dated_pairs={}
        other=trees["nuclear"]
        for k,j in self.exact["nuclear"].items():
            subset=raw.descendants(k)
            if all(direct.get(s)==self.complete["nuclear"][s] for s in subset):
                self.dated_pairs[k]=j
        blank=dict.fromkeys(next(iter(scores.values())),"")
        for r in self.decisions:
            k=r["node"]
            test=scores.get(k,blank)
            if r["decision"] in ("no_majority","unmeasured"):
                r["decision"]=test["local_gate"]
            r.update(**test,conflict=int(any(r[s]=="conflict" for s in STUDIES[1:])))
        chosen=[r for r in self.decisions if r["retained"] and r["local_gate"]]
        self.summary.update(decisions=dict(Counter(r["decision"] for r in self.decisions)),
            candidate_internal=len(scores),before_peer_screen=len(eligible)-1-len(raw.tips),
            retained_nonroot=len(chosen),
            local_gates=dict(Counter(x["local_gate"] for x in scores.values())),
            pooled_minority=sum(float(r["pooled_q_ab"])<=.5 for r in chosen),
            gcf_majority=sum(float(r["gcf"])>.5 for r in chosen),
            no_complete_split=sum(int(r["ab"])==0 for r in chosen),
            fewer_than_20=sum(int(r["decisive"])<20 for r in chosen),
            all_tenths=sum(r["tenths"]=="F"*10 for r in chosen),
            both_halves=sum(r["halves"]=="FF" for r in chosen),
            gate="all four candidate neighbourhoods retain a gene-mean majority after any one deletion, "
                 "the whole split is forced after all 353 deletions in the fixed search space, "
                 "and no registered-material crossing in the three nuclear peers")

    def verify(self):
        ensure(list(rows(FIXED))==list(self.table()),"changed inferred backbone")
        return True

    def contrast(self,old):
        left={r["id"]:r for r in self.decisions}
        right={r["id"]:r for r in old.decisions}
        for uid in sorted(left.keys()|right.keys()):
            a,b=left.get(uid,{}),right.get(uid,{})
            if (a or b)["decision"] in ("root","sample"):
                continue
            yield dict(id=uid,tips=(a or b)["sample_count"],fitted=a.get("node",""),published=b.get("node",""),
                       g10=a.get("decision","absent"),g9=b.get("decision","absent"),
                       keep_g10=int(bool(a.get("retained"))),keep_g9=int(bool(b.get("retained"))),
                       q_fitted=a.get("q1",""),q_published_recount=b.get("q1",""))

    def name_audit(self,c):
        """Record, without filtering, crossings under a taxonomic-name projection."""
        for name in ("nuclear","plastid","chen","onekp"):
            a,b=overlap(c.samples["kew4"],c.samples[name],"strict")
            left=self.tree.projected_splits(a)
            right=c.trees[name].projected_splits(b)
            index=Crossings(right)
            decisions={r["node"]:r["decision"] for r in self.decisions}
            for cluster,path in left.items():
                conflicts=index.conflicts(cluster)
                if not conflicts:
                    continue
                other=next(iter(conflicts))
                for k in path:
                    yield dict(node=k,id=self.identifiers[k],source_tips=self.tree.n(k),
                        source_q1=self.raw.records[k]["q1"],identifier_status=decisions[k],peer=name,
                        opposing=",".join(conflicts[other]),shared=min(cluster&other),
                        kew_only=min(cluster-other),peer_only=min(other-cluster))


def build():
    return Inferred(*registered_inputs(numeric()))


def products(c):
    from .placement import products as placements
    g=c.inferred
    yield from placements(c,"inferred")
    yield "material-links.tsv",tsv(g.pairs)
    yield "crossings.tsv",tsv(g.crossings)
    yield "projections.tsv",tsv(g.projections)
    yield "changes.tsv",tsv(g.contrast(c.locus))
    yield "candidate.tsv",tsv(dict(id=r["node"],tibo_id=r["id"],parent=r["parent"],
        sample=g.raw.records[r["node"]]["sample"],q1=r["q1"],decision=r["decision"]) for r in g.decisions)
    yield "candidate.nwk",g.raw.newick(tip_labels=g.sample_ids)
    yield "novel.tsv",tsv(r for r in g.contrast(c.locus) if r["keep_g10"] and not r["published"])
