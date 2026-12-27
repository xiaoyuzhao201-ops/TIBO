"""G9. Recompute every Kew edge before any name overlay, keeping G5 immutable."""
from collections import Counter
from . import ensure,rows,tsv
from .loci import LOCI
from .materials import Materials,STUDIES
from .tree import Index
from .registry import registered_inputs

VERSION="g20261226.9"
FIXED=LOCI/"hierarchy.tsv.gz"


class LocusBackbone(Materials):
    def __init__(self,trees,keys,register,raw,archive,ensemble):
        source=trees["kew4"]
        required={k for k in source.pre if k!=source.root and source.children[k]}
        empirical={}
        eligible={source.root,*source.leaf.values()}
        for r in ensemble:
            k=r["node"]
            ensure(k in required and k not in empirical and int(r["genes"])==353,"invalid local branch")
            empirical[k]={x:r[x] for x in ("q_ab","strict_mean","strict_after_any_one","min_without_one",
                                          "pooled_q_ab","decisive","gcf")}
            if r["strict_after_any_one"]=="1":
                ensure(r["strict_mean"]=="1" and int(r["decisive"])>=2,"unstable locus majority")
                eligible.add(k)
        ensure(empirical.keys()==required,"incomplete observed edge universe")
        # No publisher-supplied support, label, family or order is read for admission.
        tree=Index(dict(id=k,parent=source.parent[k],sample=source.records[k]["sample"],
                        q1=empirical[k]["q_ab"] if k in empirical else "") for k in source.pre)
        super().__init__({**trees,"kew4":tree},keys,register,VERSION,eligible)
        self.empirical=empirical
        self.full={tree.root,*tree.leaf.values()}
        for r in self.decisions:
            k=r["node"]
            gene=empirical.get(k,{})
            majority=gene.get("strict_mean")=="1"
            conflict=any(r[s]=="conflict" for s in STUDIES[1:])
            if majority and not conflict:
                self.full.add(k)
            if r["decision"]=="no_majority" and majority:
                r["decision"]="one_locus_sensitive" if gene["strict_after_any_one"]!="" else "no_leave_one_test"
            r.update(published_q1=source.records[k].get("q1",""),decisive=gene.get("decisive",""),
                     gcf=gene.get("gcf",""),min_without_one=gene.get("min_without_one",""),
                     pooled_q_ab=gene.get("pooled_q_ab",""),conflict=int(conflict),full_retained=int(k in self.full))
        ensure(self.keep<=self.full,"stable set outside full set")
        self.mean_tree=Index(tree.contraction(self.full))
        self.summary.update(decisions=dict(Counter(r["decision"] for r in self.decisions)),
            edges=len(required),full_majority=sum(x["strict_mean"]=="1" for x in empirical.values()),
            full_no_conflict=len(self.full)-1-len(tree.tips),removed_in_stability_test=len(self.full-self.keep),
            gate="per-gene quartet mean above one half after any single decisive locus is omitted, no crossing")
        self.keys=keys

    def verify(self):
        ensure(list(rows(FIXED))==list(self.table()),"G9 hierarchy differs from frozen table")
        return True

    def majority_table(self):
        for k in self.mean_tree.pre:
            yield dict(id=self.identifiers[k],parent=self.identifiers.get(self.mean_tree.parent[k],""),
                       sample=self.sample_ids.get(self.mean_tree.records[k]["sample"],""),source=k,
                       stable=int(k in self.keep))

    def compare(self,old):
        before={r["node"]:r for r in old.decisions}
        for r in self.decisions:
            k=r["node"]
            prior=before[k]
            full=k in self.full
            stable=k in self.keep
            if (k in old.keep)==full==stable:
                continue
            yield dict(node=k,id=r["id"],tips=r["sample_count"],published_q1=r["published_q1"],
                       gene_mean=r["q1"],min_without_one=r["min_without_one"],decisive=r["decisive"],
                       g5=int(k in old.keep),full=int(full),stable=int(stable),previous=prior["decision"],
                       decision=r["decision"])


def build():
    return LocusBackbone(*registered_inputs(),rows(LOCI/"evidence.tsv.gz"))


def products(c):
    g=c.locus
    from .placement import products as placements
    yield from placements(c,"locus")
    yield "majority.tsv",tsv(g.majority_table())
    yield "majority.nwk",g.mean_tree.newick(tip_labels=g.sample_ids)
    yield "changes.tsv",tsv(g.compare(c.ena))
    yield "crossings.tsv",tsv(g.crossings)
    yield "projections.tsv",tsv(g.projections)
    yield "one-locus.tsv",tsv(r for r in g.decisions if r["full_retained"] and not r["retained"])
