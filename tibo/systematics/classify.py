"""Derive a conservative, rank-free hierarchy without using APG ranks to draw any edge."""
from collections import Counter, defaultdict
from itertools import combinations
from . import GEN,REF,DATA,rows,ensure
from .names import Names
from .reference import Reference
from .reuse import link_runs, pairs
from .tree import Index
from .compare import study, signature, overlap, compare, consensus, witness, Crossings, group_audit, alismatales

STUDIES=("nuclear","plastid","chen","onekp")
RELEASE="g20261226.1"
EXPANDED="g20261226.2"


class Classification:
    def __init__(self, backbone="nuclear"):
        ensure(backbone in ("kew4","nuclear"),"unknown genetic anchor")
        self.anchor=backbone
        self.studies=(("kew4",)+STUDIES) if backbone=="kew4" else STUDIES
        self.probes=list(self.studies[1:])+(["run_nuclear","run_chen"] if backbone=="kew4" else [])
        self.release=EXPANDED if backbone=="kew4" else RELEASE
        self.ref=Reference()
        self.names=Names(self.ref,expanded=backbone=="kew4")
        self.trees={}
        self.samples={}
        self.audit=[]
        self.summary={}
        self.reuse=[]
        self.run_links=[]
        self.branch_tests=defaultdict(dict)
        self.alignments=[]
        self.cp_veto={}
        self.alternative_veto=defaultdict(set)
        self.consensuses={}
        self.conflicts=[]
        self.comparisons=[]
        self.links=[]
        self.triples={}
        self._load()
        self._compare()
        self._derive()
        self.genetic=self.core=self.ena=self.synthesis=self.balanced=self.locus=None
        if self.anchor=="kew4":
            self._attach_genetic()

    def _attach_genetic(self):
        """Build a second classification with all taxonomic columns excluded, then label it."""
        from .genetic import Genetic,inputs
        g=self.genetic=Genetic(*inputs())
        ensure(g.keep==self.majority-self.alternative_veto["runs"] and g.identifiers==self.identifiers,
               "name-free projection disagrees with joint audit")
        from .materials import Materials,inputs as all_identifiers
        from .registry import Registered,registered_inputs
        self.core=Materials(*all_identifiers())
        self.ena=Registered(*registered_inputs())
        ensure(set(self.tibo.pre)<=self.ena.keep<=self.core.keep,"unexpected split change in G5")
        from .synthesis import Synthesis
        self.synthesis=Synthesis(self.ena,self.trees)
        from .balanced import Balanced
        self.balanced=Balanced(self.ena,self.trees,self.synthesis)
        from .locus_backbone import build as empirical
        self.locus=empirical()
        ensure(self.locus.links==self.ena.links,"changed comparison material in G9")
        from .inferred import build as fitted
        from types import SimpleNamespace
        self.inferred=fitted()
        ensure(self.inferred.links==self.ena.links,"changed comparison material in G10")
        raw=self.inferred.raw
        self.candidate=SimpleNamespace(tree=raw,identifiers=self.inferred.identifiers)
        self.summary["candidate"]=dict(samples=len(raw.tips),nodes=len(raw.pre),internal=len(raw.pre)-len(raw.tips))
        self.audit_labels("candidate",raw,self.samples[self.anchor])
        self.candidate_records=list(self._classification("candidate"))
        # Labels for the derived groups are applied only after all treatments.
        for name,version,note in (("genetic","g3","Run identifiers"),
                                  ("core","g4","Direct identifiers"),
                                  ("ena","g5","Direct identifiers with archive aliases"),
                                  ("synthesis","g6","Intersection of four conditional Kew projections"),
                                  ("balanced","g7","Intersection of eight Kew projections"),
                                  ("locus","g9","Recomputed local splits, stable to a single-locus omission"),
                                  ("inferred","g10","Gene-tree search with local and global omission tests")):
            group=getattr(self,name)
            if name=="inferred":
                ensure(all(group.identifiers[group.tree.leaf[s]]==v["id"] for s,v in self.samples[self.anchor].items()),
                       "changed inferred sample identities")
            else:
                ensure(all(group.identifiers[k]==v for k,v in self.identifiers.items()),"changed identifier namespace")
            self.audit_labels(name,group.tree,self.samples[self.anchor])
            focal=self.triples[name]=alismatales(group.tree,self.samples[self.anchor])
            for part in focal.get("groups",{}).values():
                part["source_support"]={}
            focal["note"]=note+". No support transferred."
            self.summary[name]=group.summary
            records=list(self._classification(name))
            setattr(self,version+"_records",records)
            setattr(self,version+"_index",Index(records))

    def edition(self,study):
        version={"genetic":"g3","core":"g4","ena":"g5","synthesis":"g6","balanced":"g7","locus":"g9","inferred":"g10"}[study]
        return getattr(self,version+"_records"),getattr(self,version+"_index")

    def _load(self):
        registry=list(rows(GEN/"registry.tsv.gz"))
        if self.anchor=="kew4":
            registry.extend(rows(DATA/"reference"/"registry4.tsv.gz"))
        bindings={(r["study"],r["sample"]):r["id"] for r in registry}
        ensure(len(bindings)==len(registry)==len(set(bindings.values())),"ambiguous internal sample ID")
        reviews={r["sample"]:r for r in rows(REF/"check_samples.tsv")}
        if self.anchor=="kew4":
            reviews.update({r["sample"]:r for r in rows(DATA/"reference"/"review.tsv")})
        for label in self.studies:
            tree,metadata=study(label)
            ensure(label+"_samples.tsv.gz" in self.names.meta["sampling_inputs"],"missing WCVP scope")
            for k,r in metadata.items():
                r.update(self.names.classify(r),id=bindings.pop((label,k)))
                r["review_flag"]=reviews.pop(k,{}).get("issue",r.get("review_flag",""))
            self.trees[label],self.samples[label]=tree,metadata
            self.triples[label]=alismatales(tree,metadata)
            self.audit_labels(label,tree,metadata)
            self.summary[label]=dict(samples=len(metadata),nodes=len(tree.pre),
                source_titles=len({r['scientific_name'] for r in metadata.values() if r['scientific_name']}),
                matches=dict(Counter(r["match"] for r in metadata.values())),
                name_conflicts=sum(r["ref_discordance"] for r in metadata.values()),
                flagged=sum(bool(r.get("possible_issues") or r.get("review_flag")) for r in metadata.values()))
        ensure(not reviews,"unmatched review flags")
        ensure(not bindings,"untracked retired samples in the current register")
        for k,r in self.samples["nuclear"].items():
            if r["source"]!="OneKP":
                continue
            key="1kp-"+r["accession"]
            peer=self.samples["onekp"].get(key)
            if peer is not None:
                self.reuse.append(dict(left=k,right=key,source_code=r["accession"],
                    left_name=r["scientific_name"],right_name=peer["scientific_name"],
                    same_name=int(r["scientific_name"]==peer["scientific_name"])))
        ensure(self.reuse,"missing OneKP source overlap")

    def audit_labels(self,label,tree,metadata):
        for field in ("order","family","genus","ref_order","ref_family","ref_clade"):
            for result in group_audit(tree,metadata,self.ref,field):
                self.audit.append(dict(study=label,**result))

    def _compare(self):
        for l,r in combinations(self.studies,2):
            paired=l=="kew4" and r in ("nuclear","chen")
            if paired or (self.anchor=="kew4" and l=="nuclear" and r=="chen"):
                self.run_links.extend(dict(pair=l+"-"+r,**x) for x in pairs(self.samples[l],self.samples[r]))
            for mode in (("strict","printed","synonyms","runs","reviewed_runs") if paired
                         else ("strict","printed","synonyms")):
                raw_mode=mode in ("runs","reviewed_runs")
                study_pair=l+"-"+r+("-runs" if raw_mode else "")
                key=("run_" if raw_mode else "")+r
                if raw_mode:
                    a,b=link_runs(self.samples[l],self.samples[r],exclude_flags=mode=="reviewed_runs")
                else:
                    a,b=overlap(self.samples[l],self.samples[r],mode)
                if len(a)<3:
                    self.comparisons.append(dict(pair=study_pair,mode=mode,shared_tips=len(a)))
                    continue
                totals,x,y=compare(self.trees[l],self.trees[r],a,b)
                self.comparisons.append(dict(pair=study_pair,mode=mode,**totals))
                if mode not in ("strict","runs"):
                    if l==self.anchor:
                        index=Crossings(y)
                        for cluster,chain in x.items():
                            if next(index.matches(cluster),None) is not None:
                                self.alternative_veto[mode].update(chain)
                    continue
                src={v:k for k,v in a.items()}
                dst={v:k for k,v in b.items()}
                if raw_mode:
                    names={run:run for run in src}
                else:
                    names={wid:self.names.by_id[wid]["taxon_name"] for wid in src}
                    for wid in sorted(src):
                        self.links.append(dict(pair=study_pair,wcvp=wid,latin=names[wid],left=src[wid],right=dst[wid]))
                joint=Index(consensus(x,y,src,names))
                ensure(len(joint.pre)==1+len(names)+totals["common"],"consensus count")
                self.consensuses[study_pair]=(joint,names)
                self.triples[study_pair]={
                    l:alismatales(self.trees[l],self.samples[l],a),
                    r:alismatales(self.trees[r],self.samples[r],b)}
                for side,first,second in ((l,x,y),(r,y,x)):
                    index=Crossings(second)
                    for cluster,chain in first.items():
                        counter=index.conflicts(cluster)
                        crossing=witness(cluster,counter)
                        state = ("shared" if cluster in second else "conflict" if crossing else "unresolved")
                        if side==self.anchor:
                            peer=second.get(cluster,[])
                            if crossing:
                                self.alternative_veto[mode].update(chain)
                            opposed=list(counter.values())
                            raw=[u for path in opposed for u in path]
                            bps=[float(self.trees[r].records[v]["BP"]) for v in raw
                                 if r=="plastid" and self.trees[r].records[v].get("BP") not in ("",None,"NA")]
                            for k in chain:
                                self.branch_tests[k][key] = state
                                if r=="plastid" and crossing:
                                    self.cp_veto[k]=dict(node=k,matched=len(cluster),nuclear_path=len(chain),
                                        opposing_clusters=len(opposed),opposing_nodes=len(raw),annotated=len(bps),
                                        min_BP=min(bps,default=None),max_BP=max(bps,default=None),
                                        opposing=",".join(raw))
                                self.alignments.append(dict(node=k,other_study=key,projection=state,
                                    matched=len(cluster),source_tips=self.trees[l].n(k),nuclear_path=len(chain),
                                    equal_path=len(peer),other_nodes=",".join(peer),
                                    opposing_clusters=len(opposed),opposing_nodes=len(raw)))
                        if crossing:
                            self.conflicts.append(dict(pair=study_pair,side=side,cluster=signature(cluster),
                                nodes=",".join(chain),other=",".join(crossing["other"]),
                                both=names[crossing["also"]],this_only=names[crossing["inside"]],
                                other_only=names[crossing["outside"]]))

    def _derive(self):
        base=self.trees[self.anchor]
        samples=self.samples[self.anchor]
        majority=base.screen()
        blocks={k for k,v in self.branch_tests.items() if "conflict" in v.values()}
        keep=majority-blocks
        self.tibo=Index(base.contraction(keep))
        self.blocked=blocks
        ensure(self.alternative_veto["strict"]|self.alternative_veto["runs"]==blocks,"different conflict tests disagree")
        self.majority=majority
        self.audit_labels("tibo",self.tibo,samples)
        self.triples["tibo"]=alismatales(self.tibo,samples)
        self.triples["tibo"]["note"]="Pruned resolution. Values are available only on source-tree edges."
        for g in self.triples["tibo"].get("groups",{}).values():
            g["source_support"]={}
        self.identifiers={}
        self.decisions=[]
        for key in base.pre:
            states=self.branch_tests.get(key,{})
            if not base.children[key]:
                tid=samples[base.records[key]["sample"]]["id"]
                decision="sample"
            else:
                tid="tbc"+signature(samples[s]["id"] for s in base.descendants(key))
                if key==base.root:
                    decision="root"
                elif not base.records[key].get("q1"):
                    decision="unmeasured"
                elif key not in majority:
                    decision="no_majority"
                elif key in blocks:
                    decision="crossing"
                elif "shared" in states.values():
                    decision="retained_shared"
                else:
                    decision="retained_local"
            self.identifiers[key]=tid
            self.decisions.append(dict(id=tid,node=key,parent=base.parent[key],sample_count=base.n(key),
                decision=decision,retained=int(key in keep),
                **{study:states.get(study,"unassessed") for study in self.probes},
                **{k:base.records[key].get(k,"") for k in ("q1","q2","q3","pp1","EN")}))
        ensure(len(set(self.identifiers.values()))==len(base.pre),"reused cluster identity")
        ensure(self.tibo.tips==base.tips and all(self.tibo.bounds[k]==base.bounds[k] for k in self.tibo.pre),
               "contraction invented a cluster")
        self.classification=list(self._classification())
        self.hierarchy=Index(self.classification)
        self.summary["tibo"]=dict(samples=len(self.tibo.tips),nodes=len(self.tibo.pre),
                internal=len(self.tibo.pre)-len(self.tibo.tips),polytomies=sum(len(v)>2 for v in self.tibo.children.values()),
                largest_fan=max(map(len,self.tibo.children.values())),decisions=dict(Counter(r["decision"] for r in self.decisions)),
                conflicting_in_any=len(blocks),reuse_1kp=len(self.reuse),
                reuse_same_printed_name=sum(x["same_name"] for x in self.reuse))

    def _classification(self,study="tibo"):
        t=self.tibo if study=="tibo" else getattr(self,study).tree
        raw=self.samples[self.anchor]
        identifiers=self.identifiers if study=="tibo" else getattr(self,study).identifiers
        exact=defaultdict(list)
        for row in self.audit:
            if row["study"]==study and row["status"]=="clade" and row["field"] in ("ref_order","ref_family","ref_clade","genus"):
                exact[row["mrca"]].append(row["label"])
        for k in t.pre:
            s=t.records[k]["sample"]
            labels=exact.get(k,[])
            title=raw[s]["scientific_name"] if s else " | ".join(labels)
            yield dict(id=identifiers[k],parent=identifiers.get(t.parent[k],""),
                sample=raw[s]["id"] if s else "",source_node=k,tips=t.n(k),children=len(t.children[k]),
                lookup=title,zh=" | ".join(z for l in labels for z in self.ref.labels.get(l,[])))

    def verified_hierarchy(self):
        """Refuse to publish a mutable reconstruction under a previously frozen ID."""
        if self.genetic:
            self.genetic.verify()
            self.core.verify()
            self.ena.verify()
            self.synthesis.verify()
            self.balanced.verify()
            self.locus.verify()
            self.inferred.verify()
        folder=GEN if self.anchor=="nuclear" else DATA/"reference"
        tag="primary" if self.anchor=="nuclear" else "expanded"
        fixed=list(rows(folder/f"{tag}.tsv.gz"))
        ensure(fixed==[dict(id=x["id"],parent=x["parent"],sample=x["sample"],source=x["source_node"])
                       for x in self.classification],"frozen hierarchy differs")
        material=list(rows(folder/f"{tag}_material.tsv.gz"))
        ensure(material==[dict(sample=r["id"],scientific_name=r["scientific_name"],source=r["sample"])
                          for r in self.samples[self.anchor].values()],"frozen material differs")
        return True

    def sensitivities(self):
        base=self.trees[self.anchor]
        for minimum in (1/3,0.4,0.5,2/3):
            for pp in (None,0.95):
                gates=base.screen(minimum,pp)
                for contrasts in ([],["plastid"],[p for p in self.studies[1:] if p!="plastid"],list(self.probes)):
                    veto={k for k,v in self.branch_tests.items() if any(v.get(c)=="conflict" for c in contrasts)}
                    yield dict(q1_strictly_above=minimum,pp1_at_least=pp,check=",".join(contrasts) or "none",
                               nonroot_internal=len(gates-veto)-len(base.tips)-1,crossing_held_out=len(gates&veto))

    def veto_table(self):
        for key,row in self.cp_veto.items():
            other=[s for s,v in self.branch_tests[key].items() if s!="plastid" and v=="conflict"]
            yield dict(**row,majority=int(key in self.majority),other_blockers=",".join(other),
                       id=self.identifiers[key])

    def rules(self):
        """Sensitivity only. BP is a property of conflicting source edges, never an induced support."""
        baseline=self.blocked & self.majority
        n=len(self.majority)-1-len(self.tibo.tips)
        def scenario(mode,threshold,held):
            return dict(linkage=mode,require_opposing_plastid_BP=threshold,nonroot_internal=n-len(held),
                        excluded=len(held),restored_vs_default=len(baseline-held),newly_excluded=len(held-baseline))
        joint="strict+runs" if self.anchor=="kew4" else "strict"
        modes=("strict","printed","synonyms","runs","reviewed_runs") if self.anchor=="kew4" else ("strict","printed","synonyms")
        for mode in modes:
            yield scenario(mode,"any",self.alternative_veto[mode]&self.majority)
        if self.anchor=="kew4":
            yield scenario(joint,"any",baseline)
        for threshold in (50,70,80,90,95,100):
            # Retain vetoes of unspecified strength and any additional nuclear veto.
            relaxed={r["node"] for r in self.veto_table() if not r["other_blockers"] and
                     r["annotated"]==r["opposing_nodes"] and r["max_BP"]<threshold}
            yield scenario(joint,threshold,baseline-relaxed)

    def projection_table(self):
        groups=defaultdict(Counter)
        for r in self.samples[self.anchor].values():
            groups[r["order"],r["family"]][r["ref_family"],r["ref_order"],r["ref_method"]]+=1
        for (order,family),parts in sorted(groups.items()):
            for (target,to_order,how),count in sorted(parts.items()):
                yield dict(source_order=order,source_family=family,reference_family=target,
                           reference_order=to_order,method=how,n=count,split_source=int(len({x[0] for x in parts})>1))

    def summary_counts(self):
        by=defaultdict(Counter)
        for row in self.audit:
            by[row["study"],row["field"]][row["status"]]+=1
        return [dict(study=k[0],field=k[1],**{flag:counts[flag] for flag in (
            "clade","singleton","interrupted","unresolved","incomplete","unsampled")}) for k,counts in by.items()]
