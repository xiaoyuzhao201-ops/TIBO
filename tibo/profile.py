"""A specimen- or clade-centred reading of one checked science bundle."""
from pathlib import Path
from .systematics import rows,check_file
from .validate import read,require,canonical,loads
from .store import digest

DERIVED={"inferred":"inferred","locus":"locus","balanced":"balanced","synthesis":"synthesis","ena":"ena","tibo":"expanded","core":"core","genetic":"genetic"}


class Profiles:
    def __init__(self,q,folder):
        self.q=q
        self.root=Path(folder).resolve()
        self.manifest=read(self.root/"manifest.json")
        self.doc=read(self.checked("current.tel.json"))
        require(self.manifest["digest"]==digest(canonical(self.doc)),"profile release drift")
        self.lookup={r["id"]:r for v in self.doc.values() if isinstance(v,list) for r in v}
        self.links=list(rows(self.checked("case-links.tsv")))
        self.positions=list(rows(self.checked("case-positions.tsv")))
        self.states={}
        self.study_of={m["id"]:m["genealogy"][4:] for m in self.doc["matrices"]}
        for r in rows(self.checked("case-states.tsv")):
            self.states.setdefault((self.study_of[r["matrix"]],r["node"]),[]).append(r)
        self.matrices={}
        self.date_ids={r["source_node"]:r["id"] for r in rows(self.checked("time-map.tsv"))}
        self.tips={r["id"]:r for r in self.doc["taxa"]}

    def checked(self,name):
        p=self.root/name
        require(self.manifest["outputs"].get(name)==check_file(p),"profile artifact drift "+name)
        return p

    def evidence(self,ids):
        out=[]
        for ref in sorted(set(ids)):
            ev=self.lookup[ref]
            src=self.lookup[ev["source"]]
            out.append(dict(id=ref,url=src["url"],source=src["id"],group=src["group"],locator=ev["where"],
                stance=ev["stance"],basis=ev["basis"],review=ev["review"],note=ev["note"]["zh"]))
        return out

    def detail(self,term,study=None):
        q=self.q
        study=study or q.primary
        require(q.anchor=="kew4","profile requires the current expanded index")
        key=q.resolve(term,study)
        info=q.branch(key,study)
        material=info["source"]
        source=info.get("topology_source",material)
        sid=info["sample"]
        genealogy=self.lookup["gen."+DERIVED.get(study,study)]
        if study in DERIVED:
            ev=self.lookup[genealogy["evidence"][0]]
            require(self.lookup[ev["source"]]["version"]==q.version(study),"different classification release")
        evidence=genealogy["evidence"]+self.lookup["gen."+source]["evidence"]
        if source!=material:
            evidence+=self.lookup["gen."+material]["evidence"]
        recorded=None
        models=[]
        state_source,state_key=source,key
        if sid and source!=material:
            state_source,state_key=material,q.resolve(sid,material)
        for r in self.states.get((state_source,state_key),[]):
            m=self.lookup[r["model"]]
            evidence+=m["evidence"]
            models.append(dict(model=m["id"],method=m["method"],field=m["field"],scope=m["scope"],
                states=m["states"],use=r["use"],coded_below=int(r["coded_below"]),node_values=loads(r["node_values"]),
                source_edge=loads(r["source_edge"]),assumptions=m["assumptions"]["zh"]))
            if sid:
                matrix=self.lookup[m["matrix"]]
                if matrix["id"] not in self.matrices:
                    path=self.root.parent.parent/matrix["file"]
                    if not path.is_file():
                        from . import ROOT
                        path=ROOT/matrix["file"]
                    require(check_file(path)==matrix["digest"],"profile matrix drift")
                    self.matrices[matrix["id"]]={x["sample"]:x for x in rows(path)}
                recorded=self.matrices[matrix["id"]][sid]
        resolved=[]
        if study in DERIVED:
            for r in self.states.get((study,info["tibo_id"]),[]):
                m=self.lookup[r["model"]]
                evidence+=m["evidence"]
                resolved.append(dict(model=m["id"],method=m["method"],field=m["field"],scope=m["scope"],
                    states=m["states"],use=r["use"],coded_below=int(r["coded_below"]),node_values=loads(r["node_values"]),
                    incoming=loads(r["source_edge"]),assumptions=m["assumptions"]["zh"]))
        estimates=info.get("published_sample_comparison") or {}
        dated=estimates.get("time_peer") or (self.date_ids.get(key) if source=="nuclear" else "")
        fossils=[]
        if dated:
            for a in self.doc["temporal"]:
                if self.lookup[a["subject"]].get("anchor")==dated:
                    fossils.append(a)
                    evidence+=a["evidence"]
        positions=[]
        for r in self.positions:
            if r["study"]!=study or r["policy"]!="strict" or key not in r["positions"].split(","):
                continue
            e=self.lookup[r["event"]]
            evidence+=self.lookup[r["placement"]]["evidence"]
            positions.append(dict(**r,title=e["title"]["zh"],knowledge=e["knowledge"],gap=e["gap"]["zh"]))
        names=[]
        for r in self.links:
            if r["study"]!=material or r["policy"]!="strict" or r["sample"]!=sid:
                continue
            taxon=r["taxon"]
            for event in self.doc["events"]:
                if taxon in event["taxa"]:
                    names.append(dict(taxon=taxon,event=event["id"],title=event["title"]["zh"],
                        knowledge=event["knowledge"],material=event.get("organisms",[]),
                        applies_to_this_sample="unknown",evidence=event["evidence"]))
                    evidence+=event["evidence"]
        reported=[]
        for lin in self.doc["lineages"]:
            if ((lin.get("genealogy")=="gen."+source and lin.get("anchor")==key) or
                (study in DERIVED and lin.get("genealogy")==genealogy["id"] and lin.get("anchor")==info["tibo_id"])):
                evidence+=lin["evidence"]
                hypotheses=[r for r in self.doc["hypotheses"] if lin["id"] in r["targets"]]
                for h in hypotheses:
                    evidence+=h["evidence"]+h.get("contrary",[])
                reported.append(dict(lineage=lin,projections=[r for r in self.doc["projections"]
                    if r["lineage"]==lin["id"]],hypotheses=hypotheses,
                    metrics=[r for r in self.doc["metrics"] if r["target"]==lin["id"]]))
        loci=None
        report="inference" if source=="candidate" else "loci"
        if (material=="kew4" and key.startswith(("k4-n","i10-n")) and not sid and info["parent"]
                and report+"/branches.tsv" in self.manifest["outputs"]):
            from .systematics.locus_query import branch_info
            loci=branch_info(self.root,key,self.manifest)
            evidence+=self.lookup[loci["ensemble"]]["evidence"]
        elif material in ("nuclear","chen","onekp") and not sid and info["parent"]:
            from .systematics.panel_query import context
            loci=context(q,self.root,material,key)
            if loci:
                for row in loci["treatments"].values():
                    evidence+=self.lookup[row["ensemble"]]["evidence"]
        duplications=None
        if "duplications/events.tsv" in self.manifest["outputs"]:
            from .polyploidy_report import Reports
            duplications=Reports(self.root,self.manifest).context(info,study)
            for r in duplications["branch_candidates"]:
                evidence+=self.lookup[r["event"]]["evidence"]
            if duplications["registered_sample_path"]:
                evidence+=["ev.kp.figure"]
        known_parent=(info["source_record"] or {}).get("parent")
        return dict(term=term,study=study,classification=q.version(study),science=self.doc["release"],
            node=info,source_loci=loci,duplications=duplications,path=q.path(key,study),source_study=source,source_parent=known_parent,
            incoming_path_contracted=(known_parent!=info["parent"] if known_parent is not None and study not in ("synthesis","balanced") else None),
            matrix_record=recorded,material_source=material,model_source=state_source,source_models=models,classification_models=resolved,published_time_node=dated or None,source_fossils=fossils,
            lineage_reports=reported,compatible_positions=positions,same_name_reports=names,
            evidence=self.evidence(evidence),inheritance="unknown",
            interpretation="候选边只按共有标签比较。来源树与分类树分别建模。同名事件、原树年龄和原树入边状态均不自动转移。")
