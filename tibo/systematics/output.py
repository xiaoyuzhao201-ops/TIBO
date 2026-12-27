"""Portable files and a disposable, indexed SQLite projection of the evidence bundle."""
from collections import Counter
from contextlib import closing
from pathlib import Path
import json
import re
import sqlite3
from tempfile import NamedTemporaryFile
from . import COMBINED, DERIVATIONS, HIERARCHIES, REF, DATA, GEN, ROOT, DEFAULT, check_file, ensure, rows, dump, tsv
from .classify import Classification
from .reference import keyed
from ..build import write


def ages(c):
    by = keyed(GEN/"nuclear_ages.tsv.gz","id")
    t=c.trees["nuclear"]
    ensure(by.keys()==t.records.keys(),"calibration coverage")
    for k,r in by.items():
        if r["status"]!="exact":
            ensure(not r["age154"] and not r["age247"],"age assigned to unsampled group")
            continue
        for a in ("age154","age247"):
            p=by.get(t.parent[k],{})
            ensure(0<=float(r[a]) and (not p.get(a) or float(p[a])>=float(r[a])),"chronology violation")
    return by


def branches(c,times):
    all_trees={**c.trees,"tibo":c.tibo}
    if c.genetic:
        all_trees.update({s:getattr(c,s).tree for s in DERIVATIONS})
        all_trees["candidate"]=c.inferred.raw
    for study,tree in all_trees.items():
        derived=study in HIERARCHIES
        for key in tree.pre:
            r=tree.records[key]
            lo,hi=tree.bounds[key]
            source=c.anchor if derived or study=="candidate" else study
            age=times.get(key,{}) if source=="nuclear" else {}
            yield dict(study=study,node=key,parent=tree.parent[key],depth=tree.depth[key],
                       leaf_l=lo,leaf_r=hi,tips=hi-lo+1,source=source,
                       sample=r["sample"],tibo_id=(getattr(c,study).identifiers if study in DERIVATIONS or study=="candidate" else c.identifiers).get(key,""),
                       age154=age.get("age154") or None,age247=age.get("age247") or None,
                       age_status=age.get("status",""),support=dump(tree.confidence(key)).strip() if not derived else "{}",
                       raw=json.dumps(r,ensure_ascii=False,separators=(",",":")) if not derived else None)


def samples(c):
    for study,metadata in c.samples.items():
        for s,row in metadata.items():
            yield dict(study=study,sample=s,id=row["id"],scientific_name=row["scientific_name"],
                       genus=row["genus"],family=row["family"],source_order=row["order"],
                       accepted_id=row["accepted_id"],name_status=row["match"],ref_family=row["ref_family"],
                       ref_order=row["ref_order"],detail=json.dumps(row,ensure_ascii=False,separators=(",",":")))


def material_keys(c):
    from .materials import identities
    for study, records in c.samples.items():
        for sample, r in records.items():
            for token in sorted(identities(study, r)):
                kind, identifier = token.split(":", 1)
                yield dict(identifier=identifier, kind=kind, study=study, sample=sample)


def save_table(db,table,records,key,nums=(),floats=()):
    data=iter(records)
    first=next(data)
    cols=list(first)
    ensure(all(re.fullmatch(r"[A-Za-z_0-9]+",x) for x in cols+[table]),"unsafe column")
    fields=",".join('"'+x+'" '+("INTEGER" if x in nums else "REAL" if x in floats else "TEXT") for x in cols)
    db.execute(f'CREATE TABLE "{table}" ({fields}, PRIMARY KEY({key})) WITHOUT ROWID')
    query=f'INSERT INTO "{table}" VALUES({",".join("?" for _ in cols)})'
    db.execute(query,[first[x] for x in cols])
    db.executemany(query,([r[x] for x in cols] for r in data))


def database(c, path, times, manifest):
    if path.exists():
        with closing(sqlite3.connect(path.as_uri()+"?mode=ro",uri=True)) as db:
            ensure(db.execute("PRAGMA application_id").fetchone()[0]==0x5449424F,"unrelated database at output path")
    with NamedTemporaryFile(dir=path.parent,delete=False) as tmp:
        name=Path(tmp.name)
    try:
        with closing(sqlite3.connect(name)) as db,db:
            db.execute("PRAGMA application_id=0x5449424F")
            db.execute("PRAGMA user_version=9")
            db.execute("CREATE TABLE info (key TEXT PRIMARY KEY, payload TEXT NOT NULL)")
            db.execute("INSERT INTO info VALUES('manifest',?)",(dump(manifest),))
            save_table(db,"branches",branches(c,times),"study,node",("depth","tips","leaf_l","leaf_r"),("age154","age247"))
            save_table(db,"material",samples(c),"study,sample")
            save_table(db,"material_keys",material_keys(c),"identifier,kind,study,sample")
            save_table(db,"decisions",c.decisions,"node",("retained","sample_count"),("q1","q2","q3","pp1","EN"))
            save_table(db,"hierarchy",c.classification,"id",("tips","children"))
            db.execute("CREATE UNIQUE INDEX hierarchy_source ON hierarchy(source_node)")
            if c.genetic:
                from .extent_view import index as index_extent
                index_extent(db,save_table,c)
                from .integrated import index as index_integrated
                index_integrated(db,save_table,c)
                from .editions import dates,review
                for study in DERIVATIONS:
                    records,_=c.edition(study)
                    group=getattr(c,study)
                    save_table(db,study+"_hierarchy",records,"id",("tips","children"))
                    db.execute(f"CREATE UNIQUE INDEX {study}_source ON {study}_hierarchy(source_node)")
                    save_table(db,study+"_decisions",group.decisions,"node",("sample_count","retained"),("q1",))
                    if study in COMBINED:
                        save_table(db,study+"_additions",group.rows,"node",("tips","g5_tips","crossings","retained"))
                        save_table(db,study+"_crossings",group.witnesses,"node,opposing")
                        db.execute(f"CREATE UNIQUE INDEX {study}_by_id ON {study}_decisions(id)")
                        if study=="balanced":
                            save_table(db,"balanced_review",rows(DATA/"balanced/review.tsv"),"node",("tips","retained"))
                        continue
                    save_table(db,study+"_review",review(c,study),"node,peer",("source_tips",),("source_q1",))
                    save_table(db,study+"_scope",dates(c,times,study),"node",("tips",))
                    db.execute(f"CREATE UNIQUE INDEX {study}_by_id ON {study}_decisions(id)")
                for study in ("core","ena"):
                    group=getattr(c,study)
                    folder=path.parent/study
                    prefix="ena_" if study=="ena" else ""
                    review_dir=DATA/("registry" if study=="ena" else "reference")
                    save_table(db,study+"_screens",rows(folder/"scope.tsv"),"node",
                               ("retained","any_identifier","runs","same_set","single_identifier","conservative_subset"))
                    save_table(db,study+"_pairs",group.pairs,"sample,study",("same_set","same_literal_set"))
                    save_table(db,study+"_projections",group.projections,"node,peer",
                               ("matched","source_count","source_path","peer_path","crossings"))
                    save_table(db,study+"_crossings",group.crossings,"node,peer",("matched",),("q1",))
                    save_table(db,study+"_reuse",group.reused,"sample,identifier",("occurrences",))
                    save_table(db,prefix+"single_tip_influence",rows(review_dir/"influence.tsv"),"node")
                save_table(db,"candidate_hierarchy",c.candidate_records,"id",("tips","children"))
                db.execute("CREATE UNIQUE INDEX candidate_source ON candidate_hierarchy(source_node)")
                save_table(db,"inferred_projections",c.inferred.projections,"node,peer",
                           ("matched","source_count","source_path","peer_path","crossings"))
                save_table(db,"inferred_crossings",c.inferred.crossings,"node,peer",("matched",),("q1",))
                for study in ("core","ena","locus","inferred"):
                    prefix=study+"_" if study!="core" else ""
                    folder=path.parent/study
                    save_table(db,prefix+"placement_ranges",rows(folder/"placements.tsv"),"study,sample,scheme",
                               ("anchors","nearby","components","upper_tips","stem","forks","edges","cells"))
                    save_table(db,prefix+"placement_bounds",rows(folder/"placement-bounds.tsv"),"node,study,scheme",
                               ("unpaired","inside","open","outside"))
                    save_table(db,prefix+"placement_peers",rows(folder/"placement-pairs.tsv"),"left,sample,right,peer,scheme",
                               ("same_set","left_cells","right_cells","overlap","same","conflict","unresolved",
                                "anchored_same","anchored_conflict","anchored_unresolved",
                                "unflagged_same","unflagged_conflict","unflagged_unresolved"))
                    save_table(db,prefix+"peer_triples",rows(folder/"peer-triples.tsv"),"left,right,scheme,abc",
                               ("kew_anchors","unflagged"))
                save_table(db,"ena_registry",c.ena.catalog.mappings(),"secondary_sample_accession")
                save_table(db,"ena_aliases",
                    (dict(kind=k.split(":")[0],accession=k.split(":")[1],secondary=v[7:])
                     for k,v in sorted(c.ena.catalog.alias.items())),"accession,kind")
                save_table(db,"ena_ids",c.ena.secondary_ids(),"secondary,study,sample")
                db.execute("CREATE INDEX ena_by_sample ON ena_ids(study,sample)")
                save_table(db,"ena_deltas",c.ena.deltas,"sample,study,peer")
                save_table(db,"ena_codes",c.ena.catalog.review,"code",("eligible",))
            save_table(db,"groups_tested",c.audit,"study,field,label",("n","total","extra","unknown_extra","blocks","flagged"))
            save_table(db,"name_use",c.names.by_id.values(),"plant_name_id")
            save_table(db,"genera",c.names.genera.values(),"wcvp_id",("species_rows","hybrid_sign","formula_present"))
            save_table(db,"apgv",c.ref.table(),"name")
            save_table(db,"apgiv",c.ref.old.values(),"family")
            save_table(db,"zh",c.ref.zh,"latin,zh,source")
            save_table(db,"unplaced",c.ref.unplaced.values(),"id")
            save_table(db,"rules",c.ref.rules.values(),"old")
            save_table(db,"revisions",c.ref.changes(),"old_name,new_name")
            save_table(db,"parent_review",c.names.audits.values(),"wcvp_id")
            save_table(db,"conflicts",c.conflicts,"pair,side,cluster")
            save_table(db,"alignments",c.alignments,"node,other_study",
                       ("matched","source_tips","nuclear_path","equal_path","opposing_clusters","opposing_nodes"))
            save_table(db,"plastid_veto",c.veto_table(),"node",
                       ("majority","matched","nuclear_path","opposing_clusters","opposing_nodes","annotated"),("min_BP","max_BP"))
            save_table(db,"pairs",c.links,"pair,wcvp")
            save_table(db,"reuse",c.reuse,"left,right")
            if c.run_links:
                save_table(db,"runs",c.run_links,"pair,left,right",("both_exclusive","same_name","same_set","flagged"))
                save_table(db,"species",rows(DATA/"reference"/"species.tsv.gz"),"plant_name_id",
                           ("hybrid_sign","hybrid_formula","source_row"))
                db.execute("CREATE INDEX species_name ON species(taxon_name COLLATE NOCASE)")
                db.execute("CREATE INDEX species_ipni ON species(ipni_id)")
                db.execute("CREATE INDEX species_genus ON species(parent_plant_name_id)")
                ensure(db.execute("SELECT count(*) FROM species").fetchone()[0]==c.names.meta["species_rows_in_418_labels"],
                       "reference dictionary coverage")
                missing=db.execute("""SELECT count(*) FROM species s LEFT JOIN genera g
                    ON s.parent_plant_name_id=g.wcvp_id WHERE g.wcvp_id IS NULL""").fetchone()[0]
                ensure(missing==10,"check quarantined species and genus mapping")
                db.execute("""CREATE VIEW sampled_species AS
                     SELECT a.*, n.study, n.sample, n.id, n.name_status FROM species a
                     JOIN material n ON n.accepted_id=a.plant_name_id""")
            for index,table,cols in [
                ("child","branches","study,parent"),("by_id","branches","tibo_id"),
                ("mat_name","material","scientific_name COLLATE NOCASE"),
                ("mat_anc","material","accepted_id"),("sample_id","material","id"),
                ("search_g","groups_tested","label COLLATE NOCASE"),("binomial","name_use","taxon_name COLLATE NOCASE"),
                ("wid","name_use","accepted_plant_name_id"),("ipni","name_use","ipni_id"),
                ("powo","name_use","powo_id"),("legacy","zh","zh"),("ref_order","apgv",'"order"')]:
                db.execute(f"CREATE INDEX {index} ON {table}({cols})")
            db.execute("""CREATE VIEW disputed_groups AS SELECT * FROM groups_tested
                           WHERE status IN ('interrupted','unresolved','incomplete')""")
            db.execute("""CREATE VIEW retained AS SELECT h.*,d.decision,d.plastid,d.chen,d.onekp
                       FROM hierarchy h JOIN decisions d ON h.source_node=d.node""")
            db.execute("""CREATE VIEW unresolved_identity AS SELECT study,sample,scientific_name,name_status,
                       json_extract(detail,'$.candidate_ids') AS candidates FROM material
                       WHERE name_status NOT IN ('accepted','synonym')
                       OR coalesce(json_extract(detail,'$.possible_issues'),'')!=''
                       OR json_extract(detail,'$.review_flag')!=''""")
            ensure(not db.execute("""SELECT 1 FROM branches b LEFT JOIN branches p ON
                b.study=p.study AND b.parent=p.node WHERE b.parent<>'' AND
                (p.node IS NULL OR b.leaf_l<p.leaf_l OR b.leaf_r>p.leaf_r) LIMIT 1""").fetchone(),"child bounds")
            ensure(db.execute("PRAGMA integrity_check").fetchone()==("ok",),"index integrity")
        name.chmod(0o644)
        name.replace(path)
    finally:
        name.unlink(missing_ok=True)


def publish_classification(out=DEFAULT,c=None):
    out=Path(out).resolve()
    c=c or Classification()
    c.verified_hierarchy()
    times=ages(c)
    products={}
    def put(p,content):
        write(out/p,content)
        products[p]=check_file(out/p)

    from .guides import guides
    from .focal import focal_products
    for p,body in guides(c):
        put(p,body)
    if c.anchor=="kew4":
        for p,body in focal_products(c):
            put(p,body)
    put("tibo.tsv",tsv(c.classification))
    put("tibo.nwk",c.hierarchy.newick())
    annotations={row["sample"]:row["lookup"]+" | "+row["sample"] for row in c.classification if row["sample"]}
    put("tibo-names.nwk",c.hierarchy.newick(tip_labels=annotations))
    put("branches.tsv",tsv(c.decisions))
    put("sensitivity.tsv",tsv(c.sensitivities()))
    put("screening.tsv",tsv(c.rules()))
    put("plastid-veto.tsv",tsv(c.veto_table()))
    put("projections.tsv",tsv(c.alignments))
    put("groups.tsv",tsv(c.audit))
    put("group-counts.tsv",tsv(c.summary_counts()))
    put("name-links.tsv",tsv(c.links))
    put("conflicts.tsv",tsv(c.conflicts))
    put("comparisons.tsv",tsv(c.comparisons))
    put("sample-reuse.tsv",tsv(c.reuse))
    if c.run_links:
        put("run-links.tsv",tsv(c.run_links))
    put("alismatales.json",dump(c.triples))
    put("reference/apgv.tsv",tsv(c.ref.table()))
    put("reference/apgiv-to-v.tsv",tsv(c.ref.changes()))
    put(f"reference/{c.anchor}-labels-to-v.tsv",tsv(c.projection_table()))
    put("reference/genera.tsv",tsv(c.names.genera.values()))
    put("reference/isolated.tsv",tsv(c.names.audits.values()))
    put("reference/unplaced.tsv",tsv(c.ref.unplaced.values()))
    put("reference/zh.tsv",tsv(c.ref.zh))
    focal={k for k,v in c.ref.families.items() if v=="Alismatales"}
    put("reference/alismatales.tsv",tsv(r for r in c.names.by_id.values() if r["family"] in focal))
    for study,t in c.trees.items():
        put(f"sources/{study}.nwk",t.newick())
        put(f"sources/{study}-samples.tsv",tsv(c.samples[study].values()))
    put(f"sources/{c.anchor}-majority.nwk",c.trees[c.anchor].newick(keep=c.majority))
    if c.anchor=="kew4":
        from .editions import publish as run_only
        for study in DERIVATIONS:
            for name,body in run_only(c,times,study):
                put(study+"/"+name,body)
        from .extent_view import products as extent_products
        for name,body in extent_products(c):
            put("extent/"+name,body)
        from .observed_report import products as dense_products
        for name,body in dense_products(c):
            put("dense/"+name,body)
        from .integrated import products as integrated_products
        for name,body in integrated_products(c):
            put("integrated/"+name,body)
        from .support import methods
        for name,body in methods(c):
            put(name,body)
        from .reuse import identity_sensitivity
        dropped,notes,kept=identity_sensitivity(c)
        put("sources/kew4-prefer-runs.nwk",c.trees[c.anchor].newick(keep=kept))
        put("identity-review.tsv",tsv(dropped))
        put("identity-review.json",dump(notes))
        for method in ("runs","strict"):
            kept=c.majority-c.alternative_veto[method]
            put(f"sources/kew4-{method}.nwk",c.trees[c.anchor].newick(keep=kept))
    put("sources/nuclear-ages.tsv",tsv(times.values()))
    for pair,(t,labels) in c.consensuses.items():
        put(f"joint/{pair}.nwk",t.newick(tip_labels=labels))
        put(f"joint/{pair}.tsv",tsv(t.records.values()))
    files=[p for folder in (REF,GEN) for p in folder.iterdir() if p.is_file() and not p.name.startswith(".")]
    files += [DATA/f for f in ["zh_names.tsv","species_names.json","genus_exceptions.tsv","apgiv.tsv","parent_audit.tsv"]]
    if c.anchor=="kew4":
        files.extend([DATA/"dates"/"tree.tsv.gz",DATA/"fossils"/"calibrations.tsv"])
        for family in ("jointfit","marine","diagnoses"):
            files.extend(p for p in (DATA/family).rglob("*") if p.is_file() and not p.name.startswith("."))
        files.extend(p for p in (DATA/"dense").rglob("*") if p.is_file() and not p.name.startswith("."))
        files.extend(p for p in (DATA/"inference").rglob("*") if p.is_file() and not p.name.startswith("."))
        from .integrated import BASES
        for basis in BASES:
            files.append(DATA/"domains"/(basis+".tsv.gz"))
            for folder in ("extensions","conditional","positions","screened","ports","mobile","compatible","bundled","compromise"):
                files.extend(p for p in (DATA/folder/basis).rglob("*") if p.is_file() and not p.name.startswith("."))
        for folder in ("kew4","reference","registry","extent","loci",*COMBINED):
            files.extend(p for p in (DATA/folder).iterdir()
                         if p.is_file() and not p.name.startswith(".") and p.name!="conflicts4.tsv")
    manifest=dict(release=c.release,subjects=c.summary,study_comparisons=c.comparisons,groups=c.summary_counts(),
                  age_records=dict(Counter(x["status"] for x in times.values())),
                  policy=dict(source=c.anchor,probes=c.probes,
                              retain="internal q1 > 0.5 and no incompatible induced cluster on the listed projections",
                              pair="unique unflagged accepted name, one row per side after exclusions",
                              runs="one-to-one run overlap regardless of name" if c.run_links else None,
                              root="retained without gate",scope="sample occurrences, not species richness"),
                  inputs={str(p.relative_to(ROOT)):check_file(p) for p in sorted(files)},outputs=products)
    if c.genetic:
        manifest["preferred"]="inferred"
        manifest["inferred"]=dict(release=c.inferred.release,source="candidate",probes=["nuclear","chen","onekp"],
            retain=c.inferred.summary["gate"],keys="G5 material crosswalk",
            scope="Subset of a topology fitted directly to the 353 numbered gene trees.")
        manifest["candidate"]=dict(release=c.inferred.release,scope="Uncontracted conditional search result, including sensitive edges.")
        manifest["locus"]=dict(release=c.locus.release,source="kew4",probes=["nuclear","chen","onekp"],
            retain=c.locus.summary["gate"],keys="G5 material crosswalk, no rank or taxon filters",
            scope="Sampled Kew groups, unweighted local quartet census. Mean-only alternative retained.")
        manifest["integrated"]=json.loads((out/"integrated/summary.json").read_text())
        manifest["extent"]=json.loads((out/"extent/summary.json").read_text())
        manifest["balanced"]=dict(release=c.balanced.release,source="ena",probes=["nuclear","chen","onekp"],
            retain="strict Kew projections required in four prior-G5 and four simultaneous-hold treatments",
            scope="conditional alternative. G5 retains the originally reported q1 screen")
        manifest["synthesis"]=dict(release=c.synthesis.release,source="ena",probes=["nuclear","chen","onekp"],
            retain="strict consensus after projection onto Kew, across four compatible profiles after symmetric holds",
            scope="conditional hypothesis. G5 retains the originally reported q1 screen")
        manifest["ena"]=dict(release=c.ena.release,source="kew4",probes=["nuclear","chen","onekp"],
            retain="nonroot internal q1 > 0.5 and no induced crossing on injectively paired material identifiers",
            keys="G4 plus unique ENA registry equivalences, one-to-many excluded before screening",
            scope="sample occurrences, no taxonomic names or ranks involved in estimation")
        manifest["core"]=dict(release=c.core.release,source="kew4",probes=["nuclear","chen","onekp"],
            retain="nonroot internal q1 > 0.5 and no induced crossing on injectively paired material identifiers",
            keys="public runs, identical versioned assemblies, shared original OneKP codes",
            scope="sample occurrences, no taxonomic names or ranks involved in estimation")
        manifest["genetic"]=dict(release=c.genetic.release,
            probes=["run_nuclear","run_chen"],source="kew4",
            retain="nonroot internal q1 > 0.5 and no induced crossing on one-to-one shared runs",
            scope="sample occurrences, no taxonomic names or ranks involved in estimation")
    database(c,out/"tibo.sqlite",times,manifest)
    write(out/"manifest.json",dump(manifest))
    return manifest
