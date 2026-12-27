"""Read-only operations over the disposable genetic index and the two chronograms."""
from collections import defaultdict
from contextlib import contextmanager, closing
import json
from math import isfinite
from pathlib import Path
import sqlite3
from . import COMBINED, DERIVATIONS, HIERARCHIES, DATA, ROOT, rows, ensure
from .tree import Index
from ..catalog import taxa

LATEST=ROOT/"build"/"angiosperms"


@contextmanager
def open_index(folder=LATEST):
    path=(Path(folder)/"tibo.sqlite").resolve()
    with closing(sqlite3.connect(path.as_uri()+"?mode=ro",uri=True)) as db:
        ensure(db.execute("PRAGMA application_id").fetchone()[0]==0x5449424F,"not a TIBO classification index")
        db.row_factory=sqlite3.Row
        from .lexicon import attach
        extended=attach(db,path.parent/"reference"/"names.sqlite")
        yield Query(db,extended,path.parent.parent/"research")


class Query:
    def __init__(self,db,extended=False,research=None):
        self.has_lexicon=extended
        self.db=db
        self.info=json.loads(db.execute("select payload from info where key='manifest'").fetchone()[0])
        self.anchor=self.info["policy"]["source"]
        self.primary=self.info.get("preferred","tibo")
        self.edition=self.version(self.primary)
        self.has_species=bool(db.execute("select 1 from sqlite_schema where name='species'").fetchone())
        self.has_keys=bool(db.execute("select 1 from sqlite_schema where name='material_keys'").fetchone())
        self.has_ranges=bool(db.execute("select 1 from sqlite_schema where name='placement_ranges'").fetchone())
        self.has_ena=bool(db.execute("select 1 from sqlite_schema where name='ena_aliases'").fetchone())
        self.index=defaultdict(set)
        catalog=taxa()
        if research and (research/"current.tel.json").is_file() and (research/"manifest.json").is_file():
            from . import check_file
            file=research/"current.tel.json"
            ensure(check_file(file)==json.loads((research/"manifest.json").read_text())["outputs"][file.name],
                   "TEL taxon index drift")
            catalog=json.loads(file.read_text())["taxa"]
        for t in catalog:
            for spelling in (t["id"],t["label"]["zh"],t["label"]["en"],*t["aliases"]):
                self.index[spelling.casefold()].add(t["latin"])

    def version(self,study):
        return self.info[study]["release"] if study in DERIVATIONS or study=="candidate" else self.info["release"]

    def select(self,sql,*args):
        return [dict(x) for x in self.db.execute(sql,args)]

    def terms(self,term):
        text=term.strip()
        ensure(text and any(c.isalnum() for c in text),"empty or placeholder query")
        targets=self.index[text.casefold()].copy()
        targets.update(r["latin"] for r in self.select("SELECT latin FROM zh WHERE zh=?",text))
        return sorted(targets|{text})

    def search(self,term):
        """Never silently select a homonym, misapplied name or indirect assignment."""
        lookup=self.terms(term)
        candidates,accepted,names,samples,groups,reference,nodes={},{},{},{},{},{},{}
        via=defaultdict(set)
        archive,codes={},{}
        proposals={}
        inferred={}
        world=[]
        if "extent" in self.info:
            world=self.select("SELECT * FROM extent_tree WHERE id=?",term)
            for entry in self.select("""SELECT m.* FROM extent_roster r JOIN material m
                    ON m.study=r.study AND m.sample=r.sample WHERE r.unit=?""",term):
                samples[entry["id"]]=entry
                via[entry["id"]].add("unit")
        for text in lookup:
            if self.has_lexicon:
                for row in self.select("""SELECT * FROM vocab.usage WHERE taxon_name=? COLLATE NOCASE OR
                           plant_name_id=? OR ipni_id=? OR powo_id=?""",text,text,text,text):
                    candidates[row["plant_name_id"]]=row
                    if row["scope"]=="within" and row["taxon_status"] in ("Accepted","Synonym") and row["accepted_plant_name_id"]:
                        names[row["accepted_plant_name_id"]]=row["taxon_status"]
            for row in self.select("""SELECT * FROM name_use WHERE taxon_name=? COLLATE NOCASE OR
                                      plant_name_id=? OR ipni_id=? OR powo_id=?""",text,text,text,text):
                candidates.setdefault(row["plant_name_id"],{}).update(row)
                wid=row["accepted_plant_name_id"]
                if wid and row["taxon_status"] in ("Accepted","Synonym"):
                    names[wid]=row["taxon_status"]
            if self.has_species:
                for row in self.select("""SELECT s.*,g.name AS genus,g.target_family,
                        a.note AS quarantine FROM species s LEFT JOIN genera g ON g.wcvp_id=s.parent_plant_name_id
                        LEFT JOIN parent_review a ON a.wcvp_id=s.plant_name_id
                        WHERE s.taxon_name=? COLLATE NOCASE OR s.plant_name_id=? OR s.ipni_id=?""",text,text,text):
                    accepted[row["plant_name_id"]]=row
            for row in self.select("SELECT * FROM groups_tested WHERE label=? COLLATE NOCASE",text):
                groups[row["study"],row["field"],row["label"]]=row
            for row in self.select("SELECT * FROM apgv WHERE name=? COLLATE NOCASE",text):
                reference[row["name"]]=row
            for row in self.select("SELECT * FROM decisions WHERE id=? OR node=?",text,text):
                nodes[row["node"]]=row
            if "inferred" in self.info:
                for r in self.select("SELECT * FROM inferred_decisions WHERE id=? OR node=?",text,text):
                    r["crossings"]=self.select("SELECT * FROM inferred_crossings WHERE node=?",r["node"])
                    r["published"]=next(iter(self.select("SELECT * FROM locus_decisions WHERE id=?",r["id"])),None)
                    inferred[r["node"]]=r
            if "synthesis" in self.info:
                for item in self.select("SELECT * FROM synthesis_additions WHERE node=? OR id=?",text,text):
                    if "balanced" in self.info:
                        item["simultaneous_review"]=self.select("SELECT * FROM balanced_review WHERE node=?",item["node"])[0]
                    proposals[item["node"]]=item
            if self.has_keys:
                # Match an entire token, including assembly version, even inside a pooled accession.
                kind,sep,key=text.partition(":")
                if not sep:
                    key,kind=text,""
                if not sep or kind in ("run","assembly","onekp"):
                    for row in self.select("""SELECT m.*, k.kind FROM material_keys k JOIN material m
                             ON m.study=k.study AND m.sample=k.sample
                             WHERE k.identifier=? AND (?='' OR k.kind=?)""",key,kind,kind):
                        via[row["id"]].add(row.pop("kind"))
                        samples[row["id"]]=row
                if self.has_ena:
                    for item in self.select("""SELECT r.* FROM ena_aliases a JOIN ena_registry r
                            ON r.secondary_sample_accession=a.secondary
                            WHERE a.accession=? AND (?='' OR a.kind=?)""",key,kind,kind):
                        sid=item["secondary_sample_accession"]
                        archive[sid]=item
                        for row in self.select("""SELECT m.* FROM ena_ids h JOIN material m
                               ON m.study=h.study AND m.sample=h.sample WHERE h.secondary=?""",sid):
                            via[row["id"]].add("archive")
                            samples[row["id"]]=row
                    if kind in ("","onekp"):
                        for item in self.select("SELECT * FROM ena_codes WHERE code=?",key):
                            codes[key]=item
            for row in self.select("""SELECT * FROM material WHERE scientific_name=? COLLATE NOCASE
                          OR sample=? OR id=? OR json_extract(detail,'$.accession')=?
                          OR json_extract(detail,'$.specimen_id')=?""",text,text,text,text,text):
                samples[row["id"]]=row
                details=json.loads(row["detail"])
                for field in ("sample","id","scientific_name","accession","specimen_id"):
                    value=row.get(field,details.get(field))
                    if value and value.casefold()==text.casefold():
                        via[row["id"]].add(field)
        for wid in sorted(names):
            for row in self.select("SELECT * FROM material WHERE accepted_id=?",wid):
                samples[row["id"]]=row
                via[row["id"]].add("accepted_id")
            if self.has_species and wid not in accepted:
                for row in self.select("SELECT s.*,g.name AS genus,g.target_family,a.note AS quarantine FROM species s LEFT JOIN genera g ON g.wcvp_id=s.parent_plant_name_id LEFT JOIN parent_review a ON a.wcvp_id=s.plant_name_id WHERE s.plant_name_id=?",wid):
                    accepted[wid]=row
        for row in samples.values():
            details=json.loads(row.pop("detail"))
            row["match_via"]=sorted(via[row["id"]])
            row["ambiguous_query"]=len(candidates)>1
            if "extent" in self.info:
                assigned=self.select("SELECT unit FROM extent_roster WHERE record=?",row["id"])
                if assigned:
                    row["nuclear_unit"]=assigned[0]["unit"]
            for key in ("review_flag","possible_issues","accession","specimen_id","voucher","candidate_ids"):
                if details.get(key) and details[key]!="-":
                    row[key]=details[key]
        if self.primary in DERIVATIONS:
            for row in nodes.values():
                for study in DERIVATIONS:
                    if study not in self.info:
                        continue
                    row[study]=next(iter(self.select(f"SELECT * FROM {study}_decisions WHERE id=?",row["id"])),None)
                row["literal_crossings"]=self.select("SELECT * FROM core_crossings WHERE node=?",row["node"])
                row["crossings"]=(self.select("SELECT * FROM ena_crossings WHERE node=?",row["node"])
                                  if self.has_ena else row["literal_crossings"])
                if self.has_ranges:
                    row["literal_influence"]=self.select("SELECT * FROM single_tip_influence WHERE node=?",row["node"])
                    row["influence"]=(self.select("SELECT * FROM ena_single_tip_influence WHERE node=?",row["node"])
                                      if self.has_ena else row["literal_influence"])
        return dict(query=term,release=self.edition,looked_up=lookup,occurrence_consensus=world,synthesis_proposals=list(proposals.values()),
                    uses=sorted(candidates.values(),key=lambda r:r["plant_name_id"]),
                    accepted_species=sorted(accepted.values(),key=lambda r:r["plant_name_id"]),
                    sampled=sorted(samples.values(),key=lambda r:r["id"]),
                    groups=sorted(groups.values(),key=lambda r:(r["study"],r["field"],r["label"])),
                    archive=list(archive.values()),onekp_codes=list(codes.values()),
                    reference=list(reference.values()),decisions=list(nodes.values()),fitted_decisions=list(inferred.values()))

    def resolve(self,term,study=None):
        study=study or self.primary
        ensure(study in self.info["subjects"],"unknown tree")
        source=self.anchor if study in HIERARCHIES or study=="candidate" else study
        direct=self.select("""SELECT b.node FROM branches b LEFT JOIN material m
                    ON b.source=m.study AND b.sample=m.sample WHERE b.study=?
                    AND (b.node=? OR b.tibo_id=? OR b.sample=? OR m.id=?)""",study,term,term,term,term)
        if direct:
            ensure(len(direct)==1,"identifier ambiguous")
            return direct[0]["node"]
        if study in ("inferred","candidate"):
            previous=self.select("SELECT id FROM decisions WHERE node=?",term)
            if previous:
                hit=self.select("SELECT node FROM branches WHERE study=? AND tibo_id=?",study,previous[0]["id"])
                if hit:
                    return hit[0]["node"]
                raise ValueError("the published set is absent from this edition, inspect --tree kew4")
            if study=="inferred" and self.select("SELECT 1 FROM inferred_decisions WHERE id=? OR node=?",term,term):
                raise ValueError("collapsed re-estimated branch, inspect --tree candidate or search its ID")
        if study in HIERARCHIES and self.select("SELECT 1 FROM decisions WHERE id=? OR node=?",term,term):
            raise ValueError(f"collapsed branch, inspect the {self.anchor} source tree or search its ID")
        matches=self.search(term)
        local=[s for s in matches["sampled"] if s["study"]==source]
        if local:
            ensure(len(local)==1 and not local[0].get("possible_issues") and not local[0].get("review_flag") and
                   len(matches["uses"])<=1 and local[0]["name_status"] in ("accepted","synonym"),
                   "ambiguous or flagged name, use a specific sample ID")
            return self.select("SELECT node FROM branches WHERE study=? AND sample=?",study,local[0]["sample"])[0]["node"]
        group={g["mrca"] for g in matches["groups"] if g["study"]==study and g["status"]=="clade"
                and g["field"] in ("ref_order","ref_family","ref_clade","genus")}
        ensure(len(group)==1, "no unique sampled clade, use search to review alternatives")
        return group.pop()

    def branch(self,key,study):
        rows=self.select("SELECT * FROM branches WHERE study=? AND node=?",study,key)
        ensure(len(rows)==1,"unknown tree node")
        info=rows[0]
        info["support"]=json.loads(info["support"])
        raw=info.pop("raw")
        if raw:
            info["source_record"]=json.loads(raw)
        if study in ("inferred","candidate"):
            info["topology_source"]="candidate"
            info["g9_same_descendants"]=next(iter(self.select("SELECT * FROM locus_decisions WHERE id=?",
                                                              info["tibo_id"])),None)
            info["material_projections"]=self.select("SELECT * FROM inferred_projections WHERE node=?",key)
            info["crossings"]=self.select("SELECT * FROM inferred_crossings WHERE node=?",key)
            if study=="candidate":
                info["screen"]=self.select("SELECT * FROM inferred_decisions WHERE node=?",key)[0]
            else:
                info["unpaired_ranges"]=self.select("""SELECT study,scheme,unpaired,inside,open,outside
                    FROM inferred_placement_bounds WHERE node=? ORDER BY study,scheme""",key)
            if info["sample"]:
                info["material_links"]=self.select("SELECT * FROM ena_pairs WHERE sample=?",info["sample"])
                info["reused"]=self.select("SELECT * FROM ena_reuse WHERE sample=?",info["sample"])
                info["archive"]=self.select("""SELECT r.* FROM ena_registry r JOIN ena_ids i
                    ON r.secondary_sample_accession=i.secondary WHERE i.study='kew4' AND i.sample=?""",info["sample"])
        if study in HIERARCHIES:
            if study in DERIVATIONS:
                info["evidence"]=self.select(f"SELECT * FROM {study}_decisions WHERE node=?",key)[0]
                if study in COMBINED:
                    info["synthesis_proposal"]=next(iter(self.select(f"SELECT * FROM {study}_additions WHERE node=?",key)),None)
                    if "balanced" in self.info:
                        info["simultaneous_review"]=next(iter(self.select("SELECT * FROM balanced_review WHERE node=?",key)),None)
                    info["opposing_source"]=self.select(f"SELECT * FROM {study}_crossings WHERE node=?",key)
                    info["g5_evidence"]=next(iter(self.select("SELECT * FROM ena_decisions WHERE node=?",key)),None)
                other="ena" if study in COMBINED else study
                info["name_conflicts"]=self.select(f"SELECT * FROM {other}_review WHERE node=?",key)
                scope=self.select(f"SELECT * FROM {other}_scope WHERE node=?",key)
                info["published_sample_comparison"]=scope[0] if scope else None
            else:
                info["evidence"]=self.select("SELECT * FROM decisions WHERE node=?",key)[0]
            raw_source=self.select("SELECT raw FROM branches WHERE study=? AND node=?",info.get("topology_source",self.anchor),key)
            ensure(raw_source or (study in COMBINED and info["synthesis_proposal"]),"unknown original node")
            info["source_record"]=json.loads(raw_source[0]["raw"]) if raw_source else None
            if study=="locus":
                info["unpaired_ranges"]=self.select("""SELECT study,scheme,unpaired,inside,open,outside
                    FROM locus_placement_bounds WHERE node=? ORDER BY study,scheme""",key)
                info["published_gate"]=self.select("SELECT * FROM ena_decisions WHERE node=?",key)[0]
                info["material_projections"]=self.select("SELECT * FROM ena_projections WHERE node=?",key)
                if info["sample"]:
                    info["material_links"]=self.select("SELECT * FROM ena_pairs WHERE sample=?",info["sample"])
                    info["reused"]=self.select("SELECT * FROM ena_reuse WHERE sample=?",info["sample"])
                    info["archive"]=self.select("""SELECT r.* FROM ena_registry r JOIN ena_ids i
                        ON r.secondary_sample_accession=i.secondary WHERE i.study='kew4' AND i.sample=?""",info["sample"])
            if study in ("core","ena"):
                prefix="ena_" if study=="ena" else ""
                info["screening"]=next(iter(self.select(f"SELECT * FROM {study}_screens WHERE node=?",key)),None)
                info["material_projections"]=self.select(f"SELECT * FROM {study}_projections WHERE node=?",key)
                if self.has_ranges and not info["sample"]:
                    info["unpaired_ranges"]=self.select(f"""SELECT study,scheme,unpaired,inside,open,outside
                            FROM {prefix}placement_bounds WHERE node=? ORDER BY study,scheme""",key)
                if info["sample"]:
                    info["material_links"]=self.select(f"SELECT * FROM {study}_pairs WHERE sample=?",info["sample"])
                    info["reused"]=self.select(f"SELECT * FROM {study}_reuse WHERE sample=?",info["sample"])
                if study=="ena":
                    info["literal_evidence"]=self.select("SELECT * FROM core_decisions WHERE node=?",key)[0]
                    if info["sample"]:
                        info["archive"]=self.select("""SELECT r.* FROM ena_registry r JOIN ena_ids i
                            ON r.secondary_sample_accession=i.secondary WHERE i.study='kew4' AND i.sample=?""",info["sample"])
                        info["changed_links"]=self.select("SELECT * FROM ena_deltas WHERE sample=?",info["sample"])
            info["comparisons"]=self.select("SELECT * FROM alignments WHERE node=?",key)
            for r in info["comparisons"]:
                r["used_to_filter"]=study=="tibo" or (study=="genetic" and r["other_study"].startswith("run_"))
        return info

    def path(self,key,study):
        table=study+"_hierarchy" if study in DERIVATIONS or study=="candidate" else "hierarchy"
        records=self.select(f"""WITH RECURSIVE lineage(node,parent,depth,tips,tibo_id) AS (
                SELECT node,parent,depth,tips,tibo_id FROM branches WHERE study=? AND node=?
                UNION ALL SELECT b.node,b.parent,b.depth,b.tips,b.tibo_id FROM branches b JOIN lineage l
                ON l.parent=b.node AND b.study=?) SELECT l.node,l.tibo_id,l.tips,h.lookup,h.zh
                FROM lineage l LEFT JOIN {table} h ON h.source_node=l.node ORDER BY l.depth""",study,key,study)
        ensure(records,"unknown node")
        return records

    def compare(self,terms,study=None):
        study=study or self.primary
        ensure(len(terms)>=2,"at least two samples or clades required")
        keys=[self.resolve(t,study) for t in terms]
        ensure(len(keys)==len(set(keys)),"multiple labels select the same node")
        paths=[self.path(k,study) for k in keys]
        common=[]
        for step in zip(*paths):
            if len({s["node"] for s in step})!=1:
                break
            common.append(step[0])
        return dict(study=study,release=self.version(study),terms=terms,mrca=self.branch(common[-1]["node"],study),
                    shared=common,paths=[dict(term=t,node=k,unique=path[len(common):])
                        for t,k,path in zip(terms,keys,paths)])

    def inspect(self,term,study=None,offset=0,limit=40):
        study=study or self.primary
        table=study+"_hierarchy" if study in DERIVATIONS or study=="candidate" else "hierarchy"
        ensure(0<=offset and 0<limit<=500,"page bounds")
        key=self.resolve(term,study)
        node=self.branch(key,study)
        descendants=self.select(f"""SELECT b.node,b.tibo_id,b.tips,b.sample,h.lookup,h.zh,m.scientific_name
                         FROM branches b LEFT JOIN {table} h ON h.source_node=b.node
                         LEFT JOIN material m ON m.study=b.source AND m.sample=b.sample
                         WHERE b.study=? AND b.parent=? ORDER BY b.leaf_l LIMIT ? OFFSET ?""",study,key,limit,offset)
        total=self.select("SELECT count(*) AS n FROM branches WHERE study=? AND parent=?",study,key)[0]["n"]
        return dict(release=self.version(study),node=node,path=self.path(key,study),total_children=total,
                    children=descendants,next_offset=offset+limit if total>offset+limit else None)


def timeslice(age,scenario,focus=None,dates=DATA/"dates"):
    """Use the original 9,511-tip chronograms only. At a split include the incoming lineage once."""
    ensure(scenario in (154,247) and isfinite(age) and age>=0,"invalid calibration or age")
    t=Index(rows(dates/"tree.tsv.gz"))
    field="age"+str(scenario)
    times={k:float(r[field]) for k,r in t.records.items()}
    ensure(times[t.root]==scenario,"unexpected time root")
    chosen=t.tips
    if focus:
        ensure(focus in t.leaf or focus in t.records,"unknown time-tree node or sample")
        chosen=t.descendants(t.leaf.get(focus,focus))
    target=set(chosen)
    result=[]
    for k in t.pre:
        parent=t.parent[k]
        if t.children[k]:
            ensure(all(times[k]>times[c] for c in t.children[k]),"inconsistent published ages")
        else:
            ensure(times[k]==0,"unexpected tip date")
        if times[k]<=age and (times[parent]>age if parent else age==times[k]):
            count=len(target.intersection(t.descendants(k)))
            if count:
                result.append(dict(id=k,source_node=t.records[k]["source_node"],younger=times[k],
                                   older=times.get(parent),tips=t.n(k),requested_tips=count))
    ensure(sum(r["requested_tips"] for r in result)==(len(chosen) if age<=scenario else 0),"time cut coverage")
    return dict(scenario=field,ma=age,focus=focus or "all",tree="gen.dates",scope="sampled extant descendants",
                status="outside_crown" if age>scenario else "in_scope",count=len(result),branches=result)
