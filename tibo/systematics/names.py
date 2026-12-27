"""Source names remain observations. A candidate match is never an identification."""
from collections import defaultdict, Counter
import json
import re
from . import DATA, GEN, REF, rows, check_file, ensure
from .reference import keyed


class Names:
    def __init__(self, reference, expanded=False):
        self.ref = reference
        self.meta = json.loads((REF/"wcvp_summary.json").read_text())
        self.by_id = keyed(REF/"wcvp_names.tsv.gz","plant_name_id")
        if expanded:
            more = keyed(DATA/"reference"/"additional.tsv.gz","plant_name_id")
            lookup = json.loads((DATA/"reference"/"lookup.json").read_text())
            ensure(lookup["source"]==self.meta["source"] and lookup["additional_names"]==len(more)
                   and not more.keys() & self.by_id.keys(),"reference index edition")
            self.by_id.update(more)
            self.meta["sampling_inputs"][lookup["dataset"]]=lookup["sha256"]
            self.meta["names_loaded"]+=len(more)
        self.genera = keyed(REF/"wcvp_genera.tsv.gz","wcvp_id")
        self.audits = keyed(DATA/"parent_audit.tsv","wcvp_id")
        self.by_name = defaultdict(list)
        self.by_genus = {}
        self.related = defaultdict(list)
        self.check()

    def check(self):
        ensure(len(self.genera)==self.meta["accepted_genera"] and
               len(self.by_id)==self.meta["names_loaded"] and not self.meta["dangling"],"index coverage")
        ensure(set(self.audits)==set(self.meta["isolated"]),"WCVP parent quarantine drift")
        ensure(all(check_file((DATA/"kew4" if p=="kew4_samples.tsv.gz" else GEN)/p)==sha
                   for p,sha in self.meta["sampling_inputs"].items()),
               "changed sample file: regenerate WCVP index")
        for wid,row in self.by_id.items():
            self.by_name[row["taxon_name"]].append(wid)
            for col in ("accepted_plant_name_id","parent_plant_name_id","basionym_plant_name_id"):
                ensure(not row[col] or row[col] in self.by_id, f"name pointer {wid} {col}")
            if row["accepted_plant_name_id"] and row["accepted_plant_name_id"]!=wid:
                self.related[row["accepted_plant_name_id"]].append(wid)
            if wid in self.audits:
                ensure(row["taxon_name"]==self.audits[wid]["name"],"wrong quarantined row")
            elif row["taxon_status"]=="Accepted":
                ensure(row["accepted_plant_name_id"]==wid, "missing self identifier")
                if row["taxon_rank"]!="Genus":
                    p = self.by_id.get(row["parent_plant_name_id"],{})
                    ensure(p.get("taxon_status")=="Accepted" and p["genus"]==row["genus"] and
                           p["family"]==row["family"] and p["taxon_rank"]==(
                            "Genus" if row["taxon_rank"]=="Species" else "Species"), f"unreviewed parent {wid}")
        for wid,gen in self.genera.items():
            raw = self.by_id[wid]
            ensure(raw["taxon_rank"]=="Genus" and raw["taxon_status"]=="Accepted" and
                   raw["taxon_name"]==gen["name"] and raw["family"]==gen["source_family"], "genus record")
            ensure(gen["name"] not in self.by_genus,"ambiguous accepted genus")
            self.by_genus[gen["name"]]=wid
            fam,reason,where = self.ref.projection(gen["source_family"],gen["genus"],wid)
            ensure(reason!="unmapped","unmapped accepted genus")
            gen.update(target_family=fam,method=reason,locator=where)
        ensure(self.ref.exceptions.keys()<=self.genera.keys(),"unused genus transfers")
        for entry in json.loads((DATA/"species_names.json").read_text())["records"]:
            target = self.by_id[entry["wcvp_id"]]
            ensure(target["taxon_name"]==entry["accepted"] and
                   target["taxon_authors"]==entry["authors"] and target["family"]==entry["family"] and
                   target["taxon_status"]=="Accepted" and target["taxon_rank"]=="Species" and
                   entry["lsid"].endswith(":"+target["ipni_id"]),"curated names drift")
            for syn in entry["synonyms"]:
                item = self.by_id[syn["wcvp_id"]]
                ensure(item["taxon_name"]==syn["name"] and item["accepted_plant_name_id"]==entry["wcvp_id"],
                       "curated synonym drift")

    def binding(self, name):
        """Conservative, exact submitted-name linkage. No spelling repairs or first-hit logic."""
        ids = self.by_name.get(name,[])
        state,accepted = "no_exact_match",""
        if not is_binomial(name):
            state = "not_binomial"
        elif len(ids)>1:
            state = "ambiguous"
        elif ids:
            raw = self.by_id[ids[0]]
            candidate = self.by_id.get(raw["accepted_plant_name_id"],{})
            if ids[0] in self.audits or candidate.get("plant_name_id") in self.audits:
                state = "quarantined"
            elif raw["taxon_status"] not in ("Accepted","Synonym"):
                state = "excluded_status"
            elif (candidate.get("taxon_status")!="Accepted" or candidate.get("taxon_rank")!="Species"
                  or raw["taxon_rank"]!="Species"):
                state = "incompatible_rank_or_target"
            else:
                state,accepted = raw["taxon_status"].lower(),candidate["plant_name_id"]
        return dict(match=state,candidate_ids=",".join(ids),accepted_id=accepted)

    def classify(self, record):
        """Project a *source label* into a navigation index. It cannot set genetic membership."""
        family, genus = record.get("family",""),record.get("genus","")
        binding = self.binding(record["scientific_name"])
        assigned,method,locator = self.ref.projection(family,genus)
        wid = binding["accepted_id"]
        g = self.genera.get(self.by_id[wid]["parent_plant_name_id"]) if wid else None
        if not assigned and method=="unmapped" and g:
            assigned,method,locator = g["target_family"],"name_candidate","WCVP v16 "+wid
        diff = bool(assigned and g and assigned!=g["target_family"])
        return dict(**binding,ref_family=assigned,ref_order=self.ref.families.get(assigned,""),
                    ref_method=method,ref_locator=locator,ref_discordance=int(diff))


_BINOMIAL = re.compile(r"[A-Z][a-z-]+ [a-z][a-z-]+")
def is_binomial(name):
    return bool(_BINOMIAL.fullmatch(name)) and name.split()[-1] not in (
        "sp","spp","spec","unknown","indet","cf","aff","nov","hybrid","undetermined")
