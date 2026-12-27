"""Human-maintainable source for the published Draft 2020-12 schema."""
from . import VERSION
from .change_model import CHANGE_EXTRA
from .study_schema import KINDS as RESEARCH, declare as study_types


def record(required, optional=None):
    return {"type": "object", "additionalProperties": False,
            "properties": {**required, **(optional or {})}, "required": list(required)}


def array(items, minimum=0):
    return {"type": "array", "items": items, "uniqueItems": True, "minItems": minimum}


def enum(names):
    return {"enum": names.split()}


def ref(name):
    return {"$ref": "#/$defs/" + name}


TEXT = {"type": "string", "pattern": r"\S"}
ID = {"type": "string", "pattern": "^[a-z][a-z0-9._-]{1,79}$", "not":{"pattern":"[^a-z0-9._-]"}}
NAT = {"type": "integer", "minimum": 0}
AGE = {"type": "number", "minimum": 0}
PAIR = record({"zh": TEXT, "en": TEXT})
LINKS = array(ID, 1)
BASE = {"id": ID, "evidence": LINKS}
TYPES = {
    "citation": record({"id": ID, "title": TEXT, "authors": TEXT, "year": NAT,
                        "locator": TEXT, "url": TEXT, "version": TEXT, "license": TEXT,
                        "method": PAIR, "scope": PAIR, "group": ID}, {"dependsOn": LINKS}),
    "line": record({"id": ID, "source": ID, "where": TEXT, "note": PAIR,
                    "basis": enum("observation computation interpretation synthesis metadata synthetic"),
                    "stance": enum("support challenge inconclusive context"),
                    "extraction": enum("manual programmatic fixture"),
                    "review": enum("ai-checked human-reviewed unreviewed synthetic")}),
    "taxon": record({**BASE, "latin": TEXT, "rank": enum("species family clade order"),
                     "label": PAIR, "aliases": array(TEXT)}, {"family": ID}),
    "metric": record({**BASE, "target": ID, "axis": enum("topology monophyly concordance time "
                     "ancestry occurrence position order sequence function causality"),
                     "measure": enum("BS LPP q1 q2 q3 pp1 ICA QC QD QI raw posterior gCF sCF"),
                     "value": {"type": ["number", "null"]}, "method": TEXT, "definition": PAIR}),
    "time": record({"estimate": AGE, "model": TEXT, "evidence": LINKS},
                   {"younger": AGE, "older": AGE, "interval": enum("HPD95 CI95 CI90 reported")}),
    "tree": record({**BASE, "title": PAIR, "description": PAIR, "short": TEXT,
                    "scope": enum("species family clade order"), "model": TEXT}),
    "node": record({"id": ID, "tree": ID, "parent": {"anyOf": [ID, {"type": "null"}]},
                    "label": PAIR}, {"taxon": ID, "extra": {"const": True}, "disputed": {"const": True},
                                    "times": array(ref("time"), 1)}),
    "observation": record({**BASE, "taxon": ID, "trait": ID, "value": ID, "note": PAIR}),
    "reference": record({**BASE, "version": TEXT, "alphabet": enum("abstract DNA RNA protein"),
                         "accession": TEXT, "length": NAT}),
    "state": {"oneOf": [
        record({"type": {"const": "literal"}, "value": {"type": "string"}}),
        record({"type": {"const": "unknown"}}),
        record({"type": {"const": "candidates"}, "values": array(TEXT, 1)}),
        record({"type": {"const": "distribution"}, "weights":
               {"type": "object", "propertyNames": TEXT, "minProperties": 1,
                "additionalProperties": {"type": "number", "minimum": 0, "maximum": 1}}}),
        record({"type": {"const": "interval"}, "min": NAT, "max": NAT}),
        record({"type": {"const": "partial"}, "known": TEXT, "detail": TEXT})]},
    "change": record({**BASE, "reference": ID, "start": NAT, "end": NAT,
                      "system": {"const": "0-based-half-open"}, "orientation": enum("+ -"),
                      "kind": enum("substitution insertion deletion duplication inversion translocation "
                                   "copy_number rearrangement"),
                      "before": ref("state"), "after": ref("state"),
                      "meaning": enum("observed inferred")}, {"homology": TEXT, "external": TEXT}),
    "event": record({**BASE, "title": PAIR, "claim": PAIR, "gap": PAIR, "kind": ID,
                     "level": {"type": "integer", "minimum": 0, "maximum": 4},
                     "knowledge": enum("A B C"), "taxa": LINKS},
                    {"changes": LINKS, "observations": LINKS, "times": array(ref("time"), 1)}),
    "reticulation": record({**BASE, "tree": ID, "donor": ID, "recipient": ID,
                            "gamma": {"type":"number","exclusiveMinimum":0,"exclusiveMaximum":1},
                            "model": TEXT, "note": PAIR}),
    "placement": record({**BASE, "event": ID, "tree": ID, "nodes": LINKS,
                         "mode": enum("stem lineage candidates"), "note": PAIR}),
    "relation": record({**BASE, "from": ID, "to": ID, "predicate": enum(
        "includes precedes simultaneous unordered inherits homologous independent parallel convergent "
        "requires conditional compensates reverses replaces associated causes exclusive competes "
        "maintains secondary relaxation context possible_match"), "note": PAIR},
        {"warrant": TEXT})
}
LEGACY = dict(sources="citation", evidence="line", taxa="taxon", trees="tree", nodes="node",
                   observations="observation", references="reference", changes="change",
                   events="event", placements="placement", relations="relation", metrics="metric", reticulations="reticulation")
# TEL 0.2. The old branch keeps its original field restrictions.
P = {"type":"number","minimum":0,"maximum":1}
POS = {"type":"number","exclusiveMinimum":0}
HASH = {"type":"string","pattern":"^[0-9a-f]{64}$","maxLength":64}
LITERALS = array(TEXT,1)
MATRIX = lambda item: {"type":"array","minItems":1,"items":
                       {"type":"array","minItems":1,"items":item}}
TYPES.update({
    "detailedChange":record({**TYPES["change"]["properties"]}, CHANGE_EXTRA),
    "homology":record({**BASE,"from":ID,"to":ID,"sourceStart":NAT,"sourceEnd":NAT,
                       "targetStart":NAT,"targetEnd":NAT,"orientation":enum("+ -"),
                       "mode":enum("exact candidate partial")}),
    "trait":record({**BASE,"label":PAIR,"domain":LINKS,"definition":PAIR},
                   {"missing":LINKS,"ontology":TEXT}),
    "organism":record({**BASE,"taxon":ID,"label":TEXT,
                      "kind":enum("individual voucher sample cultivar accession")},{"references":LINKS}),
    "population":record({**BASE,"taxon":ID,"scope":PAIR},{"members":LINKS}),
    "extent":record({**BASE,"format":{"const":"mrca-records-1"},"reference":ID,"focal":ID,
                     "consensus":ID,"inputs":array(ID,2),"registryFile":TEXT,"registryDigest":HASH,
                     "file":TEXT,"digest":HASH,"recordCount":NAT,"interpretation":PAIR,
                     "settings":array(record({"key":ID,"assumptions":PAIR}),1)}),
    "genealogy":record({**BASE,"title":PAIR,"scope":enum("nuclear plastid gene organelle derived"),
                        "treeFile":TEXT,"sampleFile":TEXT,"treeDigest":HASH,"sampleDigest":HASH,
                        "sampleCount":NAT,"nodeCount":NAT,"interpretation":PAIR},
                       {"uses":LINKS,"timeFile":TEXT,"timeDigest":HASH}),
    "lineage":record({**BASE,"label":PAIR,"scope":PAIR},
                    {"node":ID,"genealogy":ID,"anchor":TEXT,"taxa":LINKS,
                     "parents":array(record({"lineage":ID,"evidence":LINKS},
                                             {"weight":P,"region":TEXT}),1)}),
    "biologicalState":record({**BASE,"subject":ID,"trait":ID,"value":ref("state"),
                         "status":enum("observed inferred reconstructed hypothesis unknown"),
                         "note":PAIR},{"observations":LINKS,"reconstruction":ID}),
    "structure":record({**BASE,"kind":enum("substitution indel inversion duplication translocation copy_number rearrangement"),
                     "meaning":enum("observed inferred"),"references":LINKS,
                     "direction":enum("unknown relative polarized"),"stateBefore":ref("state"),
                     "stateAfter":ref("state"),"context":PAIR,"uncertainty":PAIR,
                     "size":record({"unit":enum("bp kb copies"),"value":POS,
                                    "precision":enum("reported approximate")})},
                     {"reportedPoint":record({"reference":ID,"position":NAT,"origin":enum("zero one unknown"),
                                              "anchor":enum("left right unknown")}),
                      "junctions":array(record({"label":TEXT,"unit":enum("bp kb"),"resolution":TEXT},
                                                {"minimum":NAT,"maximum":NAT}),1),
                      "events":LINKS,"observations":LINKS,"nestedIn":ID}),
    "hypothesis":record({**BASE,"title":PAIR,"claim":PAIR,"prediction":PAIR,"test":PAIR,
                         "basis":enum("author synthesis model open"),
                         "targets":LINKS},{"alternatives":LINKS,"contrary":LINKS}),
    "projection":record({**BASE,"event":ID,"lineage":ID,
                       "status":enum("candidate compatible conflict unresolved"),"note":PAIR},
                       {"matches":array(record({"sample":TEXT,"name":TEXT,"identity":enum("same_label verified")}),1)}),
    "temporal":record({**BASE,"subject":ID,"method":TEXT,"unit":{"const":"Ma"},
                       "kind":enum("bounded minimum maximum distribution fossil")},
                       {"younger":AGE,"older":AGE,
                        "calibration":record({"fossil":TEXT,"placement":TEXT,"alternative":TEXT,
                            "status":enum("treepl_explicit reported_only"),"samples":array(TEXT,2),
                            "sourceRecord":TEXT},{"flags":TEXT}),
                        "points":array(record({"age":AGE,"probability":P}),1)}),
    "reconstruction":record({**BASE,"tree":ID,"trait":ID,"states":LINKS,
                             "observations":LINKS,"code":{"type":"object","minProperties":1,
                                 "propertyNames":ID,"additionalProperties":LINKS},
                             "method":enum("sankoff posterior"),"assumptions":PAIR},
                            {"costs":MATRIX(NAT),"root":LINKS,
                             "prior":{"type":"array","items":P,"minItems":1},
                             "transitions":MATRIX(P)}),
    "materialObservation":record({**TYPES["observation"]["properties"]},
          {"material":ID,"sampled":record({"unit":enum("reads individuals copies"),"count":{"type":"integer","minimum":1},
                   "fractions":{"type":"object","minProperties":1,"propertyNames":ID,"additionalProperties":P},
                   "precision":enum("published_rounded exact")})}),
    "partialReference":record({**BASE,"version":TEXT,"alphabet":enum("DNA RNA protein"),
           "assembly":TEXT,"region":TEXT,"length":{"type":"null"},"reason":PAIR}),
    "identifiedReference":{"oneOf":[ref("reference"),ref("partialReference")]},
    "event2":record({k:v for k,v in TYPES["event"]["properties"].items() if k in TYPES["event"]["required"]},
           {**{k:v for k,v in TYPES["event"]["properties"].items() if k not in TYPES["event"]["required"]},
            "organisms":LINKS}),
    "matrix":record({**BASE,"genealogy":ID,"anchor":TEXT,"file":TEXT,"digest":HASH,
                     "sampleCount":NAT,"format":{"const":"habitat-tsv-1"},"assumptions":PAIR}),
    "matrixModel":record({**BASE,"matrix":ID,"trait":ID,"states":LINKS,"scope":enum("all screened direct direct_screened"),
                       "field":enum("marine marine_broad submerged"),"method":{"const":"sankoff"},
                       "costs":MATRIX(NAT),"assumptions":PAIR},{"root":LINKS}),
    "clockModel":record({**BASE,"matrix":ID,"trait":ID,"states":LINKS,"scope":enum("all screened direct direct_screened"),
                      "field":enum("marine marine_broad submerged"),"method":{"const":"symmetric_ctmc"},
                      "clock":enum("age154 age247"),"prior":{"type":"array","items":P,"minItems":2,"maxItems":2},
                      "assumptions":PAIR}),
    "alignedMatrix":record({**BASE,"genealogy":ID,"sourceMatrix":ID,"anchor":TEXT,"file":TEXT,"digest":HASH,
        "sampleCount":NAT,"format":{"const":"same-material-1"},"assumptions":PAIR}),
    "matrixSpec":{"oneOf":[ref("matrix"),ref("alignedMatrix")]},
    "softModel":record({**BASE,"matrix":ID,"trait":ID,"states":LINKS,"scope":enum("all screened direct direct_screened"),
        "field":enum("marine marine_broad submerged"),"method":{"const":"binary_refinements"},
        "costs":MATRIX(NAT),"assumptions":PAIR},{"root":LINKS}),
    "jointModel":record({**BASE,"extent":ID,"anchor":TEXT,"matrices":array(ID,1),"trait":ID,
        "file":TEXT,"digest":HASH,"format":{"const":"positive-restrictions-1"},
        "states":LINKS,"scope":enum("all screened direct direct_screened"),
        "field":enum("marine marine_broad submerged"),"method":{"const":"joint_binary"},
        "costs":MATRIX(NAT),"assumptions":PAIR},{"root":LINKS}),
    "ensemble":record({**BASE,"reference":ID,"format":{"const":"local-quartets-1"},
        "locusCount":{"type":"integer","minimum":1},"externalCount":NAT,"assumptions":PAIR,
        "files":record({k:record({"file":TEXT,"digest":HASH}) for k in
                        ("manifest","outgroups","topologies","evidence","quartets")})}),
    "locusMetric":record({**TYPES["metric"]["properties"],"ensemble":ID,
        "measure":enum("gCF q1 q2 q3"),"axis":{"const":"concordance"}}),
    "metric05":{"oneOf":[ref("metric"),ref("locusMetric")]},
    "model04":{"oneOf":[ref("currentModel"),ref("jointModel")]},
    "currentModel":{"oneOf":[ref("modelSpec"),ref("softModel")]},
    "modelSpec":{"oneOf":[ref("reconstruction"),ref("matrixModel"),ref("clockModel")]}
})
# The optional homology string and external descriptor keep their optional status.
TYPES["detailedChange"]["required"]=TYPES["change"]["required"]
EXTENDED = dict(traits="trait",organisms="organism",populations="population",
                genealogies="genealogy",lineages="lineage",states="biologicalState",
                homologies="homology",structures="structure",hypotheses="hypothesis",
                projections="projection",temporal="temporal",matrices="matrix",reconstructions="modelSpec")
V02={**LEGACY,**EXTENDED,"changes":"detailedChange","observations":"materialObservation",
             "references":"identifiedReference","events":"event2"}


V03={**V02,"matrices":"matrixSpec","reconstructions":"currentModel"}
V04={**V03,"extents":"extent","reconstructions":"model04"}


V05={**V04,"ensembles":"ensemble","metrics":"metric05"}
TYPES.update({
    "polyEnsemble":record({**TYPES["ensemble"]["properties"],"format":{"const":"local-quartets-2"}},
                          {"contractionOf":ID}),
    "panelSpec":{"oneOf":[ref("ensemble"),ref("polyEnsemble")]},
    "unresolvedMetric":record({**TYPES["locusMetric"]["properties"],"measure":{"const":"qU"}}),
    "metric06":{"oneOf":[ref("metric05"),ref("unresolvedMetric")]},
})
V06={**V05,"ensembles":"panelSpec","metrics":"metric06"}
TYPES.update({
    "recount":record({**TYPES["ensemble"]["properties"],"recountOf":ID}),
    "panel07":{"oneOf":[ref("panelSpec"),ref("recount")]},
    "fit":record({**BASE,"format":{"const":"quartet-search-1"},"ensemble":ID,
        "screened":ID,"comparisons":array(ID),"pivot":{"type":"integer","minimum":1},
        "clusters":{"type":"integer","minimum":1},"partitions":{"type":"integer","minimum":1},
        "objective":{"const":"shared_unrooted_quartets"},"score":NAT,"total":{"type":"integer","minimum":1},
        "solutions":{"type":"integer","minimum":1},"assumptions":PAIR,
        "files":record({k:record({"file":TEXT,"digest":HASH}) for k in
                       ("weights","fitted","deletions","branches","deviations")})}),
})
V07={**V06,"ensembles":"panel07","inferences":"fit"}
TYPES.update({
    "selection":record({"file":TEXT,"digest":HASH,"column":TEXT,"equals":TEXT,
                        "rows":{"type":"integer","minimum":1}}),
    "line08":record(TYPES["line"]["properties"],{"records":array(ref("selection"),1)}),
    "lineageEvent":record({
         **{k:TYPES["event2"]["properties"][k] for k in TYPES["event2"]["required"]},
         "taxa":{"type":"array","maxItems":0},"lineage":ID,"location":{"const":"incoming"},
         "reportedAs":TEXT,"source":ID,"knowledge":enum("B C"),
         "level":{"type":"integer","minimum":1,"maximum":4}},
         {"times":array(ref("time"),1)}),
    "event08":{"oneOf":[ref("event2"),ref("lineageEvent")]},
})
V08={**V07,"events":"event08","evidence":"line08"}
TYPES.update({
    "inducedPanel":record({**TYPES["ensemble"]["properties"],"format":{"const":"local-quartets-2"},
                           "inducedFrom":ID},{"contractionOf":ID}),
    "panel09":{"oneOf":[ref("panel07"),ref("inducedPanel")]},
})
V09={**V08,"ensembles":"panel09"}
TYPES.update({
    "conditionalFit":record({**TYPES["fit"]["properties"],"format":{"const":"quartet-search-2"},
          "boundary":{"const":"reference_vs_external"},
          "traceback":{"const":"first_optimal_row"},
          "retention":{"const":"forced_full_single_and_blocks"}}),
    "fit10":{"oneOf":[ref("fit"),ref("conditionalFit")]},
    "forest":record({**{k:TYPES["genealogy"]["properties"][k] for k in TYPES["genealogy"]["required"]},
                     "format":{"const":"disjoint-blocks-1"},"boundary":{"const":"no_interblock_ancestry"},
                     "blockCount":{"type":"integer","minimum":1}},{"uses":LINKS,"restrictionOf":ID}),
    "genealogy10":{"oneOf":[ref("genealogy"),ref("forest")]},
    "tipMatrix":record({**TYPES["matrix"]["properties"],"format":{"const":"tip-states-1"},"traits":LINKS}),
    "tipModel":record({**BASE,"matrix":ID,"trait":ID,"states":array(ID,2),
              "method":{"const":"categorical_sankoff"},"costs":MATRIX(NAT),"assumptions":PAIR},{"root":LINKS}),
    "matrix10":{"oneOf":[ref("matrixSpec"),ref("tipMatrix")]},
    "model10":{"oneOf":[ref("model04"),ref("tipModel")]},
})
V10={**V09,"genealogies":"genealogy10","inferences":"fit10","matrices":"matrix10","reconstructions":"model10"}


ARTIFACT=record({"file":TEXT,"digest":HASH})
TYPES.update({
    "domainFit":record({"key":ID,"files":record({k:ARTIFACT for k in ("tree","choices","bounds")})}),
    "supplement":record({"criterion":{"const":"fixed_port_and_mobile_veto"},
                         "files":record({k:ARTIFACT for k in ("candidates","support","checks","verdicts")})}),
    "extension":record({**BASE,"format":{"const":"edge-domain-1"},
        "reference":ID,"focal":ID,"anchor":ID,"inputs":array(ID,2),"panels":LINKS,"primary":LINKS,
        "consensus":ID,"recordCount":{"type":"integer","minimum":3},
        "candidateSet":{"const":"independent_hull"},"retention":{"const":"universal_endpoints_no_peer_crossing"},
        "variants":array(ref("domainFit"),1),"interpretation":PAIR,
        "files":record({"registry":ARTIFACT,"decisions":ARTIFACT},{"artifacts":ARTIFACT})},
        {"fit":ID,"conditioned":ID,"supplement":ref("supplement")}),
})
V11={**V10,"extensions":"extension"}

TYPES.update({
    "agreementFit":record({"key":ID,"files":record({k:ARTIFACT for k in ("profiles","bounds")})}),
    "withdrawal":record({"study":ID,"files":record({"decisions":ARTIFACT})}),
    "agreementProof":record({"criterion":{"const":"maximal_support_per_profile"},
        "sensitivity":{"const":"omit_one_if_other_observed"},"trials":array(ref("agreementFit"),1),
        "withdrawals":array(ref("withdrawal"),1),
        "files":record({k:ARTIFACT for k in ("decisions","stability")})}),
    "extension12":{**TYPES["extension"],"properties":{**TYPES["extension"]["properties"],
         "compatible":ID,"agreement":ref("agreementProof")}},
})
V12={**V11,"extensions":"extension12"}
TYPES.update({
    "bundleFit":record({"key":ID,"files":record({"groups":ARTIFACT,"units":ARTIFACT})}),
    "bundleTest":record({"trials":array(ref("bundleFit"),1),
        "files":record({k:ARTIFACT for k in ("baseline","decisions","dependence")})}),
    "bundleProof":record({"criterion":{"const":"common_edge_in_every_optimum"},
        "withdrawals":{"const":"independent_union"},"files":record({"comparison":ARTIFACT}),
        **{k:ref("bundleTest") for k in ("wide","guarded","compatible")}}),
    "extension13":{**TYPES["extension12"],"properties":{**TYPES["extension12"]["properties"],
         "bundled":ID,"guarded":ID,"combined":ID,"coinsertions":ref("bundleProof")}},
})
V13={**V12,"extensions":"extension13"}
TYPES.update({
    "observedPanel":record({**TYPES["ensemble"]["properties"],"selectedFrom":ID,
         "criterion":{"const":"strict_majority_in_both_alternating_halves"},"coverage":ARTIFACT}),
    "panel14":{"oneOf":[ref("panel09"),ref("observedPanel")]},
})
V14={**V13,"ensembles":"panel14"}

TYPES.update({
    "jointTrial":record({"key":ID,"start":enum("forward reverse"),"weights":enum("pooled balanced"),
         "scans":{"type":"integer","minimum":1},"moves":NAT,"tests":NAT,"mandatory":NAT,"plateau":NAT,
         "projections":array(record({"panel":ID,"tree":ARTIFACT}),2),
         "files":record({k:ARTIFACT for k in ("summary","initial","solution","rounds","positions","scores",
                                              "consensus","kernel","alternatives","ties")})}),
    "assembly":record({**BASE,"format":{"const":"joint-placements-1"},"domains":ID,
         "reference":ID,"panels":array(ID,2),"consensus":ID,"units":NAT,"supplements":NAT,"shared":NAT,
         "groups":NAT,"trials":array(ref("jointTrial"),4),
         "retention":{"const":"projection_intersection_anchored_peer_checked"},
         "criterion":{"const":"no_strict_gain_single_tip"},"assumptions":PAIR,
         "files":record({k:ARTIFACT for k in ("summary","decisions","comparisons","witnesses")})}),
    "historyTrial":record({"key":ID,"kind":enum("required archived published"),
         "size":NAT,"coded":NAT,"positive":NAT,"singleEntryExits":NAT,
         "files":record({k:ARTIFACT for k in ("summary","profile","coding","binary","ratios","four")},
                        {k:ARTIFACT for k in ("masked","triples")})}),
    "spectrum":record({**BASE,"format":{"const":"profile-transition-1"},"assembly":ID,"extent":ID,"control":ID,
         "group":ID,"matrices":array(ID,2),"traits":LINKS,"trials":array(ref("historyTrial"),1),
         "conditioning":{"const":"own_optimum_per_binary_refinement"},
         "missing":{"const":"unobserved_free"},"assumptions":PAIR,
         "files":record({k:ARTIFACT for k in ("single","certificate","offshoots","example","projected",
                        "relaxed","sides","support","counts","paired","pairsSummary")})}),
})
V15={**V14,"assemblies":"assembly","spectra":"spectrum"}
TYPES.update(study_types())
COLLECTIONS={**V15,**RESEARCH}


def collections_for(version):
    if version==VERSION:
        return COLLECTIONS
    if version=="0.15.0":
        return V15
    if version=="0.14.0":
        return V14
    if version=="0.13.0":
        return V13
    if version=="0.12.0":
        return V12
    if version=="0.11.0":
        return V11
    if version=="0.10.0":
        return V10
    if version=="0.9.0":
        return V09
    if version=="0.8.0":
        return V08
    if version=="0.7.0":
        return V07
    if version=="0.6.0":
        return V06
    if version=="0.5.0":
        return V05
    if version=="0.4.0":
        return V04
    if version=="0.3.0":
        return V03
    if version=="0.2.0":
        return V02
    if version in ("0.1.1","0.1.2","0.1.3"):
        return {k:v for k,v in LEGACY.items() if k!="reticulations" or version=="0.1.3"}
    raise ValueError("Unsupported TEL revision")


def layout(v):
    if v==VERSION:
        root=record({"tel":{"const":v},"release":ID,"dataset":enum("synthetic literature"),
             **{k:array(ref(t),1 if k in ("sources","evidence") else 0)
                for k,t in collections_for(v).items()}})
        old=("taxa","trees","nodes")
        root["anyOf"]=[{"properties":{k:{"minItems":1} for k in old}},
                       {"properties":{**{k:{"maxItems":0} for k in old},"researchBundles":{"minItems":1}}}]
        return root
    return record({"tel":{"const":v},"release":ID,"dataset":enum("synthetic literature"),
        **{k:array(ref(t),1 if k in ("sources","evidence","trees","nodes","taxa") else 0)
           for k,t in collections_for(v).items()}})


VERSIONS=("0.1.1","0.1.2","0.1.3","0.2.0","0.3.0","0.4.0","0.5.0","0.6.0","0.7.0","0.8.0","0.9.0","0.10.0","0.11.0","0.12.0","0.13.0","0.14.0","0.15.0",VERSION)
SCHEMA={"$schema":"https://json-schema.org/draft/2020-12/schema","title":"TEL "+VERSION,
        "$defs":TYPES,"type":"object","required":["tel"],"properties":{"tel":{"enum":list(VERSIONS)}},
        "allOf":[{"if":{"properties":{"tel":{"const":v}}},"then":layout(v)} for v in VERSIONS]}
