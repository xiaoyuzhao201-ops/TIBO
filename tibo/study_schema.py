"""Closed TEL records for versioned specimen registers and comparisons.

The data source may be an attached table. The table, its role, and the
branch or observation drawn from it stay separate in the reference graph.
"""

KINDS = {
    "evidenceFiles": "evidenceFile",
    "registrations": "registration",
    "studyPlans": "studyPlan",
    "classifications": "classification",
    "memberSets": "memberSet",
    "reidentifications": "reidentification",
    "quartetPanels": "quartetPanel",
    "branchDecisions": "branchDecision",
    "quartetTransitions": "quartetTransition",
    "historyProfiles": "historyProfile",
    "formProfiles": "formProfile",
    "researchBundles": "researchBundle",
}

TARGETS = {
    "registrations": {"table": "evidenceFiles", "predecessor": "registrations"},
    "studyPlans": {
        "registration": "registrations",
        "alternateRegistrations": "registrations",
        "prior": "studyPlans",
    },
    "classifications": {
        "study": "studyPlans",
        "registration": "registrations",
        "topology": "evidenceFiles",
        "contractionOf": "classifications",
        "projectionOf": "classifications",
    },
    "reidentifications": {
        "study": "studyPlans",
        "group": "memberSets",
        "original": "registrations",
        "target": "registrations",
    },
    "quartetPanels": {
        "study": "studyPlans",
        "matrix": "evidenceFiles",
        "measurements": "evidenceFiles",
    },
    "branchDecisions": {
        "study": "studyPlans",
        "group": "memberSets",
        "working": "classifications",
        "strict": "classifications",
        "starting": "classifications",
        "priorStrict": "classifications",
    },
    "quartetTransitions": {
        "study": "studyPlans",
        "basis": "studyPlans",
        "claims": "branchDecisions",
        "test": "quartetPanels",
    },
    "historyProfiles": {"study": "studyPlans", "classification": "classifications"},
    "formProfiles": {"study": "studyPlans", "classification": "classifications"},
    "researchBundles": {
        "plans": "studyPlans",
        "registrations": "registrations",
        "classifications": "classifications",
    },
}


def references(kind, obj):
    if kind == "studyPlans":
        for i, b in enumerate(obj["bindings"]):
            yield f"bindings.{i}.file", b["file"], "evidenceFiles"
    if kind == "branchDecisions":
        for i, case in enumerate(obj["comparisons"]):
            for zone in ("base", "nearLeft", "nearRight", "common"):
                if zone in case:
                    yield f"comparisons.{i}.{zone}", case[zone], "quartetPanels"
        for i, entry in enumerate(obj["extensions"]):
            for field in ("unique", "low", "high"):
                if field in entry:
                    yield f"extensions.{i}.{field}", entry[field], "memberSets"
            if "proof" in entry:
                yield f"extensions.{i}.proof", entry["proof"], "evidenceFiles"


def declare():
    from .schema import BASE, HASH, ID, LINKS, NAT, PAIR, TEXT, array, enum, record

    pos = {"type": "integer", "minimum": 1}
    boolean = {"type": "boolean"}
    digits = {"type": "string", "pattern": "^(0|[1-9][0-9]*)$", "not": {"pattern": "[^0-9]"}}
    yes = {"const": True}
    versions = record({"release": ID, "tel": TEXT, "digest": HASH})
    bind = record({"role": ID, "file": ID})
    rule = record(
        {
            "weight": enum("equal_loci equal_rows"),
            "denominator": {"const": "include_unresolved"},
            "coverage": {"const": "observed_all_four"},
            "minimum": {"const": 2},
            "majority": {"const": "strict_after_any_one_omission"},
            "partition": enum("alternate_original_order not_reported"),
        }
    )
    block = record({"unit": ID, "inside": LINKS, "outside": LINKS})
    extension = record(
        {"layer": enum("working strict"), "status": enum("one many none"), "ways": digits},
        {
            "unique": ID,
            "low": ID,
            "high": ID,
            "conflict": TEXT,
            "proof": ID,
            "hops": NAT,
            "conflictingTarget": TEXT,
            "sharedUnit": ID,
        },
    )
    outcome = enum("supports insufficient counter not_tested")
    labels = enum("xz xy yz")
    orientation = enum("xz xy yz missing single mixed")
    result = record(
        {
            "side": enum("left right"),
            "window": enum("M S N E"),
            "usable": NAT,
            "direction": orientation,
            "even": orientation,
            "odd": orientation,
            "nEven": NAT,
            "nOdd": NAT,
        }
    )
    contest = record(
        {
            "candidate": HASH,
            "opponent": HASH,
            "branches": array(TEXT, 1),
            "leftAncestor": TEXT,
            "rightAncestor": TEXT,
            "base": ID,
            "nearLeft": ID,
            "nearRight": ID,
        },
        {"common": ID},
    )
    witness = record(
        {
            "locus": TEXT,
            "x": pos,
            "z": pos,
            "y": pos,
            "d": pos,
            "left": labels,
            "right": labels,
            "leftTree": TEXT,
            "rightTree": TEXT,
            "runs": array(TEXT, 4),
        }
    )
    proportions = record({"numerator": digits, "denominator": digits})
    sampling = record(
        {
            "kind": enum("published locus_fit anchor historical one_history unique minimal_witness"),
            "policy": ID,
            "linked": boolean,
            "full": pos,
            "units": pos,
            "records": pos,
            "coding": pos,
            "material": ID,
            "mrca": TEXT,
            "outside": NAT,
            "boundary": enum("exact compatible crossing"),
            "topology": HASH,
        }
    )
    return {
        "evidenceFile": record(
            {
                **BASE,
                "file": TEXT,
                "media": enum("tsv json jsonl newick markdown"),
                "compression": enum("plain gzip"),
                "digestOf": {"const": "uncompressed_bytes"},
                "digest": HASH,
                "bytes": pos,
            },
            {"columns": array(TEXT, 1), "rowCount": NAT, "keys": array(TEXT, 1)},
        ),
        "registration": record(
            {
                **BASE,
                "policy": ID,
                "table": ID,
                "unitColumn": TEXT,
                "reference": TEXT,
                "recordCount": pos,
                "anchorCount": pos,
                "unitCount": pos,
                "universe": HASH,
                "partition": HASH,
                "anchors": HASH,
            },
            {"predecessor": ID},
        ),
        "studyPlan": record(
            {
                **BASE,
                "version": TEXT,
                "title": PAIR,
                "method": PAIR,
                "geometry": enum(
                    "anchor_fit registration original_sides intersections exterior extension joint_members histories replacement matched_change"
                ),
                "prior": array(ID),
                "bindings": array(bind, 1),
            },
            {
                "registration": ID,
                "alternateRegistrations": LINKS,
                "criterion": rule,
                "scopes": array(TEXT, 1),
            },
        ),
        "classification": record(
            {
                **BASE,
                "study": ID,
                "registration": ID,
                "topology": ID,
                "root": ID,
                "terminals": pos,
                "groups": NAT,
                "space": enum("anchors units"),
                "layer": enum("working strict replicated challenged historical"),
                "window": ID,
            },
            {
                "contractionOf": ID,
                "projectionOf": ID,
                "membershipView": ID,
                "memberColumns": array(TEXT, 1),
            },
        ),
        "memberSet": record(
            {**BASE, "space": enum("anchors records"), "records": LINKS, "signature": HASH}
        ),
        "reidentification": record(
            {
                **BASE,
                "study": ID,
                "group": ID,
                "original": ID,
                "target": ID,
                "state": enum("split exact compatible crossing"),
            },
            {
                "blockers": array(block, 1),
                "olderViews": NAT,
                "derivedViews": NAT,
                "addedAnchors": NAT,
                "model": ID,
                "common": ID,
                "onlyGroup": ID,
                "onlyOther": ID,
                "opponent": ID,
            },
        ),
        "quartetPanel": record(
            {
                **BASE,
                "study": ID,
                "matrix": ID,
                "measurements": ID,
                "digest": HASH,
                "x": pos,
                "z": pos,
                "y": pos,
                "d": pos,
                "windows": array(result, 8),
            }
        ),
        "branchDecision": record(
            {
                **BASE,
                "study": ID,
                "group": ID,
                "node": TEXT,
                "working": ID,
                "strict": ID,
                "starting": ID,
                "priorStrict": ID,
                "sourceStrict": boolean,
                "earlierDispute": boolean,
                "projection": enum("universe empty singleton displayed compatible crossing"),
                "visible": NAT,
                "opponents": NAT,
                "tests": NAT,
                "matched": outcome,
                "native": outcome,
                "decision": outcome,
                "keepWorking": boolean,
                "keepStrict": boolean,
                "comparisons": array(contest),
                "extensions": array(extension, 1),
            },
            {"halves": boolean},
        ),
        "quartetTransition": record(
            {
                **BASE,
                "study": ID,
                "basis": ID,
                "test": ID,
                "claims": LINKS,
                "matchedLeft": orientation,
                "matchedRight": orientation,
                "nativeLeft": orientation,
                "nativeRight": orientation,
                "loci": pos,
                "usable": pos,
                "choices": pos,
                "stable": NAT,
                "switched": NAT,
                "toUnresolved": NAT,
                "fromUnresolved": NAT,
                "unresolved": NAT,
                "minimumSwitches": NAT,
                "first": witness,
            },
            {"directMean": proportions, "directMinimum": proportions},
        ),
        "historyProfile": record(
            {
                **BASE,
                "study": ID,
                "view": TEXT,
                "traitCode": ID,
                "coverage": ID,
                "observed": NAT,
                "unknown": NAT,
                "observations": enum("observed no_observations"),
                "root": enum("0 1 free"),
                "costGain": pos,
                "costLoss": pos,
            },
            {
                "classification": ID,
                "score": NAT,
                "sampling": sampling,
                "stateCounts": record({"0": NAT, "1": NAT}),
                "optima": array(record({"root": enum("0 1"), "gains": NAT, "losses": NAT}), 1),
            },
        ),
        "formProfile": record(
            {
                **BASE,
                "study": ID,
                "view": TEXT,
                "traitCode": {"const": "author_form"},
                "coverage": ID,
                "observed": NAT,
                "unknown": NAT,
                "observations": enum("observed no_observations"),
                "root": enum("0 1 free"),
                "cost": enum("equal ordered"),
                "score": NAT,
                "sampling": sampling,
                "stateCounts": record({str(i): NAT for i in range(4)}),
                "optima": array(
                    record(
                        {
                            "root": enum("0 1 2 3"),
                            "fromLand": NAT,
                            "fromEmergent": NAT,
                            "fromSubmerged": NAT,
                            "exits": NAT,
                        }
                    ),
                    1,
                ),
            },
            {"classification": ID},
        ),
        "researchBundle": record(
            {
                **BASE,
                "profile": {"const": "linked-studies-1"},
                "publicRelease": ID,
                "parent": versions,
                "plans": LINKS,
                "registrations": LINKS,
                "classifications": LINKS,
                "content": HASH,
                "closed": yes,
            }
        ),
    }
