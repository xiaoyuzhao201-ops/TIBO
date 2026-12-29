"""Build, attach and verify versioned TEL 0.16 research documents."""

import gzip
import json
from hashlib import sha256
from pathlib import Path

from . import ROOT
from .notation import encode
from .schema import collections_for
from .study_catalog import LANGUAGE, LOCAL, PARENT, PUBLIC, build_catalog
from .study_conditions import CONDITIONS, ConditionResources, extend_conditions
from .study_conditions import FOLDER as CONDITION_FOLDER
from .study_conditions import INVENTORY_HASH as CONDITION_INVENTORY
from .study_conflicts import CONFLICTS, ConflictResources, extend_conflicts
from .study_conflicts import FOLDER as CONFLICT_FOLDER
from .study_conflicts import INVENTORY_HASH as CONFLICT_INVENTORY
from .study_constraints import CONSTRAINTS, ConstraintResources, append_constraints
from .study_constraints import FOLDER as CONSTRAINT_FOLDER
from .study_constraints import INVENTORY_HASH as CONSTRAINT_INVENTORY
from .study_crosschecks import CROSSCHECKS, CrosscheckResources, extend_crosschecks
from .study_crosschecks import FOLDER as CROSSCHECK_FOLDER
from .study_crosschecks import INVENTORY_HASH as CROSSCHECK_INVENTORY
from .study_files import INVENTORY_HASH, Resources, fetch
from .study_followup import FOLDER as NEXT_FOLDER
from .study_followup import FOLLOWUP, FollowupResources, append_studies
from .study_followup import INVENTORY_HASH as NEXT_INVENTORY
from .study_positions import FOLDER as POSITION_FOLDER
from .study_positions import INVENTORY_HASH as POSITION_INVENTORY
from .study_positions import POSITIONS, PositionResources, extend_positions
from .study_retests import RETESTS, RetestResources, extend_retests
from .study_layers import LAYERS, LayerResources, extend_layers
from .study_combinations import COMBINATIONS, CombinationResources, extend_combinations
from .study_projections import PROJECTIONS, ProjectionResources, extend_projections
from .study_memberships import MEMBERSHIPS, MembershipResources, extend_memberships
from .study_retests import FOLDER as RETEST_FOLDER
from .study_layers import FOLDER as LAYER_FOLDER
from .study_combinations import FOLDER as COMBINATION_FOLDER
from .study_projections import FOLDER as PROJECTION_FOLDER
from .study_memberships import FOLDER as MEMBERSHIP_FOLDER
from .study_retests import INVENTORY_HASH as RETEST_INVENTORY
from .study_layers import INVENTORY_HASH as LAYER_INVENTORY
from .study_combinations import INVENTORY_HASH as COMBINATION_INVENTORY
from .study_projections import INVENTORY_HASH as PROJECTION_INVENTORY
from .study_memberships import INVENTORY_HASH as MEMBERSHIP_INVENTORY
from .study_schema import KINDS
from .study_sensitivity import FOLDER as SENSITIVITY_FOLDER
from .study_sensitivity import INVENTORY_HASH as SENSITIVITY_INVENTORY
from .study_sensitivity import SENSITIVITY, SensitivityResources, assemble
from .study_validation import checksum, content
from .study_windows import WINDOWS, WindowResources, extend_windows
from .study_windows import FOLDER as WINDOW_FOLDER
from .study_windows import INVENTORY_HASH as WINDOW_INVENTORY
from .validate import canonical, links, loads, require, validate

FOLDER = "study/tel16"
FOLDERS = {
    PUBLIC: FOLDER,
    FOLLOWUP: NEXT_FOLDER,
    CONSTRAINTS: CONSTRAINT_FOLDER,
    SENSITIVITY: SENSITIVITY_FOLDER,
    POSITIONS: POSITION_FOLDER,
    CONFLICTS: CONFLICT_FOLDER,
    CONDITIONS: CONDITION_FOLDER,
    CROSSCHECKS: CROSSCHECK_FOLDER,
    WINDOWS: WINDOW_FOLDER,
    RETESTS: RETEST_FOLDER,
    LAYERS: LAYER_FOLDER,
    COMBINATIONS: COMBINATION_FOLDER,
    PROJECTIONS: PROJECTION_FOLDER,
    MEMBERSHIPS: MEMBERSHIP_FOLDER,
}
RESOURCE_TYPES = {
    PUBLIC: Resources,
    FOLLOWUP: FollowupResources,
    CONSTRAINTS: ConstraintResources,
    SENSITIVITY: SensitivityResources,
    POSITIONS: PositionResources,
    CONFLICTS: ConflictResources,
    CONDITIONS: ConditionResources,
    CROSSCHECKS: CrosscheckResources,
    WINDOWS: WindowResources,
    RETESTS: RetestResources,
    LAYERS: LayerResources,
    COMBINATIONS: CombinationResources,
    PROJECTIONS: ProjectionResources,
    MEMBERSHIPS: MembershipResources,
}
ADDITIONS = {
    FOLLOWUP: (PUBLIC, append_studies),
    CONSTRAINTS: (FOLLOWUP, append_constraints),
    SENSITIVITY: (CONSTRAINTS, assemble),
    POSITIONS: (SENSITIVITY, extend_positions),
    CONFLICTS: (POSITIONS, extend_conflicts),
    CONDITIONS: (CONFLICTS, extend_conditions),
    CROSSCHECKS: (CONDITIONS, extend_crosschecks),
    WINDOWS: (CROSSCHECKS, extend_windows),
    RETESTS: (WINDOWS, extend_retests),
    LAYERS: (RETESTS, extend_layers),
    COMBINATIONS: (LAYERS, extend_combinations),
    PROJECTIONS: (COMBINATIONS, extend_projections),
    MEMBERSHIPS: (PROJECTIONS, extend_memberships),
}
INVENTORIES = {
    FOLLOWUP: ("additionalInventory", NEXT_INVENTORY),
    CONSTRAINTS: ("constraintInventory", CONSTRAINT_INVENTORY),
    SENSITIVITY: ("sensitivityInventory", SENSITIVITY_INVENTORY),
    POSITIONS: ("positionInventory", POSITION_INVENTORY),
    CONFLICTS: ("conflictInventory", CONFLICT_INVENTORY),
    CONDITIONS: ("conditionInventory", CONDITION_INVENTORY),
    CROSSCHECKS: ("crosscheckInventory", CROSSCHECK_INVENTORY),
    WINDOWS: ("windowInventory", WINDOW_INVENTORY),
    RETESTS: ("retestInventory", RETEST_INVENTORY),
    LAYERS: ("layerInventory", LAYER_INVENTORY),
    COMBINATIONS: ("combinationInventory", COMBINATION_INVENTORY),
    PROJECTIONS: ("projectionInventory", PROJECTION_INVENTORY),
    MEMBERSHIPS: ("membershipInventory", MEMBERSHIP_INVENTORY),
}
JSON_FILE = "public.tel.json.gz"
LINES_FILE = "public.tel.gz"
EXPECTED = {
    PUBLIC: "a4bd68365313285c61c18f95ecb34a0afcf27d6d5d95c8fb43c642e2f9569f0a",
    FOLLOWUP: "09b2f5b08a39878972758a6b0f65d55c85b6a6a9fbb7f447b5caab299df6f767",
    CONSTRAINTS: "4010f4afe9124b1761756356b005a24102004f12ad7b4afd61b4372d8fb7b866",
    SENSITIVITY: "cc95b9a3671c76ff86e8d601439e644758b3841a979428370fa69a8d1654b694",
    POSITIONS: "8ca267f834faad32d459876374831c1fdc69b8a37e7fd147df0298d469fff6c5",
    CONFLICTS: "5f80882136f8f8df81f15ba9e5d23e8bf6a8df97af782bce688e78c4135cb033",
    CONDITIONS: "e8449721c24c42e4ad679909fff3aa7547ba9d17446a25b36091680d17f160ee",
    CROSSCHECKS: "a04c86d7fdb6c4846fdde68a91421be319964b85233b0ca0d3f9ac104a95bdec",
    WINDOWS: "ca2677b2a1ffc05d37ba40d016d2e433fbd28b36f522c079dc8b73196c46aa8c",
    RETESTS: "0253479c37f281bd20dc502980f82083280e8aa31e7ff82d6159af48cad9150a",
    LAYERS: "24c74990b657ad101a84a68b200ff3d6234d2cb31dee69e5c806bc360028f431",
    COMBINATIONS: "35dfc204dd40294cfcb44cba3023ec6bcad76a405106e8fc2d2df6149c194953",
    PROJECTIONS: "f7da98ed378d0e2c2ace1e9a060f994b3e8bdfba69504fefd7d049f946643542",
    MEMBERSHIPS: "c3e099d1dfdf8b898aa2510ac55abb83662223da642ad3da7e3eb7bf0eefe889",
    LOCAL: "b8d3ba5044d5f604e23a68ea365fc7567d58aa14840591f71d12ef58cf9b9c7c",
}


def rebuild(base=ROOT, release=PUBLIC):
    """Regenerate all declarations from the public inventory, never from the frozen TEL."""
    require(release in FOLDERS, "not a registered public research edition")
    if release in ADDITIONS:
        previous, append = ADDITIONS[release]
        inherited = rebuild(base, previous)
        files = RESOURCE_TYPES[release](base)
        files.scans.update(
            {r["id"].removeprefix("file."): r["digest"] for r in inherited["evidenceFiles"]}
        )
        updated = append(inherited, files)
        require(
            checksum(updated) == EXPECTED[release], "reconstructed follow-up differs from release"
        )
        return updated

    from .study_challenges import assemble_challenges
    from .study_groups import assemble_groups
    from .study_histories import assemble_histories
    from .study_transitions import assemble_transitions

    files = Resources(base)
    doc = build_catalog(files)
    groups = assemble_groups(doc, files)
    arms, runs = assemble_challenges(doc, files, groups)
    assemble_transitions(doc, files, arms, runs)
    assemble_histories(doc, files)
    doc["researchBundles"] = [
        {
            "id": "linked.tibo16",
            "evidence": [r["id"] for r in doc["evidence"]],
            "profile": "linked-studies-1",
            "publicRelease": PUBLIC,
            "parent": dict(PARENT),
            "plans": [r["id"] for r in doc["studyPlans"]],
            "registrations": [r["id"] for r in doc["registrations"]],
            "classifications": [r["id"] for r in doc["classifications"]],
            "content": content(doc),
            "closed": True,
        }
    ]
    require(
        checksum(doc) == EXPECTED[PUBLIC], "reconstructed research differs from the frozen release"
    )
    return doc


def check_parent(doc):
    """Remove only the known additions and compare every old collection in order."""
    parent = dict(
        tel=PARENT["tel"],
        release=PARENT["release"],
        dataset=doc["dataset"],
        **{k: doc[k] for k in collections_for(PARENT["tel"])},
    )
    for field, prefix in (("sources", "lit16."), ("evidence", "ev16.")):
        parent[field] = [r for r in parent[field] if not r["id"].startswith(prefix)]
    require(checksum(parent) == PARENT["digest"], "TEL 0.15 parent records changed")
    return parent


def load_public(base=ROOT, release=PUBLIC):
    # Fast path for read-only queries. This matches all canonical bytes of the
    # frozen public document. It makes no claim about external resources.
    require(release in FOLDERS, "unknown public research edition")
    raw = fetch(base, FOLDERS[release] + "/" + JSON_FILE)
    require(sha256(raw).hexdigest() == EXPECTED[release], "unexpected research document")
    return loads(raw.decode("utf-8"))


def attach(doc, base=ROOT):
    require(
        doc["tel"] == LANGUAGE and doc["release"] == LOCAL and not any(doc[k] for k in KINDS),
        "wrong attachment target",
    )
    check_parent(doc)
    new = load_public(base)
    for k in ("sources", "evidence", *KINDS):
        doc[k].extend(new[k])
    require(checksum(doc) == EXPECTED[LOCAL], "unexpected complete release")


def projection(doc):
    """Verify the parent projection and return the public part only."""
    require(doc["release"] in EXPECTED, "no resource pack for this research release")
    if doc["release"] in FOLDERS:
        public = doc
    else:
        old = check_parent(doc)
        public = dict(
            tel=doc["tel"],
            dataset=doc["dataset"],
            release=PUBLIC,
            **{k: (doc[k] if k in KINDS else []) for k in collections_for(LANGUAGE)},
        )
        for k in ("sources", "evidence"):
            public[k] = doc[k][len(old[k]) :]
        require(checksum(doc) == EXPECTED[LOCAL], "unexpected complete release")
    require(
        checksum(public) == EXPECTED[public["release"]], "unexpected public research projection"
    )
    return public


def stats(doc):
    classes = collections_for(doc["tel"])
    files = doc["evidenceFiles"]
    extra = []
    release = doc["release"]
    while release in ADDITIONS:
        extra.append(INVENTORIES[release])
        release = ADDITIONS[release][0]
    return {
        "tel": doc["tel"],
        "release": doc["release"],
        "sha256": checksum(doc),
        "digestOf": "canonical_json_utf8",
        "parent": doc["researchBundles"][0]["parent"],
        "inventory": INVENTORY_HASH,
        **dict(reversed(extra)),
        "objects": sum(len(doc[k]) for k in classes),
        "references": sum(
            1 for k in classes for item in doc[k] for _ in links(k, item, doc["tel"])
        ),
        "tableRows": sum(f.get("rowCount", 0) for f in files),
        "tableBytes": sum(f["bytes"] for f in files if f["media"] == "tsv"),
        "counts": {k: len(doc[k]) for k in classes if doc[k]},
    }


def verify_resources(doc, base=ROOT):
    """Check actual source roles, bytes and all reconstructed results at the given root."""
    public = projection(doc)
    calculated = rebuild(base, public["release"])
    require(public == calculated, "declarations differ from source tables")
    return {
        "research.files": len(calculated["evidenceFiles"]),
        "research.rows": sum(r.get("rowCount", 0) for r in calculated["evidenceFiles"]),
        "research.classifications": len(calculated["classifications"]),
        "research.decisions": len(calculated["branchDecisions"]),
    }


def publish(out, base=ROOT, release=PUBLIC):
    """Exclusive creation. Independent of an existing public TEL or a private archive."""
    return _write_package(out, rebuild(base, release))


def _write_package(out, doc):
    require(doc["release"] in FOLDERS and checksum(doc) == EXPECTED[doc["release"]],
            "unregistered research document")
    lines = encode(doc).encode("utf-8")
    raw = canonical(doc).encode("utf-8")
    manifest = stats(doc)
    manifest["lines"] = sha256(lines).hexdigest()
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    for name in (JSON_FILE, LINES_FILE, "manifest.json"):
        require(not (out / name).exists(), "named document already present, supply a fresh target")
    for name, data in ((JSON_FILE, raw), (LINES_FILE, lines)):
        with (out / name).open("xb") as stream:
            stream.write(gzip.compress(data, compresslevel=9, mtime=0))
    with (out / "manifest.json").open("x", encoding="utf-8") as out_file:
        out_file.write(json.dumps(manifest, indent=2, ensure_ascii=False) + "\n")
    return manifest


def verify_package(base=ROOT, release=PUBLIC):
    """Validate the two encodings, ordered content, inventory and actual resources."""
    from .notation import decode

    doc = validate(load_public(base, release))
    folder = FOLDERS[release]
    raw = fetch(base, folder + "/" + LINES_FILE)
    require(decode(raw.decode("utf-8")) == doc, "TEL Lines do not encode these declarations")
    manifest = stats(doc)
    manifest["lines"] = sha256(raw).hexdigest()
    require(
        manifest == loads(fetch(base, folder + "/manifest.json").decode()),
        "research package metadata",
    )
    verify_resources(doc, base)
    return manifest
