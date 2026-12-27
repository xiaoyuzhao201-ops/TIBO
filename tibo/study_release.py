"""Build, attach and verify the two frozen TEL 0.16 research scopes."""

import gzip
import json
from hashlib import sha256
from pathlib import Path

from . import ROOT
from .notation import encode
from .schema import collections_for
from .study_catalog import LANGUAGE, LOCAL, PARENT, PUBLIC, build_catalog
from .study_files import INVENTORY_HASH, Resources, fetch
from .study_schema import KINDS
from .study_validation import checksum, content
from .validate import canonical, links, loads, require, validate

FOLDER = "study/tel16"
JSON_FILE = "public.tel.json.gz"
LINES_FILE = "public.tel.gz"
EXPECTED = {
    PUBLIC: "a4bd68365313285c61c18f95ecb34a0afcf27d6d5d95c8fb43c642e2f9569f0a",
    LOCAL: "b8d3ba5044d5f604e23a68ea365fc7567d58aa14840591f71d12ef58cf9b9c7c",
}


def rebuild(base=ROOT):
    """Regenerate all declarations from the public inventory, never from the frozen TEL."""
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
    require(checksum(doc) == EXPECTED[PUBLIC], "reconstructed research differs from the frozen release")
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


def load_public(base=ROOT):
    # Fast path for read-only queries. This matches all canonical bytes of the
    # frozen public document. It makes no claim about external resources.
    raw = fetch(base, FOLDER + "/" + JSON_FILE)
    require(sha256(raw).hexdigest() == EXPECTED[PUBLIC], "unexpected research document")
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
    if doc["release"] == PUBLIC:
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
    require(checksum(public) == EXPECTED[PUBLIC], "unexpected public research projection")
    return public


def stats(doc):
    classes = collections_for(doc["tel"])
    files = doc["evidenceFiles"]
    return {
        "tel": doc["tel"],
        "release": doc["release"],
        "sha256": checksum(doc),
        "digestOf": "canonical_json_utf8",
        "parent": doc["researchBundles"][0]["parent"],
        "inventory": INVENTORY_HASH,
        "objects": sum(len(doc[k]) for k in classes),
        "references": sum(1 for k in classes for item in doc[k] for _ in links(k, item, doc["tel"])),
        "tableRows": sum(f["rowCount"] for f in files),
        "tableBytes": sum(f["bytes"] for f in files),
        "counts": {k: len(doc[k]) for k in classes if doc[k]},
    }


def verify_resources(doc, base=ROOT):
    """Check actual source roles, bytes and all reconstructed results at the given root."""
    public = projection(doc)
    calculated = rebuild(base)
    require(public == calculated, "declarations differ from source tables")
    return {
        "research.files": len(calculated["evidenceFiles"]),
        "research.rows": sum(r["rowCount"] for r in calculated["evidenceFiles"]),
        "research.classifications": len(calculated["classifications"]),
        "research.decisions": len(calculated["branchDecisions"]),
    }


def publish(out, base=ROOT):
    """Exclusive creation. Independent of an existing public TEL or a private archive."""
    doc = rebuild(base)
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


def verify_package(base=ROOT):
    """Validate the two encodings, ordered content, inventory and actual resources."""
    from .notation import decode

    doc = validate(load_public(base))
    raw = fetch(base, FOLDER + "/" + LINES_FILE)
    require(decode(raw.decode("utf-8")) == doc, "TEL Lines do not encode these declarations")
    manifest = stats(doc)
    manifest["lines"] = sha256(raw).hexdigest()
    require(
        manifest == loads(fetch(base, FOLDER + "/manifest.json").decode()), "research package metadata"
    )
    verify_resources(doc, base)
    return manifest
