"""List offline verification inputs or replay a single registered TEL increment."""

import argparse
from hashlib import sha256

from . import ROOT
from .notation import encode
from .study_conditions import CONDITIONS
from .study_conditions_plans import REUSED as CONDITION_INPUTS
from .study_crosschecks import CROSSCHECKS
from .study_crosschecks import REUSED as CROSSCHECK_INPUTS
from .study_files import fetch
from .study_followup_scope import PANELS
from .study_release import (
    ADDITIONS, FOLDERS, JSON_FILE, LINES_FILE, RESOURCE_TYPES, load_public, stats,
)
from .study_memberships import MEMBERSHIPS
from .study_memberships import REUSED as MEMBERSHIP_INPUTS
from .study_projections import PROJECTIONS
from .study_projections import REUSED as PROJECTION_INPUTS
from .study_combinations import COMBINATIONS
from .study_combinations import REUSED as COMBINATION_INPUTS
from .study_layers import LAYERS
from .study_layers import REUSED as LAYER_INPUTS
from .study_retests import RETESTS
from .study_retests import REUSED as RETEST_INPUTS
from .study_windows import REUSED as WINDOW_INPUTS
from .study_windows import WINDOWS
from .validate import loads, require

INPUTS = {CONDITIONS: CONDITION_INPUTS, CROSSCHECKS: CROSSCHECK_INPUTS, WINDOWS: WINDOW_INPUTS,
          RETESTS: RETEST_INPUTS, LAYERS: LAYER_INPUTS, COMBINATIONS: COMBINATION_INPUTS,
          PROJECTIONS: PROJECTION_INPUTS, MEMBERSHIPS: MEMBERSHIP_INPUTS}


def roles(release):
    require(release in INPUTS, "no single-step replay defined for this edition")
    return {role for plan in INPUTS[release].values() for role in plan}


def inputs(release, delta=False):
    files = RESOURCE_TYPES[release]()
    if delta:
        paths = {files.files[k][0] for k in roles(release).union(files.added)}
        paths.add(FOLDERS[ADDITIONS[release][0]] + "/" + JSON_FILE)
    else:
        paths = {path for path, _ in files.files.values()}
    # published_panels reads this source registry at import.
    paths.update(("study/topologies/sources.jsonl", "study/maundia/loci.tsv"))
    paths.update(f"{FOLDERS[release]}/{name}" for name in (JSON_FILE, LINES_FILE, "manifest.json"))
    current = release
    while True:
        paths.add(FOLDERS[current] + "/bindings.tsv")
        if current not in ADDITIONS:
            break
        current = ADDITIONS[current][0]
    if not delta and "g37.counts.manifest" in files.files:
        paths.update(f"study/g37/counts/{p}.bin.gz" for p in PANELS)
    if "study/tel_conditions/requests.tsv.gz" in paths:
        paths.add("study/g46/results/requests.tsv.gz")
    return sorted(paths)


def replay(release, base=ROOT):
    """Trust the pinned parent JSON only. Do not claim to have rebuilt its original tables."""
    reused = roles(release)
    previous, append = ADDITIONS[release]
    parent = load_public(base, previous)
    files = RESOURCE_TYPES[release](base)
    files.scans.update({r["id"].removeprefix("file."): r["digest"] for r in parent["evidenceFiles"]})
    for role in sorted(reused.difference(files.added)):
        require(role in files.scans, "unregistered inherited file")
        files.load(role)
    doc = append(parent, files)
    require(doc == load_public(base, release), "increment differs from frozen declarations")
    raw = fetch(base, FOLDERS[release] + "/" + LINES_FILE)
    require(encode(doc).encode() == raw, "increment differs from frozen TEL Lines")
    manifest = stats(doc)
    manifest["lines"] = sha256(raw).hexdigest()
    require(manifest == loads(fetch(base, FOLDERS[release] + "/manifest.json").decode()),
            "increment manifest changed")
    return manifest["sha256"]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("release", choices=tuple(FOLDERS))
    action = parser.add_mutually_exclusive_group()
    action.add_argument("--delta", action="store_true", help="List only single-step data inputs")
    action.add_argument("--replay", action="store_true", help="Check one increment against pinned parent JSON")
    args = parser.parse_args()
    if args.replay:
        print(args.release, "single-step verification", replay(args.release))
    else:
        print(*inputs(args.release, args.delta), sep="\n")
