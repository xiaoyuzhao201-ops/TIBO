"""G46. All subsets of Z24, OneKP and Chen requests in six tree treatments."""

import argparse
from collections import Counter, defaultdict
from pathlib import Path

from study.g40.constraints.audit import baseline
from study.g40.constraints.history import LAYERS, Universe, check, read
from study.g40.constraints.storage import Tables, destination
from study.g41.constraints.audit import PANELS

from . import ROOT
from .study_removal import Series, endpoints, full_reference
from .study_removal_focus import Control
from .study_removal_key import controls
from .study_removal_sources import SOURCES, Archive
from .study_removal_witness import audit

VERSION = "g20261227.46"
STUDY = ROOT / "study"
HOME = STUDY / "g46/results"
TAG = "panel layer "
CASE = TAG + "mask policy "
STRATEGY = TAG + "policy "
BY_PANEL = " ".join(PANELS)
SUMMARY = (
    CASE
    + "requests conflicts feasible unique newly_unique variables_sha256 members_sha256"
)
FIELDS = {
    "summary.tsv": SUMMARY,
    "evidence.tsv.gz": CASE
    + "forced_in forced_out open multiple unique_tree_sha256 minimum_tree_sha256",
    "profiles.tsv": "stage source study profiles positive_profiles requests",
    "materials.tsv.gz": "record study sample tip unit block literal expanded catalog",
    "requests.tsv.gz": "node block action working strict "
    + BY_PANEL
    + " "
    + " ".join(SOURCES),
    "reuse.tsv.gz": "panel node block action source other_source record other_record same_record same_unit literal_overlap expanded_overlap catalog_overlap",
    "coverage.tsv": TAG
    + "requirements only_z24 only_onekp z24_onekp only_chen z24_chen onekp_chen all_three shared_study shared_record shared_unit shared_literal shared_expanded shared_catalog",
    "targets.tsv.gz": "layer node target g37 g28 original_unique",
    "variables.tsv.gz": "layer node block " + BY_PANEL,
    "conflicts.tsv.gz": TAG
    + "mask node block action other_node other_block other_action cause meeting_node meeting_block",
    "deferred.tsv.gz": TAG + "mask node block action studies dynamic frozen",
    "contrast.tsv": TAG + "mask additional_dynamic variable_changes added_unique",
    "compare.tsv": CASE + "newly_unique same lost gained different",
    "exceptions.tsv.gz": STRATEGY + "before after node old_member new_member",
    "recovery.tsv.gz": STRATEGY
    + "node member status masks minimal necessary alone any_single drop_any all_required",
    "direct.tsv.gz": TAG + "node block in_studies out_studies",
    "paths.tsv.gz": TAG
    + "study_bit node block action source_node source_block source_action steps path",
    "focus.tsv": CASE
    + "original_362 low high min_units max_units mrca outside groups new_branches branch_mask other i10_n00124 i10_n00092 score optima topology",
    "key_profiles.tsv": "profile source index node block question unit record column n vote n0 half0 n1 half1",
    "key_counts.tsv.gz": "profile position locus x z y d A B C U",
}


def coverage(archive, panel, layer, codes):
    counts = Counter(codes.values())
    shared = {k for k, v in codes.items() if v.bit_count() > 1}
    direct = [r for r in archive.joint if r[0] == panel and r[1:4] in shared]
    check(shared == {r[1:4] for r in direct}, "missing multi-study requests")
    return (
        panel,
        layer,
        len(codes),
        *(counts[i] for i in range(1, 8)),
        len(shared),
        *(len({r[1:4] for r in direct if r[i]}) for i in range(8, 13)),
    )


def verify_other(tables, folder):
    left = Counter(tuple(map(str, r)) for r in tables["summary.tsv"])
    right = Counter(
        tuple(r[field] for field in SUMMARY.split())
        for r in read(folder / "summary.tsv")
    )
    check(left == right, "G46 independent discrepancy")
    print("Matched", len(left), "independent entries", flush=True)


def run(study, output=None, ref=None, chen=None, cells=None, alternates=None):
    destination(output)
    files = Tables(HOME, output)
    tables = defaultdict(list)
    u = Universe(study)
    models = {layer: baseline(u, layer)[0] for layer in LAYERS}
    series = {layer: Series(whole, layer) for layer, whole in models.items()}
    evidence = Archive(u, models)
    support = Control(study, chen)
    reference = full_reference(study)
    tables["key_profiles.tsv"], tables["key_counts.tsv.gz"] = controls(
        evidence, HOME, cells, alternates
    )
    tables["profiles.tsv"] = evidence.coverage
    tables["materials.tsv.gz"] = evidence.materials()
    tables["requests.tsv.gz"] = evidence.matrix()
    compact = {}
    for panel in PANELS:
        for layer, codes in evidence.selected(panel, models):
            test = series[layer]
            tables["coverage.tsv"].append(coverage(evidence, panel, layer, codes))
            results = test.trial(tables, panel, codes, support, reference)
            blocked = endpoints(test.frame.solve(codes).conflicts)
            compact[layer, panel] = audit(test, tables, panel, codes, blocked, results)
            print(panel, layer, len(codes), len(blocked), len(results), flush=True)
    tables["reuse.tsv.gz"] = evidence.joint
    for layer, model in series.items():
        for node, row in sorted(model.status.items()):
            tables["targets.tsv.gz"].append((layer, node, *row))
        for j, key in enumerate(model.variables):
            tables["variables.tsv.gz"].append(
                (layer, *key, *(compact[layer, p][j] for p in PANELS))
            )
    if ref:
        verify_other(tables, ref)
    for name, header in FIELDS.items():
        files.table(name, header, tables.pop(name, []))
    check(not tables, "unwritten table")
    files.table("manifest.tsv", "file rows sha256", files.manifest.copy())
    if chen is None:
        print("G45 archived trait classes only. Original traits not re-scored.")
    else:
        print("Checked", len(support.confirmed), "distinct trees using Chen labels.")
    if cells is None:
        print("Key integer profiles checked from archived cells.")
    else:
        print("Key profiles reconstructed directly from both integer tapes.")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--study", type=Path, default=STUDY)
    p.add_argument("--out", type=Path)
    p.add_argument("--independent", type=Path)
    p.add_argument("--chen", type=Path)
    p.add_argument("--cells", type=Path)
    p.add_argument("--alternates", type=Path)
    a = p.parse_args()
    run(a.study, a.out, a.independent, a.chen, a.cells, a.alternates)
