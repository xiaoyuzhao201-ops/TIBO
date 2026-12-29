"""G42 positions and exact distributions for a fixed sample. Uses no individual trait values."""

import argparse
import gzip
from collections import defaultdict
from pathlib import Path

from . import ROOT
from .placement_input import STRATEGY, VERSION
from .placement_results import TREATMENTS
from .sensitivity_results import PANELS
from .study_constraints import INPUTS
from .study_followup import inherit, link, register
from .study_followup_decisions import agrees
from .study_sensitivity import SENSITIVITY, SensitivityResources
from .systematics import tsv
from .validate import loads, require

FOLDER = "study/tel_positions"
INVENTORY = FOLDER + "/bindings.tsv"
INVENTORY_HASH = "38bad14bed80dc70bcfd2c10825013d0ea89bf7ddb928f0519eae5ecfcfb25f3"
POSITIONS = "p20261227.5"
VERSIONS = {"g42": VERSION, "g42joint": "g42joint.20261227.1"}
PLANS = {
    "g42": (
        ("g29", "g37", "g40", "g41"),
        ("chen",),
        "histories",
        " ".join(
            (
                *PANELS,
                *STRATEGY.values(),
                *TREATMENTS,
                "fixed_362",
                "per_placement",
                "complete_ties",
                "aggregate_only",
            )
        ),
        ("逐位置计算同分的性状解释", "Tied histories by placement"),
        (
            "固定 362 个单位和 576 条登记，保留全部可实现目标。分别记录每类布局的最优代价和全部并列向量。只用归档汇总。",
            "Fix 362 units and 576 records. Keep every attainable target and tabulate all optimal vectors for each placement class. Archived aggregates only.",
        ),
    ),
    "g42joint": (
        ("g41joint", "g42"),
        (),
        "histories",
        "posthoc joint_requirements fixed_362 fixed_deferrals intersections nested_differences complete_ties aggregate_only structural_363",
        ("共同位置及嵌套差集的完整同分分布", "Common placements and ties on nested differences"),
        (
            "先在整树上合并各面仍生效的要求，再固定同一取样。比较嵌套位置集之差。363 单位只查结构，不新增性状判读。",
            "Pool previously retained conditions on the entire tree, then fix the sample. Compare exact counts on nested set differences. Check the 363-unit extension structurally, without rescoring traits.",
        ),
    ),
}
REUSED = {
    "g42": INPUTS
    + [
        "g29.trees.views",
        "g29.results.exact",
        "g29.results.observations",
        "g40.scores.blocks",
        "g40.results.trees",
        "g41.results.trees",
        "g41.results.summary",
        *("g41.scores." + p + ".blocks" for p in PANELS[1:]),
        *("g41.independent." + p + ".blocks" for p in PANELS[1:]),
        *("g41.constraints." + p + ".inputs" for p in PANELS),
    ],
    "g42joint": [
        "g41.joint",
        "g41.positive",
        "g41.subsets",
        "g41.bounds",
        "g28.results.units",
        "g29.trees.nodes",
    ],
}


class PositionResources(SensitivityResources):
    def __init__(self, base=ROOT):
        super().__init__(base)
        self.extend(INVENTORY, INVENTORY_HASH)


def preflight(files):
    """Cross-check the two primary and two independent manifests, including quoted multiline fields."""
    for part in ("positions", "results", "independent", "structure"):
        prefix = "g42." + part + "."
        roles = {k for k in files.added if k.startswith(prefix)} - {prefix + "manifest"}
        if part in ("positions", "results"):
            for path, info in loads(files.load(prefix + "manifest").decode()).items():
                key = prefix + path.split(".")[0]
                roles.remove(key)
                data = files.load(key)
                require(
                    info == dict(sha256=files.scans[key], bytes=len(data)),
                    "G42 table digest " + path,
                )
        else:
            for row in files.read(prefix + "manifest"):
                key = prefix + row["file"].split(".")[0]
                roles.remove(key)
                n = sum(1 for _ in files.read(key))
                agrees(row, rows=n, sha256=files.scans[key])
        require(not roles, "G42 unaccounted manifest entries")


def extend_positions(parent, files, out=None):
    from .study_positions_spaces import calculate
    from .study_positions_spectra import scores

    doc = inherit(parent, SENSITIVITY, POSITIONS)
    if out is None:
        register(doc, files, INVENTORY, PLANS, REUSED, VERSIONS)
    preflight(files)
    tables = defaultdict(list)
    spaces = calculate(files, tables)
    scores(files, spaces, tables)
    for name, rows in tables.items():
        key = "g42." + name
        raw = tsv(rows).encode()
        if out is None:
            require(files.load(key) == raw, "changed joint result " + key)
        else:
            path = out / Path(files.files[key][0]).name
            with path.open("xb") as stream:
                stream.write(gzip.compress(raw, mtime=0) if path.suffix == ".gz" else raw)
    require(
        {"g42." + k for k in tables} == {k for k in files.added if k.count(".") == 1},
        "unchecked G42 results",
    )
    if out is not None:
        return {k: len(v) for k, v in tables.items()}
    return link(doc, parent, "linked.positions")


def main():
    from .study_release import load_public

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--base", type=Path, default=ROOT)
    parser.add_argument(
        "--out", type=Path, required=True, help="new directory for joint placement tables"
    )
    args = parser.parse_args()
    files = PositionResources(args.base)
    parent = load_public(args.base, SENSITIVITY)
    files.scans.update(
        {r["id"].removeprefix("file."): r["digest"] for r in parent["evidenceFiles"]}
    )
    args.out.mkdir(parents=True, exist_ok=False)
    print(extend_positions(parent, files, args.out))


if __name__ == "__main__":
    main()
