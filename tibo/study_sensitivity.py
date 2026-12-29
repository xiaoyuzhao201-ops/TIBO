"""TEL 0.16 single-panel replacements, direct historical comparison and post hoc compatibility."""

import argparse
import gzip
from pathlib import Path

from . import ROOT
from .sensitivity_results import PANELS, STRATEGIES
from .study_constraints import CONSTRAINTS, INPUTS, ConstraintResources
from .study_followup import inherit, link, register
from .systematics import tsv
from .validate import require

FOLDER = "study/tel_sensitivity"
INVENTORY = FOLDER + "/bindings.tsv"
INVENTORY_HASH = "3790184c5ac5afd6d0db8da7cd9aa5f5c7d3bf7d8817958fd994613003f3985a"
SENSITIVITY = "p20261227.4"
GRADES = 76_422_075, "82d3dc1187570108a210589b2b02919309e6af3495b0462f26314f2a049fcad3"
VERSIONS = {
    "g41": "g20261227.41",
    "g41history": "g41history.20261227.1",
    "g41joint": "g41joint.20261227.1",
}
PLANS = {
    "g41": (
        ("g37", "g39", "g40"),
        ("z24", "onek", "chen"),
        "joint_members",
        " ".join((*PANELS, *STRATEGIES, "single_replacement", "unique_only", "witness_separate")),
        ("逐项更换研究处理", "Single-panel replacements"),
        (
            "按原分区一次替换一面。保留无解、整层可行实例和成员唯一的分类，按相同条件回读差分。",
            "Replace one panel at a time on fixed arms. Keep infeasibility, whole-layer witnesses and unique groups separate, reconstructing each condition from its own baseline.",
        ),
    ),
    "g41history": (
        ("g28", "g40", "g41"),
        (),
        "matched_change",
        "posthoc exact_records previously_displayed stable_members endpoint_after_loss",
        ("历史显示与替换后成员稳定性", "Historical display and stability under treatment changes"),
        (
            "以原始记录全集核对旧视图显示与各面成员相同两项条件，逐项追查失去唯一后的原成员。",
            "Compare exact historical display with invariant membership across panels and identify previously unique sets at the new endpoints.",
        ),
    ),
    "g41joint": (
        ("g40", "g41", "g41history"),
        (),
        "joint_members",
        "posthoc fixed_deferrals original_unique paired_panels six_panel_union subsets no_classification",
        ("同一层内求六种处理的共同赋值", "Simultaneous membership solutions across six treatments"),
        (
            "逐面执行原要求和原暂缓，再检查给定的成员组或六面剩余要求能否共同满足。事后诊断不另立分类。",
            "Apply each original rule and deferral before testing simultaneous membership and the union of active requirements. Post hoc diagnostic, no new classification.",
        ),
    ),
}
REUSED = {
    "g41": INPUTS
    + [
        "tel16.records",
        "g37.results.whole_working",
        "g37.results.whole_strict",
        "g39.counts.all",
        "g39.results.profiles",
        "g40.counts.ledger",
        "g40.counts.markers",
        "g40.scores.profiles",
        "g40.scores.blocks",
        *[
            "g40.results." + k
            for k in ("variables", "members", "trees", "witness", "marginals", "summary", "new")
        ],
    ],
    "g41history": [
        "registry.inputs.clades",
        "g28.results.claims",
        "g40.results.members",
        "g40.results.new",
        "g40.results.trees",
    ],
    "g41joint": [
        "g28.results.claims",
        "g28.results.units",
        "g28.results.sets",
        "g40.scores.blocks",
        "g40.results.new",
        "g40.results.members",
        "g40.results.variables",
    ],
}


class SensitivityResources(ConstraintResources):
    large = {
        **ConstraintResources.large,
        "g41.scores.profiles": GRADES,
        "g41.independent.profiles": GRADES,
    }

    def __init__(self, base=ROOT):
        super().__init__(base)
        self.extend(INVENTORY, INVENTORY_HASH)


def view_name(panel, layer, policy):
    return f"class.g41.{panel}.{layer}.{policy}"


def declare_views(doc, files):
    upstream = {r["id"]: r for r in doc["classifications"]}
    for r in files.read("g41.results.summary"):
        layer, policy, panel = r["layer"], r["policy"], r["panel"]
        if panel == "g40" or r["feasible"] == "0":
            continue
        origin = upstream["class.g37.whole." + layer]
        require(
            r["root"] == origin["root"]
            and int(r["unique"]) == origin["groups"] + int(r["newly_unique"]),
            "G41 changed the base classification",
        )
        tag = panel + "." + policy
        doc["classifications"].append(
            dict(
                id=view_name(panel, layer, policy),
                evidence=["ev16.g41"],
                study="plan.g41",
                registration=origin["registration"],
                space="units",
                layer=layer,
                window=tag,
                root=r["root"],
                terminals=origin["terminals"],
                groups=int(r["unique"]),
                projectionOf=origin["projectionOf"],
                topology="file.g41.views",
                membershipView=tag,
                memberColumns=[layer],
            )
        )


def assemble(parent, files, out=None):
    from .study_sensitivity_replay import replay

    doc = inherit(parent, CONSTRAINTS, SENSITIVITY)
    if out is None:
        register(doc, files, INVENTORY, PLANS, REUSED, VERSIONS)
    tables = replay(doc, files)
    for name, rows in tables.items():
        role = "g41." + name
        raw = tsv(rows).encode()
        if out is None:
            require(files.load(role) == raw, "changed comparison " + role)
        else:
            path = out / Path(files.files[role][0]).name
            with path.open("xb") as stream:
                stream.write(gzip.compress(raw, mtime=0) if path.suffix == ".gz" else raw)
    if out is not None:
        return {k: len(v) for k, v in tables.items()}
    declare_views(doc, files)
    return link(doc, parent, "linked.sensitivity")


def main():
    from .study_release import load_public

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--base", type=Path, default=ROOT)
    parser.add_argument(
        "--out", type=Path, required=True, help="new directory for derived evidence tables"
    )
    args = parser.parse_args()
    files = SensitivityResources(args.base)
    parent = load_public(args.base, CONSTRAINTS)
    files.scans.update(
        {r["id"].removeprefix("file."): r["digest"] for r in parent["evidenceFiles"]}
    )
    args.out.mkdir(parents=True, exist_ok=False)
    print(assemble(parent, files, args.out))


if __name__ == "__main__":
    main()
