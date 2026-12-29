"""TEL 0.16. Append G43–G45 diagnostics without changing any classification or event."""

from . import ROOT
from .sensitivity_results import PANELS
from .study_constraints import INPUTS
from .study_followup import inherit, link, register
from .study_positions import POSITIONS, PositionResources
from .systematics import tsv
from .validate import loads, require

FOLDER = "study/tel_conflicts"
INVENTORY = FOLDER + "/bindings.tsv"
INVENTORY_HASH = "6c36d1976f4d89f691d144d663c4ddaf9649709821fe748def243d250f7c0b5f"
CONFLICTS = "p20261227.6"
VERSIONS = {f"g{i}": f"g20261227.{i}" for i in (43, 44, 45)}
PLANS = {
    "g43": (
        ("g40", "g41"),
        ("z24",),
        "matched_change",
        "working selected_dual_blocks five_leaves original_order native paired balanced base_A z24-loci z24-retained z24-contracted z24-raw equal_loci unpooled",
        ("同一份材料的五叶联合判读", "Joint five-leaf readouts on the same material"),
        (
            "固定原来三处同时要求纳入和排除的块。按实测位点等权，分别重算两题的原覆盖、共同覆盖、左右等权和基准筛选。",
            "Fix the three selected blocks receiving opposite demands. Recalculate the two questions under native coverage, common coverage, equal side weights and a reference filter, with equal weight per measured locus.",
        ),
    ),
    "g44": (
        ("g28", "g37", "g40", "g41", "g42"),
        (),
        "joint_members",
        " ".join(
            (
                *PANELS,
                "working",
                "strict",
                "split",
                "g40_all",
                "maximal",
                "maximum",
                "whole_tree",
                "fixed_362",
            )
        ),
        ("相容要求的极大方案与成员边界", "Maximal compatible demands and membership bounds"),
        (
            "逐面重建全图冲突和所有不可再加的选择。比较唯一成员和仍可变化的位置，保留原分半条件无解的记录。",
            "Reconstruct conflicts and all inclusion-maximal selections in each panel. Distinguish fixed groups from variable placements and preserve infeasible original split conditions.",
        ),
    ),
    "g45": (
        ("g29", "g40", "g41", "g42"),
        ("chen",),
        "histories",
        "working strict split_deferred split fixed_362 unique_groups contractions all_subsets complete_ties aggregate_only",
        ("新增内部枝的全部收缩组合", "All contractions of additional internal branches"),
        (
            "在同一批 362 单位上核对新增枝和来源。由已归档的子集与并列向量恢复各模型的结果和最小条件，不取逐份性状。",
            "Trace additional branches for a fixed sample of 362 units. Recover scores and minimal conditions from archived subset classes and complete tie vectors. No individual trait values are read.",
        ),
    ),
}
REUSED = {
    "g43": INPUTS
    + ["g40.counts.markers", "g40.scores.blocks", "g40.scores.profiles", "g41.scores.profiles"],
    "g44": [
        "registry.inputs.clades",
        "registry.inputs.records",
        "g28.results.claims",
        "g28.results.units",
        "g28.results.sets",
        "g42.structure.blocks",
        "g40.scores.blocks",
        "g40.scores.profiles",
        "g41.scores.profiles",
        *("g41.scores." + p + ".blocks" for p in PANELS[1:]),
        *(
            name + layer
            for name in ("g27.g25.results.", "g37.results.", "g37.results.whole_")
            for layer in ("working", "strict")
        ),
    ],
    "g45": INPUTS
    + [
        "g29.trees.views",
        "g40.scores.blocks",
        "g40.scores.profiles",
        "g40.counts.markers",
        "g40.results.new",
        "g42.positions.views",
        "g42.positions.unique",
        "g42.results.controls",
    ],
}


class ConflictResources(PositionResources):
    def __init__(self, base=ROOT):
        super().__init__(base)
        self.extend(INVENTORY, INVENTORY_HASH)


def declared(files, prefix):
    role = prefix + ".manifest"
    manifest = loads(files.load(role).decode())
    expected = {k for k in files.added if k.startswith(prefix + ".")} - {role}
    for name, info in manifest.items():
        key = prefix + "." + name.split(".")[0]
        expected.remove(key)
        raw = files.load(key)
        require(
            files.files[key][0].endswith("/" + name)
            and info == dict(bytes=len(raw), sha256=files.scans[key]),
            "changed archive " + key,
        )
    require(not expected, "unlisted archive files " + prefix)
    return set(manifest)


def tables(files, prefix, products):
    """Replay every result, including the archived integer counts in aggregate summaries."""
    expected = declared(files, prefix)
    for name, value in products.items():
        filename = name if "." in name else name + ".tsv.gz"
        expected.remove(filename)
        key = prefix + "." + filename.split(".")[0]
        text = value if isinstance(value, str) else tsv(value)
        require(files.load(key) == text.encode(), "table disagrees with replay " + key)
    require(not expected, "incomplete replay " + prefix)


def five(files):
    from collections import Counter
    from math import prod

    from .five_leaf_counts import PANELS as treatments
    from .five_leaf_counts import PRIMARY, Conflicts
    from .five_leaf_scores import THEORY, calculate, data

    declared(files, "g43.counts")
    require(files.load("g43.counts.theory") == tsv(THEORY.values()).encode(), "five-leaf theory")
    design = Conflicts(read=files.read)
    groups = data(design, read=files.read)
    totals = {p: Counter() for p in treatments}
    selections = 0
    n = 0
    for (panel, _, _), entries in groups.items():
        info = totals[panel]
        for _, _, cell, items in entries:
            for q, index in (("O", (2, 3, 4)), ("I", (0, 1, 2, 3))):
                measured = prod(cell[j] for j in index)
                if q == "O":
                    measured *= cell[0] + cell[1]
                info["checked_" + q] += 1
                info["measured_" + q] += int(bool(measured))
            count = sum(items.values())
            info["five_tuples"] += count
            info["joint_rows"] += int(bool(count))
            selections += count
            n += len(items)
    require(
        loads(files.load("g43.counts.summary").decode()) == totals, "five-leaf measurement totals"
    )
    require(
        loads(files.load("g43.independent.summary").decode())
        == dict(rows=n, selections=selections, sha256=files.scans["g43.counts.patterns"]),
        "independent five-leaf ledger",
    )
    old = {}
    for study in ("g40", "g41"):
        for row in files.read(study + ".scores.profiles"):
            p, k, u, q = (row[name] for name in ("panel", "node", "unit", "question"))
            if p not in treatments or (k, u) not in design.cases:
                continue
            meta = design.cases[k, u]
            key = (p, k, u, q)
            require(
                (study == "g40") == (p == PRIMARY)
                and key not in old
                and row["record"] == meta["record"]
                and int(row["tip"]) == meta["tip"],
                "five-leaf source identity",
            )
            old[key] = [row[name] for name in ("n", "vote", "n0", "half0", "n1", "half1")]
    tables(files, "g43.results", calculate(design, old, groups))


def extend_conflicts(parent, files):
    from .study_conflicts_branches import replay
    from .study_conflicts_plans import recover

    doc = inherit(parent, POSITIONS, CONFLICTS)
    register(doc, files, INVENTORY, PLANS, REUSED, VERSIONS)
    five(files)
    recover(files)
    replay(files)
    return link(doc, parent, "linked.conflicts")
