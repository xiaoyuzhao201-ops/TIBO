"""Freeze native five-tip decisions and the donor-domain contrasts without new classifications."""

from . import ROOT
from .study_combinations import COMBINATIONS, CombinationResources
from .study_conditions_plans import plan
from .study_followup import inherit, link, register

FOLDER = "study/tel_projections"
INVENTORY = FOLDER + "/bindings.tsv"
INVENTORY_HASH = "f45c8749e0728a22ea01517b6cee0fcf5e4974b909741aa0f9bb528a09d5d472"
PROJECTIONS = "p20261229.7"
VERSIONS = {f"g{i}": f"g20261229.{i}" for i in (85, 89, 92)}
PLANS = {
    "g85": plan("40 43 44 64 67 82", "z24 k2", "matched_change",
                "native matched_loci paired_tips marginal joint_conditional_deferral",
                "同五叶要求与冲突图", "Five-tip requirements and the conflict graph",
                "分别计算原样、共同编号和共同叶的联合票。分开无观测、未过线与冲突余数为零。",
                "Separate native, matched-locus and matched-tip votes. Keep unavailable, below threshold and zero remaining edges distinct."),
    "g89": plan("29 58 69 77 86", "k4 z24 chen onek", "matched_change",
                "same_name author_sample shared_run sample_alias unknown",
                "供值者与受值者的材料连接", "Links between donors and recipients",
                "按登记单位连接借值者与供值者。分开同运行、样本别号、同名借用和缺测。",
                "Identify donors and recipients by registered unit. Distinguish shared runs, sample aliases, name-based borrowing and missing states."),
    "g92": plan("69 77 83 86 89", "k4 z24 chen onek", "histories",
                "root_zero equal_cost donor_domain unknown assumed_terminal restored_anchors class_overlap",
                "供值块的位置域与同优集交集", "Donor placement domains and shared optimal classes",
                "固定根零与等代价，对照相同编码下的增减和与原新增类的交集。端点假设与未知分别保留。",
                "At root zero and equal costs, compare gains and losses within each coding and intersections with the original additions. Keep assumed endpoints separate from unknowns."),
}
REUSED = {
    "g85": ["g44.results.edges", "g67.results.records", "g82.counts.observed", "g82.results.profiles"],
    "g89": ["marine_inputs.locators", "g69.witness.effects", "g86.results.candidates"],
    "g92": ["g69.witness.states", "g77.results.domains", "g83.results.spectrum", "g86.results.changes",
            "g89.results.links"],
}


class ProjectionResources(CombinationResources):
    def __init__(self, base=ROOT):
        super().__init__(base)
        self.extend(INVENTORY, INVENTORY_HASH)


def extend_projections(parent, files):
    from .study_projections_checks import check

    doc = inherit(parent, COMBINATIONS, PROJECTIONS)
    register(doc, files, INVENTORY, PLANS, REUSED, VERSIONS)
    check(files)
    return link(doc, parent, "linked.projections")
