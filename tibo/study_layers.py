"""Layered exclusion and distinct marine state policies in the fifth research snapshot."""

from . import ROOT
from .study_conditions_plans import plan
from .study_followup import inherit, link, register
from .study_retests import RETESTS, RetestResources

FOLDER = "study/tel_layers"
INVENTORY = FOLDER + "/bindings.tsv"
INVENTORY_HASH = "07ee9f1c898c5ff3a6e200b040afd403571ab1cbcfa93936ae6d9fbe68a32db5"
LAYERS = "p20261229.5"
VERSIONS = {"g76": "g20261228.76", "g79": "g20261229.79",
            "g80": "g20261229.80", "g83": "g20261229.83"}
PLANS = {
    "g76": plan("27 70 73", "k1 k2 z24", "matched_change",
                "sister_shell cumulative full_scope missing_arm",
                "外侧层与排除要求", "Exterior layers and exclusion",
                "沿父组到根按姊妹分支分层，分开无登记、无实测、半边不足和未过线。",
                "Separate sister branches towards the root. Distinguish absent registration, unobserved sites, short halves and inconclusive grades."),
    "g79": plan("73 76", "k1 k2 z24", "matched_change",
                "equal_layers leaf_weight paired_positions",
                "固定同号的层权与位置", "Layer weights and positions on matched loci",
                "同号比较原叶权与实测层等权。位置对照只取至少三层可测的号。",
                "Compare leaf and layer weights on the same loci. Position contrasts require at least three observed layers."),
    "g80": plan("29 58 77", "k1 k2 k3 k4 z24 chen", "matched_change",
                "same_run specimen_locator same_name evidence_gap",
                "取样标识与性状来源", "Sampling identifiers and state provenance",
                "追踪运行和凭证，保留不同材料及同名借值路径。登记不提供新的直接性状判定。",
                "Trace runs and vouchers while retaining distinct materials and name-based borrowing. Registration supplies no new direct state."),
    "g83": plan("62 77 80", "k4 z24 chen onek", "histories",
                "root_zero equal_cost native no_same_name direct unknown forced_endpoints",
                "撤借值后可达的海生历史", "Marine histories after removing borrowed states",
                "固定根零和进退等代价，比较两套挂点域。未知、强置零和强置一分列。",
                "Compare two attachment domains at root zero and equal costs. Keep unknown and both forced endpoints separate."),
}
REUSED = {
    "g76": ["g73.counts.cells", "g73.results.summary"],
    "g79": ["g76.counts.observed", "g76.results.profiles"],
    "g80": ["marine_inputs.locators", "g58.results.materials", "g77.local.votes"],
    "g83": ["g77.results.spectrum", "g80.records"],
}


class LayerResources(RetestResources):
    def __init__(self, base=ROOT):
        super().__init__(base)
        self.extend(INVENTORY, INVENTORY_HASH)


def extend_layers(parent, files):
    from .study_layers_checks import check

    doc = inherit(parent, RETESTS, LAYERS)
    register(doc, files, INVENTORY, PLANS, REUSED, VERSIONS)
    check(files)
    return link(doc, parent, "linked.layers")
