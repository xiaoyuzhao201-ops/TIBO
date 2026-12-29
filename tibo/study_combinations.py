"""Three-source reference roles, matched five-tip votes and conditional state recovery."""

from . import ROOT
from .study_conditions_plans import plan
from .study_followup import inherit, link, register
from .study_layers import LAYERS, LayerResources

FOLDER = "study/tel_combinations"
INVENTORY = FOLDER + "/bindings.tsv"
INVENTORY_HASH = "d5593b39105ad66da00502ca037d9a47bd5ba8df017dc76240d39da1074d0eda"
COMBINATIONS = "p20261229.6"
VERSIONS = {f"g{i}": f"g20261229.{i}" for i in (69, 82, 86)}
PLANS = {
    "g69": plan("28 40 49 54 66", "k4 z24 onek chen", "joint_members",
                "three_reference_axes all_sources_active hard_or_deferred role_witness",
                "各研究分别撤参照", "Separate reference withdrawals per study",
                "各来源各至多撤一份参照作用。分开全硬可行性、冲突暂缓和成员唯一性。",
                "Withdraw at most one reference role per source. Distinguish hard feasibility, deferral and membership uniqueness."),
    "g82": plan("36 70 73 76", "k2 z24", "matched_change",
                "same_five closest farthest full joint_triple",
                "同五叶的联合票", "Joint votes on the same five tips",
                "固定左右两臂、待测及姊妹材料，逐号更换外侧，比较边际票与联合票。",
                "Fix both inner tips, focal and sister records. Vary exterior tips and separate marginal from joint votes."),
    "g86": plan("77 80 83", "k4 z24 chen onek", "histories",
                "root_zero equal_cost forced_one restore reverse mask_native",
                "恢复单个取值对同优集的影响", "Restoring a single state and tied optima",
                "区分目标出现、类别恢复与逐类树数恢复，反向对照不判定实际性状。",
                "Distinguish recovering a target, classes and tree counts. Reversed controls do not establish actual states."),
}
REUSED = {
    "g69": ["g49.results.identity", "g54.results.identity", "g40.scores.profiles"],
    "g82": ["g70.results.pairs", "g76.results.summary"],
    "g86": ["marine_inputs.locators", "g83.results.spectrum", "g83.results.comparisons"],
}


class CombinationResources(LayerResources):
    def __init__(self, base=ROOT):
        super().__init__(base)
        self.extend(INVENTORY, INVENTORY_HASH)


def extend_combinations(parent, files):
    from .study_combinations_checks import check

    doc = inherit(parent, LAYERS, COMBINATIONS)
    register(doc, files, INVENTORY, PLANS, REUSED, VERSIONS)
    check(files)
    return link(doc, parent, "linked.combinations")
