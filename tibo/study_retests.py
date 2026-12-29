"""Register G73 and G77 without revising the earlier p3 explanations or any tree."""

from . import ROOT
from .study_conditions_plans import plan
from .study_followup import inherit, link, register
from .study_windows import WINDOWS, WindowResources

FOLDER = "study/tel_retests"
INVENTORY = FOLDER + "/bindings.tsv"
INVENTORY_HASH = "14f9fd0dee74693f0fd1be25394bc3664e814650713c82c681876d55a8cc7daa"
RETESTS = "p20261229.4"
VERSIONS = {f"g{i}": f"g20261228.{i}" for i in (73, 77)}
PLANS = {
    "g73": plan("27 28 36 67 70", "k1 k2 z24", "matched_change",
                "same_run exclusion inclusion own both missing_arm",
                "旧树同运行的排除要求", "Same-run exclusion demands on earlier trees",
                "按共同实见四叶复核排除要求。仅在两题可测时判别同记录双向要求。",
                "Retest exclusion on matching quartets. Assess dual demands only if both questions are measurable."),
    "g77": plan("40 42 54 62 66", "k4 z24 chen onek", "histories",
                "fixed_362 deferred_or_hard placements pairs trees local_post_hoc hide_one",
                "联合撤回下的海生历史与挂点", "Marine histories and attachments under joint withdrawals",
                "分列位置、位置与细化组合和带名树。另作事后挂点对照，遮盖借用状态时保留未知。",
                "Separate placements, refinement pairs and named trees. Post hoc attachment checks mask one borrowed state as unknown."),
}
REUSED = {
    "g73": ["g70.counts.registration", "g70.results.pairs", "g70.results.summary"],
    "g77": ["g40.scores.profiles", "g42.positions.cases", "g54.results.solutions",
            "g62.results.primary", "g66.witness.states"],
}


class RetestResources(WindowResources):
    def __init__(self, base=ROOT):
        super().__init__(base)
        self.extend(INVENTORY, INVENTORY_HASH)


def extend_retests(parent, files):
    from .study_retests_checks import check

    doc = inherit(parent, WINDOWS, RETESTS)
    register(doc, files, INVENTORY, PLANS, REUSED, VERSIONS)
    check(files)
    return link(doc, parent, "linked.retests")
