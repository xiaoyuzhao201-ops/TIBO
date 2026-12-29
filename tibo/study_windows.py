"""Frozen registration for same-run retests and ratio windows, separate from the classification."""

from . import ROOT
from .study_conditions_plans import plan
from .study_crosschecks import CROSSCHECKS, CrosscheckResources
from .study_followup import inherit, link, register

FOLDER = "study/tel_windows"
INVENTORY = FOLDER + "/bindings.tsv"
INVENTORY_HASH = "20a0aafe63fcfb47ec04213a3a00441163d79e8606c1d98008cd3584fbc4fa4e"
WINDOWS = "p20261229.3"
VERSIONS = {f"g{i}": f"g20261228.{i}" for i in (70, 71, 74)}
PLANS = {
    "g70": plan("36 67", "k1 k2 z24", "matched_change", "same_run same_quartets include_only",
                "旧树相同运行的纳入题", "Same-run inclusion tests on earlier trees",
                "按同一运行和共同叶复核纳入方向。未过门槛不推导排除。",
                "Recheck inclusion on the same runs and common leaves. No exclusion follows from failure."),
    "g71": plan("62 65 68", "li21 li23 chen", "histories", "strict native cost_ratio ties named_trees",
                "进入次数的连续代价条件", "Continuous cost conditions for gain counts",
                "区分每棵树有一个与每一个最优解都恰好两进。保留断点。",
                "Distinguish at least one from every optimum having two gains on each tree. Keep boundary ties."),
    "g74": plan("65 68 71", "li21 li23 chen", "histories", "strict native sample_matches cost_ratio",
                "删对应后的代价区间", "Cost intervals under sample correspondence changes",
                "按三种根的交集重查删样和共同覆盖。单列不可测和反事实。",
                "Intersect three root policies under omissions and common coverage. Separate untestable and counterfactual rows."),
}
REUSED = {
    "g70": ["g67.results.records"],
    "g71": ["g65.results.spectrum"],
    "g74": ["g68.results.scenarios", "g71.results.windows"],
}


class WindowResources(CrosscheckResources):
    def __init__(self, base=ROOT):
        super().__init__(base)
        self.extend(INVENTORY, INVENTORY_HASH)


def extend_windows(parent, files):
    from .study_windows_checks import check

    doc = inherit(parent, CROSSCHECKS, WINDOWS)
    register(doc, files, INVENTORY, PLANS, REUSED, VERSIONS)
    check(files)
    return link(doc, parent, "linked.windows")
