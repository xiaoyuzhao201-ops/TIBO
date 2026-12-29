"""Extend TEL with new material, choice and history checks without changing old hypotheses."""

from . import ROOT
from .study_conditions import CONDITIONS, ConditionResources
from .study_conditions_plans import plan
from .study_followup import inherit, link, register

FOLDER = "study/tel_crosschecks"
INVENTORY = FOLDER + "/bindings.tsv"
INVENTORY_HASH = "35fb7151e239090d7ac9402fbc304eea37a658878693fee18dcba1572b98b2fc"
CROSSCHECKS = "p20261229.2"
VERSIONS = {f"g{i}": f"g20261228.{i}" for i in (64, 65, 67, 68)}
VERSIONS["g66"] = "g20261229.66"

PLANS = {
    "g64": plan("41 44 61", "z24", "joint_members", "working base_A residual shared_record",
                "剩余冲突的材料来源", "Material behind residual conflicts",
                "在三处换窗后查剩余冲突两端是否共享记录。删端点仅作诊断。",
                "Trace both endpoints to shared records after three window changes. Deletion is diagnostic."),
    "g65": plan("62", "li21 li23 chen", "histories", "g40 strict native root_zero equal_costs name_matches",
                "质体三叶与核树细化", "Plastid triples and nuclear refinements",
                "在固定核树投影上加入同名质体三叶限制。名称相同不认证标本相同。",
                "Constrain refinements by matching names on plastid triples. Sample identity is not certified."),
    "g66": plan("28 40 46 49 54", "k4 z24 onek chen", "joint_members", "study_mask single_reference controls",
                "研究与参照同时撤回", "Joint study and reference withdrawal",
                "固定成员宇宙。逐组合区分全硬可行、冲突暂缓和零撤。",
                "Keep the universe fixed. Separate hard feasibility, deferred conflicts and controls."),
    "g67": plan("43 44 61 64", "z24", "joint_members", "working selected_seven original_windows right_subsets",
                "纳入要求的可复测性", "Retesting inclusion demands",
                "固定其他要求。区分可测单撤均过、至少可测一次及各非空右侧子集。",
                "Hold other demands fixed. Separate passing measurable omissions, requiring one, and all nonempty right subsets."),
    "g68": plan("62 65", "wcvp li21 li23 onek", "histories", "same_source common counterfactual minimal",
                "取样对应与最小三叶条件", "Sample matches and minimal triple conditions",
                "严格同源缺三侧时保留不可测。共同覆盖和反事实换样分列。",
                "Retain untestable strong matches. Separate common coverage and counterfactual substitutions."),
}
REUSED = {
    "g64": ["g61.results.edges", "g61.results.cases"],
    "g65": ["g62.results.spectrum", "g62.results.primary"],
    "g66": ["g46.results.summary", "g49.results.identity", "g54.results.identity"],
    "g67": ["g44.results.edges", "g64.results.profiles", "g61.results.sources"],
    "g68": ["g65.plastid", "g65.results.triples", "g65.results.summary"],
}


class CrosscheckResources(ConditionResources):
    def __init__(self, base=ROOT):
        super().__init__(base)
        self.extend(INVENTORY, INVENTORY_HASH)


def extend_crosschecks(parent, files):
    from .research import citation
    from .study_crosschecks_checks import check

    doc = inherit(parent, CONDITIONS, CROSSCHECKS)
    citation(doc, "lit16.li21", "Plastid phylogenomic insights into relationships of all flowering plant families",
             "Hong-Tao Li et al.", 2021, "10.1186/s12915-021-01166-2", "BMC Biology 19, 232",
             "CC BY 4.0, data subject to stated CC0 terms",
             ("转录补图 S4 子树及表 S1 编号。", "Transcribed a subtree of Fig. S4 with Table S1 identifiers."),
             ("同名取样的质体关系。", "Plastid relationships for name matches."), "plastid21")
    citation(doc, "lit16.li23", "The dynamic history of plastome structure across aquatic subclass Alismatidae",
             "Zhi-Zhong Li, Samuli Lehtonen & Jin-Ming Chen", 2023, "10.1186/s12870-023-04125-x",
             "BMC Plant Biology 23, 125", "CC BY 4.0, subject to source exceptions",
             ("转录图 2 子树及表 S1 编号。", "Transcribed a subtree of Fig. 2 with Table S1 identifiers."),
             ("同名取样的质体关系。", "Plastid relationships for name matches."), "plastid23")
    citation(doc, "lit16.wcvp", "World Checklist of Vascular Plants", "Govaerts R. (ed.), Royal Botanic Gardens, Kew",
             2026, "10.34885/egs6-cp24", "v16, 2026-06-04", "CC BY 3.0",
             ("摘录名称和接受名编号。", "Selected name records and accepted identifiers."),
             ("仅核查名称对应。", "Name correspondence only."), "wcvp")
    register(doc, files, INVENTORY, PLANS, REUSED, VERSIONS)
    check(files)
    return link(doc, parent, "linked.crosschecks")
