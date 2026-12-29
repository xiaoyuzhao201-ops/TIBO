"""Register clustered reference interventions and simultaneous membership projections."""

from . import ROOT
from .study_conditions_plans import plan
from .study_followup import inherit, link, register
from .study_projections import PROJECTIONS, ProjectionResources

FOLDER = "study/tel_memberships"
INVENTORY = FOLDER + "/bindings.tsv"
INVENTORY_HASH = "c94be95e895848d38749759bfe6a32c0bda85eef407368112929dbb64a573aff"
MEMBERSHIPS = "p20261229.8"
VERSIONS = {f"g{i}": f"g20261229.{i}" for i in (72, 88, 91, 94)}
PLANS = {
    "g72": plan(
        "28 37 40 49 54 69",
        "k4 z24 onek chen",
        "joint_members",
        "whole_clade reference_roles original_halves hard_or_deferred weighted_cohorts",
        "近缘小支整批撤参照",
        "Withdrawing reference roles for whole clades",
        "按原末端数选小支，实际小支逐一计重。分开等效条件、原组、见证和撤后缺测。",
        "Select by original tip count. Count actual clades separately from equivalent conditions, original groups, witnesses and missing votes.",
    ),
    "g88": plan(
        "28 40 44 56 85",
        "k4 z24 onek chen",
        "joint_members",
        "pooled_direct_support demand record unit minimal minimum",
        "停用直接判读与附带要求",
        "Removing direct evidence and collateral demands",
        "分开停用要求、记录和单位。区分包含极小与代价最小。",
        "Distinguish demands, records and units. Separate inclusion-minimal from minimum-cost solutions.",
    ),
    "g91": plan(
        "28 37 88",
        "k4 z24 onek chen",
        "joint_members",
        "minimum_record joint_patterns pair_constraints projected_targets",
        "失去唯一性的目标联合取值",
        "Simultaneous choices at formerly unique targets",
        "在最少停用记录的方案上按可行块模式计数。投影外延伸合并。",
        "Count feasible block patterns under minimum record removal. Collapse extensions outside the projection.",
    ),
    "g94": plan(
        "88 91",
        "k4 z24 onek chen",
        "joint_members",
        "newly_optional deepest_position extension_histogram external_relations",
        "新增可选位置与延伸分布",
        "New optional positions and extension counts",
        "按投影内的最深位置计联合配置，另查既有目标投影的延伸次数与外部限制。",
        "Count deepest-position configurations in the new projection. Separate extension counts and external restrictions.",
    ),
}
REUSED = {
    "g72": [
        "g40.scores.profiles",
        "g54.results.solutions",
        "g69.results.groups",
        "g69.results.roles",
        "g69.results.compatibility",
        "g69.results.exceptions",
    ],
    "g88": ["g56.results.joint"],
    "g91": ["g88.results.variables", "g88.results.changes", "g88.results.options"],
    "g94": [
        "g88.results.variables",
        "g91.results.patterns",
        "g91.results.nodes",
        "g91.results.summary",
    ],
}


class MembershipResources(ProjectionResources):
    def __init__(self, base=ROOT):
        super().__init__(base)
        self.extend(INVENTORY, INVENTORY_HASH)


def extend_memberships(parent, files):
    from .study_memberships_checks import check

    doc = inherit(parent, PROJECTIONS, MEMBERSHIPS)
    register(doc, files, INVENTORY, PLANS, REUSED, VERSIONS)
    check(files)
    return link(doc, parent, "linked.memberships")
