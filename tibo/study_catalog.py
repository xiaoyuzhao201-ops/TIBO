"""Provenance and comparison rules for the first public linked study document."""

from .catalog import pair
from .research import citation, evidence
from .schema import collections_for

LANGUAGE = "0.16.0"
PUBLIC = "p20261227.1"
LOCAL = "r20261227.21"
PARENT = {
    "tel": "0.15.0",
    "release": "r20261226.20",
    "digest": "0b752e9312ad184e970318f409e0fc588a737cf908e1d10f894318e1a9978344",
}
CREDIT = "Board of Trustees of the Royal Botanic Gardens, Kew"
KEW = "https://sftp.kew.org/pub/paftol/releases/{0}/kew_tree_of_life_release_notes_{0}.txt"
BOTH = "Kew PAFTOL · Baker et al. (2022) · 10.1093/sysbio/syab035"
CC = "CC BY 4.0"
# Years refer to the cited release, update or article. Repository IDs identify data versions.
CITATIONS = {
    "k4": (
        "Kew Tree of Life Explorer 4.0",
        CREDIT,
        2026,
        KEW.format("4.0"),
        "4.0 · 2026-04 · " + BOTH,
        CC,
        "paftol",
        "20,475 个锚点与 353 棵位点树",
        "20,475 anchors and 353 locus trees",
    ),
    "k3": (
        "Kew Tree of Life Explorer 3.0",
        CREDIT,
        2023,
        KEW.format("3.0"),
        "3.0 · notes updated 2023 · " + BOTH,
        CC,
        "paftol",
        "总树和 353 棵位点树，保留原顺序",
        "Reference tree and 353 locus trees in original order",
    ),
    "z24": (
        "Phylogenomics and the rise of the angiosperms",
        "Zuntini, Carruthers et al.",
        2024,
        "10.5281/zenodo.10778207",
        "Zenodo 10778207 · 10.1038/s41586-024-07324-0",
        CC,
        "z24",
        "发表树、位点与研究内样本号",
        "Published clades, locus trees and study identifiers",
    ),
    "chen": (
        "Alismatales phylogenomic data",
        "Ling-Yun Chen et al.",
        2022,
        "10.6084/m9.figshare.16967767.v9",
        "Figshare v9 · 10.1093/molbev/msac079",
        "CC BY 4.0 (archive), CC BY-NC 4.0 (article)",
        "chen",
        "91 个末端的对照、核树与表 S1 标签定位",
        "91-tip comparison, nuclear evidence and S1 locators",
    ),
    "onek": (
        "One thousand plant transcriptomes and the phylogenomics of green plants",
        "One Thousand Plant Transcriptomes Initiative",
        2019,
        "10.25739/8m7t-4e85",
        "CyVerse · 10.1038/s41586-019-1693-2",
        "ODC PDDL (archive)",
        "onekp",
        "被子植物投影和研究内编号",
        "Angiosperm projections and original sample codes",
    ),
    "sap": (
        "Sapindaceae numerical trees",
        "Buerki et al.",
        2022,
        "10.5281/zenodo.6616570",
        "Zenodo 6616570 · 10.1002/ajb2.1693",
        CC,
        "buerki",
        "无患子科在可配对取样上的数值树",
        "Numerical trees on matched Sapindaceae samples",
    ),
    "voucher": (
        "The Chimonanthus salicifolius genome and transcriptome records",
        "Lv et al.",
        2020,
        "10.1111/tpj.14874",
        "Article and ENA identifiers",
        "Source terms retained. Identifier facts only.",
        "voucher",
        "仅采用两端都直接指定的运行号",
        "Only a run directly specified at both ends",
    ),
}

# study number, geometry, primary registration, prior studies, further sources, scope,
# two titles and two explicit method descriptions
PLANS = [
    (
        10,
        "anchor_fit",
        None,
        (),
        "k4",
        "Kew4",
        "核位点锚点树",
        "Nuclear anchor scaffold",
        "保留由位点拓扑拟合的原始分叉和末端次序。",
        "Keep the original fitted forks and terminal order.",
    ),
    (
        11,
        "anchor_fit",
        None,
        (10,),
        "k4",
        "refit holdout",
        "重新拟合和留出复核",
        "Refit and held-out loci",
        "同一材料上的另一次拟合，留出位点另列。",
        "A refit on the same material, with held-out loci reported separately.",
    ),
    (
        18,
        "registration",
        "previous",
        (10,),
        "k4 z24 chen onek",
        "previous eight_models",
        "原登记与联合分类",
        "Original registration and joint tree",
        "按首次登记保留各研究记录，向前后两个方向核对成员。",
        "Keep study records under the original policy and compare both transfer directions.",
    ),
    (
        20,
        "registration",
        "expanded",
        (18,),
        "",
        "expanded member_transfer",
        "扩展登记",
        "Expanded registration",
        "检查原组是否切开扩展单位。保留组内、组外和对手见证。",
        "Find cuts through expanded units. Record both sides and crossing witnesses.",
    ),
    (
        21,
        "joint_members",
        "expanded",
        (18, 20),
        "",
        "expanded eight_models joint",
        "扩展登记联合分类",
        "Joint fit on expanded units",
        "逐一保留各条件的完整组，分开联合结果与跨条件稳定组。",
        "Distinguish complete clades of each fit from clades common to different fits.",
    ),
    (
        22,
        "original_sides",
        "expanded",
        (10, 20, 21),
        "",
        "AB_CD AC_BD AD_BC original_sister",
        "原四侧核位点检验",
        "Original four-side tests",
        "保留直接姊妹。表中旧结果和 G27 重放结果分列。",
        "Require the original sister. Keep the older result separate from its G27 replay.",
    ),
    (
        23,
        "intersections",
        "expanded",
        (10, 22),
        "",
        "X_Z_Y_D same_unit same_runs",
        "跨研究发表分组异议",
        "Cross-study published conflicts",
        "对每个交叉分组比较双方位点。分列原枝、投影代表及三叶见证。",
        "Compare both panels at each crossing. Separate source branches, projection representatives and witnesses.",
    ),
    (
        24,
        "intersections",
        "expanded",
        (23,),
        "k4",
        "X_Z_Y_D Kew4",
        "邱园原树异议",
        "Conflicts with the Kew reference tree",
        "把同材料的 Kew 4.0 发表树列为对手，标出位点复用。",
        "Challenge the scaffold with the Kew 4.0 tree on the same material and flag locus reuse.",
    ),
    (
        25,
        "exterior",
        "expanded",
        (23, 24),
        "",
        "D DA DB common_diagnostic",
        "限制外侧材料",
        "Restricted exteriors",
        "分别用全外侧、沿两棵原树取得的近邻外侧，交集另作诊断。",
        "Test full and two ancestral exteriors separately. Use their intersection as a diagnostic.",
    ),
    (
        26,
        "extension",
        "expanded",
        (18, 21, 25),
        "",
        "previous expanded per_tree",
        "逐树补入条件",
        "Per-tree membership conditions",
        "每棵历史树分别计算可行成员。单项解不保证联合可行。",
        "Enumerate conditions for each tree. Individual choices can conflict when combined.",
    ),
    (
        27,
        "exterior",
        "scoped",
        (22, 23, 24, 25, 26),
        "voucher",
        "direct_run replay G22 G23 G24 G25",
        "直接运行号与分支重算",
        "Replay after direct run reconciliation",
        "只合并有直接运行号的蜡梅属配对，依次重放原四侧与各项对手。",
        "Merge the direct Chimonanthus run pair only. Replay original sides and challenges in sequence.",
    ),
    (
        28,
        "joint_members",
        "scoped",
        (18, 21, 26, 27),
        "",
        "eighteen_trees working strict",
        "跨十八树的共同成员",
        "Common membership across 18 trees",
        "在同一登记下求共同可行成员的上下界，唯一时才显示完整分组。",
        "Find common membership bounds. Display a full group only for a unique solution.",
    ),
    (
        29,
        "histories",
        "scoped",
        (10, 18, 20, 21, 22, 23, 24, 25, 26, 27, 28),
        "chen",
        "marine observed unknown fixed_topology",
        "海生性状的可行历史",
        "Admissible marine-state histories",
        "分别固定视图、标签、根和代价。保存二态和四态的最优向量、总代价及没有观测的情形。",
        "Condition on view, labels, root and costs. Retain all optimal vectors, total costs and unobserved cases for two or four states.",
    ),
    (
        30,
        "exterior",
        "scoped",
        (27,),
        "sap",
        "near_intersection withdrawals",
        "无患子科的外部材料",
        "Sapindaceae material checks",
        "按可测行等权，保留撤去单份材料后失去整个检验的情况。",
        "Weight usable rows equally and record tests lost on removal of a sample.",
    ),
    (
        31,
        "exterior",
        "scoped",
        (27, 28, 30),
        "",
        "M S N E",
        "观测范围",
        "Observation windows",
        "分开共同材料、同位点放宽取样、各自完整观测和新增位点。",
        "Separate matched samples, shared loci, all native observations and extra loci.",
    ),
    (
        32,
        "replacement",
        "scoped",
        (31,),
        "k3 k4",
        "S_E S3_S4 near all",
        "固定参照换样",
        "Replacement with fixed references",
        "只替换 Maundia 焦点，跨版比较固定 S 作为对照。",
        "Replace only the Maundia focal sample. Hold S fixed for the between-release comparison.",
    ),
    (
        33,
        "exterior",
        "scoped",
        (11, 27, 28, 31, 32),
        "k3 k4",
        "M S N E MN D DA DB common_diagnostic",
        "跨版发表分组复核",
        "Challenges from an earlier Kew tree",
        "在 7,239 对完整运行集合相同的材料上，用原枝确定对手。M 和 N 主检验共同约束分支。",
        "Project original branches onto 7,239 exact run-set pairs. Both M and N constrain retention.",
    ),
    (
        34,
        "matched_change",
        "scoped",
        (33,),
        "k3 k4",
        "Kew4_to_Kew3 same_four_same_locus",
        "逐位点四叶方向转移",
        "Paired quartet transitions",
        "固定同位点、同四份材料，计入未解。读表方向不表示生物演化方向。",
        "Hold locus and quartet fixed and include unresolved outcomes. Table order is not evolutionary direction.",
    ),
]


def build_catalog(resources):
    doc = dict(
        tel=LANGUAGE, dataset="literature", release=PUBLIC, **{k: [] for k in collections_for(LANGUAGE)}
    )
    for key, (title, authors, year, url, version, license, group, zh, en) in CITATIONS.items():
        citation(
            doc,
            "lit16." + key,
            title,
            authors,
            year,
            url,
            version,
            license,
            (
                "提取已发表的拓扑、材料标识或表内事实。",
                "Extract published topology, identifiers or tabular facts.",
            ),
            (zh, en),
            group,
        )
    doc["evidenceFiles"] = resources.declarations()
    for g, geometry, reg, prior, inputs, scope, zh, en, zhmethod, enmethod in PLANS:
        tag = f"g{g}"
        version = {11: "G11-r1", 21: "G21 · expanded joint-kernel-1"}.get(
            g, "g202612" + ("26" if g <= 22 else "27") + "." + str(g)
        )
        sid = "lit16." + tag
        plan = "plan." + tag
        eid = "ev16." + tag
        method = (zhmethod, enmethod)
        dependencies = ["lit16." + k for k in inputs.split()] + [f"lit16.g{i}" for i in prior]
        citation(
            doc,
            sid,
            "TIBO " + tag.upper() + " · " + en,
            "TIBO contributors",
            2026,
            "urn:tibo:linked:" + tag,
            version,
            "Derived research records. Source terms retained. See NOTICE.md.",
            method,
            (zh, en),
            "tibo16",
            dependencies,
        )
        evidence(
            doc,
            eid,
            sid,
            plan + " · study/tel16/bindings.tsv · " + version,
            method,
            "computation",
            "context",
            "programmatic",
        )
        entry = {
            "id": plan,
            "evidence": [eid],
            "version": version,
            "title": pair(zh, en),
            "method": pair(*method),
            "geometry": geometry,
            "prior": [f"plan.g{i}" for i in prior],
            "scopes": scope.split(),
            "bindings": [
                {"role": k, "file": "file." + k} for k, v in resources.plans.items() if plan in v
            ],
        }
        if reg:
            entry["registration"] = "reg." + reg
        if g == 26:
            entry["alternateRegistrations"] = ["reg.previous"]
        if geometry in {"original_sides", "intersections", "exterior", "replacement"}:
            entry["criterion"] = {
                "weight": "equal_rows" if g == 30 else "equal_loci",
                "denominator": "include_unresolved",
                "coverage": "observed_all_four",
                "minimum": 2,
                "majority": "strict_after_any_one_omission",
                "partition": "not_reported" if g in (22, 30) else "alternate_original_order",
            }
        doc["studyPlans"].append(entry)
    return doc
