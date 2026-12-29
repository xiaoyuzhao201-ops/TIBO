"""Append G35–G39 evidence and the scope study to the first public TEL."""

import gzip
from hashlib import sha256
from itertools import groupby
from operator import itemgetter

from . import ROOT
from .study_files import Resources, fetch, reader, resolved
from .validate import loads, require

FOLDER = "study/tel_followup"
INVENTORY = FOLDER + "/bindings.tsv"
INVENTORY_HASH = "25b9292f40f2d501c873dc1b5a756bbe65e92567ee93c0d118258a59b0dfa3a7"
FOLLOWUP = "p20261227.2"
LARGE = "g39.independent.cells"
LARGE_SIZE = 87_736_632
LARGE_DIGEST = "bd0c21157bd02bed24e8ac46bb1cf11043405982666f691c147f5ce206066de0"


class FollowupResources(Resources):
    """Fixed catalog extension. Never take a physical path from the TEL being checked."""

    large = {LARGE: (LARGE_SIZE, LARGE_DIGEST)}

    def __init__(self, base=ROOT):
        super().__init__(base)
        self.extend(INVENTORY, INVENTORY_HASH)

    def extend(self, inventory, digest):
        """Only the newest roles are added to the next edition. Old roles remain readable."""
        raw = fetch(self.base, inventory)
        require(sha256(raw).hexdigest() == digest, "changed follow-up catalog")
        self.added = []
        with reader(raw) as stream:
            require(next(stream) == ["role", "file", "plans", "keys"], "follow-up header")
            for role, path, plans, keys in stream:
                require(role not in self.files, "repeated research role")
                self.added.append(role)
                self.files[role] = path, keys.split(",")
                self.plans[role] = plans.split(",")

    def load(self, role):
        if role not in self.large:
            return super().load(role)
        # Only these exact, independently hashed tables exceed the ordinary 72 MiB ceiling.
        size, digest = self.large[role]
        path = resolved(self.base, self.files[role][0])
        with gzip.open(path, "rb") as stream:
            raw = stream.read(size + 1)
        require(
            len(raw) == size
            and digest == sha256(raw).hexdigest() == self.scans.setdefault(role, digest),
            "invalid large evidence table " + role,
        )
        return raw

    def describe(self, role):
        path, keys = self.files[role]
        if not path.endswith(".json") and role not in self.large:
            return super().describe(role)
        raw = self.load(role)
        extra = {}
        if role in self.large:
            # Keep unit keys for just one contiguous group of the compound key.
            with reader(raw) as stream:
                cols = next(stream)
                require(
                    cols[:7]
                    == "node panel question unit record tip".split()
                    + ["locus" if role == LARGE else "n"]
                    and len(set(cols)) == len(cols)
                    and set(keys) <= set(cols)
                    and "unit" in keys,
                    "large evidence columns",
                )
                prefix = itemgetter(*(cols.index(k) for k in keys if k != "unit"))
                seen = set()
                n = 0
                for group, rows in groupby(stream, prefix):
                    require(group not in seen, "repeated evidence group")
                    seen.add(group)
                    units = set()
                    for fields in rows:
                        require(
                            len(fields) == len(cols) and fields[3] not in units,
                            "invalid or repeated unit",
                        )
                        units.add(fields[3])
                        n += 1
            extra = dict(columns=cols, rowCount=n, keys=keys)
        else:
            require(
                keys == ["-"] and isinstance(loads(raw.decode()), dict), "JSON manifest expected"
            )
        return dict(
            id="file." + role,
            evidence=["ev16." + p.removeprefix("plan.") for p in self.plans[role]],
            file=path,
            media="tsv" if extra else "json",
            compression="gzip" if path.endswith(".gz") else "plain",
            digestOf="uncompressed_bytes",
            digest=self.scans[role],
            bytes=len(raw),
            **extra,
        )


# Dependencies explicitly include the experimental design, not just the latest tree touched.
# All added classifications still use the same G27 partition, and G35 retains the G33 topology.
PLANS = {
    "g35": (
        ("g33", "g34"),
        ("gpwg", "k3", "k4"),
        "exterior",
        "native_main fixed_arms marked_missing grouped_diagnostic withdraw_one_tip",
        ("禾本科的同材料复查", "Matched grass material"),
        (
            "固定 G33 主问题，以 GPWG III 主处理为判据。分拆、撤样与同材料联表单列。",
            "Keep the G33 questions and judge the main GPWG III treatment. Separate splits, withdrawals and paired counts.",
        ),
    ),
    "g36": (
        ("g33", "g34"),
        ("k1", "k2", "k3", "k4"),
        "matched_change",
        "134 234 1234 234x 1234x same_four_same_locus",
        ("相同四叶的早期版本对照", "Earlier releases on identical quartets"),
        (
            "固定 G34 的 50 题。每个编号先取全部指定版本的共同实见叶，再统计联合方向。撤去修订名单另列。",
            "Fix 50 G34 questions and intersect observed leaves by locus and release before counting joint directions. Keep withdrawals separate.",
        ),
    ),
    "g37": (
        ("g33", "g35", "g36"),
        ("k1", "k2", "k3", "k4"),
        "exterior",
        "native matched_134 matched_234 same_early_version_same_primary common_diagnostic",
        ("早期核位点树上的既有对手", "Earlier trees against existing opponents"),
        (
            "同一早期版本同一主问题在本版和三版共同范围同时稳健支持同一个非候选方向才收起分支。",
            "Contract only if the same early release and primary question support one noncandidate split in both native and three-way scopes.",
        ),
    ),
    "scope37": (
        ("g35", "g36", "g37"),
        (),
        "exterior",
        "posthoc N S M E remove_two gpwg_shared_34 gpwg_shared_134 gpwg_shared_234 gpwg_shared_1234",
        ("先限编号，再限叶集", "Restricting loci before leaves"),
        (
            "事后在同一早期树上分开编号筛选和共同叶限制，另核对 GPWG III 与各版同一四叶。不改分类。",
            "Separate marker selection from leaf restriction on fixed early trees. Check shared GPWG III quartets. Post hoc, no classification change.",
        ),
    ),
    "g38": (
        ("g33", "g37"),
        ("k3", "k4", "z24"),
        "replacement",
        "18512 18513 native paired 34 34+z24-loci.literal_runs posthoc_balance",
        ("两份 Hydrolea 的同位点对照", "Hydrolea replacements on shared loci"),
        (
            "固定 X、Y、D，在两个 Z 都出现时比较两种诱导四叶。另报单份范围、均值分解和五叶见证。",
            "Hold X, Y, D fixed and compare two induced quartets where both Z leaves occur. Keep native, mean decomposition and witness records.",
        ),
    ),
    "g39": (
        ("g27", "g28", "g29", "g37"),
        ("z24", "onek", "chen"),
        "joint_members",
        "i10-n00065 O I own split full all defer_conflicts posthoc_replace_onekp",
        ("泽泻目一个候选组的成员边界", "Membership bounds for one Alismatales candidate"),
        (
            "只对一个候选组核验纳入和排除各自的必要条件。按块传播，另列未收缩 OneKP 的事后替换。",
            "Check opposite necessary conditions for one target, propagate over blocks and separate the post hoc replacement of the OneKP treatment.",
        ),
    ),
}
REUSED = {
    "g35": ["g33.inputs.matrix", "g33.inputs.cases", "kew3_pair.pairs"]
    + ["g33.results." + k for k in ("working", "strict", "whole_working", "whole_strict")],
    "g36": ["g34.inputs.matched", "g34.results.contexts", "kew3_pair.pairs"],
    "g37": ["g33.inputs.cases", "g33.inputs.tests", "g33.inputs.matrix"],
    "scope37": ["g33.inputs.matrix", "kew3_pair.pairs", "maundia.loci"],
    "g38": ["g33.counts.panels", "g33.inputs.matrix", "kew3_pair.pairs"],
    "g39": [
        "g28.results.units",
        "g28.results.sets",
        "g28.results.claims",
        "g29.trees.nodes",
        "voucher2.incidence",
    ],
}


def add_plans(doc, files):
    from .research import citation
    from .study_catalog import BOTH, CC, CREDIT, KEW

    for key, version, year, count in (("k1", "1.1", 2022, 347), ("k2", "2.1", 2023, 351)):
        citation(
            doc,
            "lit16." + key,
            "Kew Tree of Life Explorer " + version,
            CREDIT,
            year,
            KEW.format(version),
            f"{version} · notes updated {year} · {BOTH}",
            CC,
            (
                "按原运行集合对齐可见叶并保留原多叉。",
                "Match full run sets and retain original multifurcations.",
            ),
            (f"{count} 棵位点树与取样标识", f"{count} locus trees and sample identifiers"),
            "paftol",
        )
    citation(
        doc,
        "lit16.gpwg",
        "Grass Phylogeny Working Group III: data repository",
        "Arthan et al., Grass Phylogeny Working Group III",
        2024,
        "10.5281/zenodo.13778480",
        "Zenodo v3 · 2024-09-18 · 10.1111/nph.20263",
        "CC BY 4.0. Zenodo also lists GPL-3.0-or-later. Data only, no upstream code.",
        (
            "按完整运行集合提取数值树、标识和作者处理名。",
            "Project published trees and labels by complete run sets.",
        ),
        (
            "442 项对应，三套处理复用材料。",
            "442 correspondences with material reused across three treatments.",
        ),
        "gpwg",
    )
    versions = {k: "g20261227." + k[1:] for k in PLANS if k.startswith("g")}
    versions["scope37"] = "scope37.20261227.1"
    register(doc, files, INVENTORY, PLANS, REUSED, versions)


def register(doc, files, inventory, plans, reused, versions):
    from .catalog import pair
    from .research import citation, evidence

    doc["evidenceFiles"].extend(files.describe(k) for k in files.added)
    for key, (prior, source, geometry, scopes, title, method) in plans.items():
        version = versions[key]
        sid, eid, plan = "lit16." + key, "ev16." + key, "plan." + key
        citation(
            doc,
            sid,
            "TIBO " + key.upper() + " · " + title[1],
            "TIBO contributors",
            2026,
            "urn:tibo:linked:" + key,
            version,
            "Derived records. Source terms retained. See NOTICE.md.",
            method,
            title,
            "tibo16",
            ["lit16." + k for k in (*source, *prior)],
        )
        evidence(
            doc,
            eid,
            sid,
            f"{plan} · {inventory} · {version}",
            method,
            "computation",
            "context",
            "programmatic",
        )
        roles = reused[key] + [k for k in files.added if plan in files.plans[k]]
        entry = dict(
            id=plan,
            evidence=[eid],
            version=version,
            title=pair(*title),
            method=pair(*method),
            geometry=geometry,
            registration="reg.scoped",
            prior=["plan." + k for k in prior],
            scopes=scopes.split(),
            bindings=[dict(role=k, file="file." + k) for k in roles],
        )
        if geometry in ("replacement", "exterior"):
            entry["criterion"] = dict(
                weight="equal_loci",
                denominator="include_unresolved",
                coverage="observed_all_four",
                minimum=2,
                majority="strict_after_any_one_omission",
                partition="alternate_original_order",
            )
        doc["studyPlans"].append(entry)


def inherit(parent, previous, release):
    """Make independent lists. No inherited record, registration or historical decision is edited."""
    from .study_release import EXPECTED
    from .study_validation import checksum

    require(checksum(parent) == EXPECTED[previous], "wrong edition for research follow-up")
    doc = {k: (list(v) if isinstance(v, list) else v) for k, v in parent.items()}
    doc["release"] = release
    return doc


def link(doc, parent, identity):
    from .study_release import EXPECTED
    from .study_validation import content

    previous = parent["release"]
    doc["researchBundles"] = [
        dict(
            id=identity,
            evidence=[r["id"] for r in doc["evidence"]],
            profile="linked-studies-1",
            publicRelease=doc["release"],
            parent=dict(tel=parent["tel"], release=previous, digest=EXPECTED[previous]),
            plans=[r["id"] for r in doc["studyPlans"]],
            registrations=[r["id"] for r in doc["registrations"]],
            classifications=[r["id"] for r in doc["classifications"]],
            content=content(doc),
            closed=True,
        )
    ]
    return doc


def append_studies(parent, files):
    from .study_followup_decisions import check_decisions
    from .study_followup_joint import calculate as shared
    from .study_followup_material import check_hydrolea, check_membership
    from .study_followup_scope import calculate, write_or_check
    from .study_release import PUBLIC

    doc = inherit(parent, PUBLIC, FOLLOWUP)
    add_plans(doc, files)
    check_decisions(doc, files)
    write_or_check(files, calculate(files))
    write_or_check(files, shared(files))
    check_hydrolea(files)
    check_membership(doc, files)
    return link(doc, parent, "linked.followup")
