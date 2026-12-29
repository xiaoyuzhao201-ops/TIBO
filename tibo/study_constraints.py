"""TEL binding for G40. Only feasible, member-invariant groups become classifications."""

import argparse
import gzip
from itertools import groupby
from operator import itemgetter
from pathlib import Path

from . import ROOT
from .boundary_logic import POLICIES
from .study_followup import FOLLOWUP, FollowupResources, inherit, link, register
from .study_followup_decisions import agrees
from .study_followup_scope import panel, partition, read_manifest, series_at
from .systematics import tsv
from .validate import require
from .window_counts import DIRECTIONS, decimal, side_profiles

FOLDER = "study/tel_constraints"
INVENTORY = FOLDER + "/bindings.tsv"
INVENTORY_HASH = "ce326808233159aa09b54c3f78fd8900cc6090ffe61e216431707bf1b2b53827"
CONSTRAINTS = "p20261227.3"
VERSIONS = {"scope37audit": "scope37.20261227.2", "g40": "g20261227.40"}
PLANS = {
    "scope37audit": (
        ("scope37",),
        (),
        "matched_change",
        "posthoc NS SM NM",
        ("三项位点和叶集差值", "Three contrasts of marker and leaf restrictions"),
        (
            "从早期版整数分别复算 S−N、M−S、M−N。保留首表字节与原判读，不新增样本。",
            "Recompute S−N, M−S and M−N on the same archived integers. Preserve the original observations and decisions.",
        ),
    ),
    "g40": (
        ("g27", "g28", "g29", "g37", "g39"),
        ("z24", "onek", "chen"),
        "joint_members",
        "O I own working strict " + " ".join(POLICIES) + " unique_only least_solution_witness",
        (
            "全材料成员要求的组间相容性",
            "Joint compatibility of whole-sample membership constraints",
        ),
        (
            "分层核验全部约束。无解保留冲突，不出树。暂缓和只排除另列。仅将成员在所有解中不变的组画入对应分类。",
            "Test every requirement together in each layer. Preserve infeasibility and separate deferral and exclusion-only diagnostics. Display only groups with invariant membership.",
        ),
    ),
}
INPUTS = [
    "voucher2.incidence",
    "g28.results.units",
    "g27.g23.inputs.matching",
    "g27.g23.inputs.scaffold",
    "g37.results.working",
    "g37.results.strict",
    "g28.results.sets",
    "g28.results.claims",
    "g29.trees.nodes",
]
REUSED = {
    "scope37audit": [
        "g37.counts.manifest",
        "g33.inputs.tests",
        "maundia.loci",
        "scope37.effects",
        "scope37.windows",
    ],
    "g40": INPUTS
    + [
        "g37.results.whole_working",
        "g37.results.whole_strict",
        "g39.counts.ledger",
        "g39.results.profiles",
        "g39.results.bounds",
    ],
}


class ConstraintResources(FollowupResources):
    def __init__(self, base=ROOT):
        super().__init__(base)
        self.extend(INVENTORY, INVENTORY_HASH)


def decomposition(files):
    """All deltas have an explicit source and destination. Never subtract rounded table values."""
    info = read_manifest(files)
    width = len(info["tests"])
    prior = iter(files.read("scope37.effects"))
    for v in "12":
        left = panel(files.base, info, "n" + v)
        right = panel(files.base, info, "m" + v + "34_" + v)
        for j, key in enumerate(info["tests"]):
            a, b = series_at(left, j, width), series_at(right, j, width)
            profiles, _, means, _ = side_profiles({False: a, True: b}, partition(a, b))
            row = next(prior)
            votes = {w: profiles[w]["vote"] for w in "NSME"}
            agrees(row, early=v, test=key, **votes)
            item = dict(early=v, test=key, primary=row["primary"], **votes)
            for d in DIRECTIONS:
                for pair in ("NS", "SM", "NM"):
                    x, y = pair
                    value = decimal(means[y][d] - means[x][d]) if means[x] and means[y] else ""
                    item[pair + "_" + d] = value
                    if y == "M":
                        require(value == row[x + "_" + d], "p2 delta changed")
            yield item
        del left, right
    require(next(prior, None) is None, "unpaired G37 window")


def topology_key(layer, policy):
    """Two identical strict tables reuse one path, with separately checked conditions."""
    if layer == "strict" and policy == "split_deferred":
        policy = "split"
    return "g40.views." + layer + "_" + policy


def derived(files):
    yield "scope37.decomposition", tsv(list(decomposition(files))).encode()
    seen = {}
    for (layer, policy), data in groupby(
        files.read("g40.results.trees"), itemgetter("layer", "policy")
    ):
        if policy == "baseline":
            continue
        key = topology_key(layer, policy)
        table = tsv(
            [{col: r[col] for col in ("id", "parent", "sample", "source", "target")} for r in data]
        ).encode()
        if key in seen:
            require(table == seen[key], "strict split and deferral trees differ")
        else:
            seen[key] = table
            yield key, table
    require(
        set(seen) == {k for k in files.files if k.startswith("g40.views.")},
        "G40 topology inventory",
    )


def write_or_check(files, out=None):
    for role, raw in derived(files):
        if out is None:
            require(files.load(role) == raw, "changed G40 projection or delta table " + role)
        else:
            path = out / Path(files.files[role][0]).name
            with path.open("xb") as stream:
                stream.write(gzip.compress(raw, mtime=0))


def classification(layer, policy):
    return f"class.g40.{layer}.{policy}"


def declare_views(doc, files):
    upstream = {r["id"]: r for r in doc["classifications"]}
    for r in files.read("g40.results.summary"):
        layer, policy = r["layer"], r["policy"]
        if r["feasible"] == "0" or policy == "baseline":
            continue
        origin = upstream["class.g37.whole." + layer]
        require(
            r["root"] == origin["root"]
            and int(r["unique"]) == origin["groups"] + int(r["newly_unique"]),
            "wrong number of unique G40 extensions",
        )
        doc["classifications"].append(
            dict(
                id=classification(layer, policy),
                evidence=["ev16.g40"],
                study="plan.g40",
                registration=origin["registration"],
                space="units",
                layer=layer,
                window=policy,
                root=r["root"],
                terminals=origin["terminals"],
                groups=int(r["unique"]),
                projectionOf=origin["projectionOf"],
                topology="file." + topology_key(layer, policy),
            )
        )


def append_constraints(parent, files):
    from .study_constraints_replay import replay

    doc = inherit(parent, FOLLOWUP, CONSTRAINTS)
    register(doc, files, INVENTORY, PLANS, REUSED, VERSIONS)
    write_or_check(files)
    replay(doc, files)
    declare_views(doc, files)
    return link(doc, parent, "linked.constraints")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--base", type=Path, default=ROOT)
    parser.add_argument(
        "--out", type=Path, help="new directory for the eight topologies and three-way deltas"
    )
    args = parser.parse_args()
    if args.out:
        args.out.mkdir(parents=True, exist_ok=False)
    write_or_check(ConstraintResources(args.base), args.out)
    print("G40 topology slices and scope37 deltas complete")


if __name__ == "__main__":
    main()
