"""Read-only bilingual explanations over the pinned TEL window edition."""

import argparse
import json
import sys
from collections import defaultdict
from functools import cached_property

from . import ROOT
from .ledger import Ledger
from .study_release import EXPECTED
from .study_windows import WINDOWS

# Only these commands dispatch to methods. Tables and release IDs are fixed in code.
QUERIES = {
    "joint": "layer mask anchor [node]",
    "quartet": "version panel node block record",
    "panel": "version panel",
    "site": "version node block record R position",
    "root": "case root",
    "rate": "source case",
}


class QueryError(ValueError):
    def __init__(self, code, zh, en):
        super().__init__(en)
        self.detail = {"code": code, "zh": zh, "en": en}


def fact(code, value, zh, en):
    return {"code": code, "value": value, "zh": zh, "en": en}


def count(n, zh, en):
    return fact("measured_zero" if n == 0 else "measured_positive", n,
                f"{zh}为 {n}。", f"{en} equals {n}.")


def window(value):
    if value == "-":
        return fact("empty_set", value, "无满足条件的正代价比。", "No positive cost ratio satisfies this condition.")
    lo, hi = value[1:-1].split(",")
    if lo == hi:
        return fact("singleton", value, "仅此代价比满足条件。", "Only this cost ratio qualifies.")
    return fact("interval", value, "按原括号保留端点。", "Endpoint inclusion follows the original brackets.")


class Evidence:
    """Accumulate exact raw rows grouped by file without changing blank fields."""

    def __init__(self, atlas):
        self.atlas = atlas
        self.selected = defaultdict(dict)

    def take(self, role, *key):
        rows = self.atlas.table(role)
        if key not in rows:
            raise QueryError("unknown_key", f"{role} 没有这一复合键。", f"No matching key in {role}.")
        self.selected[role][key] = rows[key]
        return rows[key]

    def output(self):
        out = []
        for role, rows in self.selected.items():
            file = self.atlas.book.index["file." + role]
            out.append(dict(role=role, file=file["file"], sha256=file["digest"],
                            digestOf=file["digestOf"], keys=file["keys"],
                            evidence=file["evidence"], rows=list(rows.values())))
        return out


class Explanations:
    def __init__(self, base=ROOT):
        self.book = Ledger(base=base, release=WINDOWS)
        self.tables = {}

    def table(self, role):
        if role not in self.tables:
            keys = self.book.index["file." + role]["keys"]
            self.tables[role] = {tuple(r[k] for k in keys): r for r in self.book.rows(role)}
        return self.tables[role]

    def explain(self, name, *args, sources=False):
        if name in ("g73", "g77"):
            raise QueryError("unregistered_study", "此研究尚未登记在 p3 中。",
                             "This study is not registered in p3.")
        fields = QUERIES.get(name, "").split()
        if not fields or not sum(not c.startswith("[") for c in fields) <= len(args) <= len(fields):
            raise QueryError("invalid_query", "未知查询或字段数量错误。", "Unknown query or wrong field count.")
        basis = Evidence(self)
        facts = getattr(self, name)(basis, *args)
        result = dict(release=WINDOWS, document=EXPECTED[WINDOWS], argv=[name, *args],
                      facts=facts, basis=basis.output())
        if sources:
            result["sources"] = self.book.citation_chain(
                *(self.book.index["file." + role] for role in basis.selected))
        return result

    @cached_property
    def reference_positions(self):
        return {r[k]: r["position"] for r in self.table("g66.results.anchors").values()
                for k in ("anchor", "kew")}

    @cached_property
    def classes(self):
        return {(layer, mask, pos): group
                for (layer, mask, group), r in self.table("g66.results.cohorts").items()
                for pos in r["anchors"].split(",") if pos}

    def joint(self, b, layer, mask, anchor, node=None):
        b.take("g66.results.conditions", layer, mask)
        group = "0"
        if anchor == "control":
            intervention = fact("control", None, "没有撤参照。", "No reference withdrawn.")
        else:
            if anchor not in self.reference_positions:
                raise QueryError("unknown_anchor", "未登记的参照。", "Unregistered reference.")
            pos = self.reference_positions[anchor]
            reference = b.take("g66.results.anchors", pos)
            group = self.classes.get((layer, mask, pos), "0")
            intervention = fact("withdrawal", anchor, "撤一份参照，零类仍算实际撤项。",
                                "One reference withdrawn, even in cohort zero.")
        row = b.take("g66.results.cohorts", layer, mask, group)
        hard = row["conflicts"] == "0"
        out = dict(intervention=intervention, conflicts=count(
            int(row["conflicts"]), "整层冲突对数", "Layer-wide conflict count"))
        out["layer"] = (fact("hard_feasible", True, "全层要求同时可行。", "All layer demands are jointly feasible.")
                        if hard else fact("hard_infeasible", False, "全层无解，只能查看暂缓诊断。",
                                          "Joint demands are infeasible. Only a deferred diagnostic is available."))
        if node:
            member = b.take("g66.results.members", layer, mask, node)
            bit = 1 << int(group)
            if int(member["loss_mask"], 16) & bit:
                result = fact("not_unique", None, "唯一性消失。", "Uniqueness was lost.")
            elif int(member["change_mask"], 16) & bit:
                result = fact("changed", None, "唯一成员集合改变。", "Unique membership changed.")
            else:
                result = fact("same", member["original"], "唯一成员集合保持。", "Unique membership retained.")
            out["membership" if hard else "deferred_membership"] = result
            if anchor != "control":
                witness = layer, node, reference["anchor"], mask, "1"
                if witness in self.table("g66.witness.states"):
                    state = b.take("g66.witness.states", *witness)
                    label = "witness" if hard else "deferred_witness"
                    out[label] = fact("member_range", [int(state["min_units"]), int(state["max_units"])],
                                      "见证的单位数上下界。", "Unit-count bounds in the witness.")
                    if mask != "7":
                        for identity in self.table("g66.witness.votes"):
                            if identity[:3] == witness[:3]:
                                vote = b.take("g66.witness.votes", *identity)
                                if vote["retained"] == "1" and vote["after_n"] == "0":
                                    out["vote_" + vote["record"]] = fact(
                                        "no_observations", None, "撤参照后此记录无可测编号。",
                                        "No measured markers for this record after withdrawal.")
            if not hard:
                out["membership"] = fact("undefined", None, "全硬成员结果未定义。", "Hard membership is undefined.")
        return out

    def cover(self, b, version, node, block, record):
        role = "g70.counts.coverage"
        prefix = (version, node, block, record)
        rows = [b.take(role, *k) for k in self.table(role) if k[:-1] == prefix]
        if not rows:
            raise QueryError("unknown_coverage", "无此版本和材料组合。", "Unknown release and material combination.")
        return rows

    def quartet(self, b, version, panel, node, block, record):
        r = b.take("g67.results.records", panel, node, block, record)
        original = {
            "original_failed": ("原纳入要求已未通过。", "The original inclusion demand already failed."),
            "untestable": ("原要求成立，但无可测的右侧单撤。", "Original demand passed. No testable right omission."),
            "failed": ("原要求成立，至少一次可测单撤未保持。", "A testable omission failed to retain the original demand."),
            "passed": ("可测单撤均保持原要求。", "Testable omissions retained the original demand."),
        }
        out = {"omission": fact(r["status"], r["direction"] or None, *original[r["status"]])}
        rows = self.cover(b, version, node, block, record)
        if not any(not v["missing"] for v in rows):
            arms = sorted({v["missing"] for v in rows})
            out["coverage"] = fact("missing_arm", arms, "运行登记缺侧，未形成完整四叶。",
                                   "Run registration lacks required sides. No complete quartet.")
            out["comparison"] = fact("no_observations", None, "无配对观测，方向未判。",
                                     "No paired observations. Direction not evaluated.")
            return out
        k = version, panel, node, block, record
        s = b.take("g70.results.summary", *k)
        out["coverage"] = count(int(s["quartets"]), "实测共同四叶数", "Matched quartet count")
        for part in ("native", "paired"):
            p = b.take("g70.results.profiles", *k, part)
            for tag in ("K", "Z"):
                direction = p[tag + "_direction"]
                out[part + "_" + tag] = (
                    fact("direction", direction, "全体与两半通过同一方向。", "Full panel and both halves agree.")
                    if direction else fact("threshold_failed", None, "有观测，未过分半一致门槛。",
                                           "Measured but failed split agreement."))
        for tag in ("K", "Z"):
            halves = [b.take("g70.contrast.limits", *k, tag, "loci", part)["direction"]
                      for part in ("all", "0", "1")]
            if halves[0] in ("A", "B", "C") and len(set(halves)) == 1:
                item = fact("direction", halves[0], "只限制到共同编号时通过。",
                            "Passes when restricted to common markers alone.")
            else:
                item = fact("threshold_failed", None, "只限制到共同编号时未过门槛。",
                            "Fails with common markers alone.")
            out["loci_" + tag] = item
        out["comparison"] = fact(s["state"], {"Kew": s["K"] or None, "Z24": s["Z"] or None},
                                 "同号同叶比较。未通过不能认作相反方向。",
                                 "Matched markers and leaves. Failure does not imply the opposite direction.")
        return out

    def panel(self, b, version, panel):
        data = [k for k in self.table("g67.results.records") if k[0] == panel]
        if not data:
            raise QueryError("unknown_panel", "未知处理。", "Unknown panel.")
        measured = []
        for k in data:
            if any(not r["missing"] for r in self.cover(b, version, *k[1:])):
                measured.append(b.take("g70.results.summary", version, *k))
        paired = sum(bool(r["K"] and r["Z"]) for r in measured)
        return dict(complete=count(len(measured), "能比较的节点与记录组合数", "Comparable node-record count"),
                    both=count(paired, "两树均过分半门槛的组合数", "Count passing on both trees") if measured else
                    fact("no_observations", None, "无完整四叶，不能统计两树都通过的组合。",
                         "No complete quartets. Joint passes cannot be evaluated."))

    def site(self, b, version, node, block, record, right, position):
        r = b.take("g70.counts.quartets", version, node, block, record, right, position)
        b.take("g70.counts.coverage", version, node, block, record, right)
        if r["missing_file"] == "1":
            status = fact("missing_file", None, "缺少该编号的树文件。", "Marker tree file absent.")
        elif r["missing"]:
            status = fact("missing_tip", r["missing"], "树存在，所需叶未齐。", "Tree present, required leaves absent.")
        elif r["vote"] == "U":
            status = fact("unresolved", "U", "四叶未解，保留在分母。", "Unresolved quartet retained in the denominator.")
        else:
            status = fact("resolved", r["vote"], "观察到已解四叶方向。", "Resolved quartet direction observed.")
        return {"quartet": status}

    def root(self, b, case, root):
        r = b.take("g71.results.summary", case, root)
        return dict(every_optimum=window(r["all_only_2"]), at_least_one=window(r["all_allows_2"]))

    def rate(self, b, source, case):
        r = b.take("g74.results.summary", source, case)
        if case != "first":
            b.take("g68.results.scenarios", source, case)
        if case == "full" or r["status"] == "untestable":
            for root in ("0", "1", "free"):
                b.take("g71.results.summary", source if case == "full" else "free", root)
        labels = {
            "untestable": ("来源号不足，表内区间仅为无限制基线。", "Insufficient identifiers. Stored intervals are baseline only."),
            "counterfactual": ("假设替换，不是实测对应。", "Hypothetical substitution, not an observed match."),
            "testable": ("当前对应可检验，不认证同一标本。", "Testable correspondence without specimen certification."),
        }
        out = {"matching": fact(r["status"], r["profile"], *labels[r["status"]])}
        for name, field in (("every_optimum", "all_roots_only_2"), ("at_least_one", "all_roots_allows_2")):
            out[name] = (fact("not_evaluated", None, "无可检验的对应约束。", "No testable matching constraint.")
                         if r["status"] == "untestable" else window(r[field]))
        return out


def main():
    parser = argparse.ArgumentParser(description=__doc__, epilog="\n".join(
        f"{k} {v}" for k, v in QUERIES.items()), formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("request", nargs="*")
    parser.add_argument("--sources", action="store_true")
    parser.add_argument("--base", default=ROOT)
    args = parser.parse_args()
    try:
        if not args.request:
            raise QueryError("invalid_query", "请指定查询条件。", "A query is required.")
        value = Explanations(args.base).explain(*args.request, sources=args.sources)
    except (ValueError, OSError, KeyError) as exc:
        problem = exc.detail if isinstance(exc, QueryError) else dict(
            code="evidence_error", zh="附件缺失、已变或不可读。", en="Evidence missing, changed or unreadable.")
        print(json.dumps({"release": WINDOWS, "error": problem}, ensure_ascii=False), file=sys.stderr)
        return 2
    print(json.dumps(value, ensure_ascii=False, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
