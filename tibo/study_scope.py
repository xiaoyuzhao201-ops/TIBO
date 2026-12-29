"""Inspect inclusion and exclusion on the same record, with an optional locus and joint cell."""

import argparse
import json
import sys
from fractions import Fraction

from . import ROOT
from .ledger import Ledger
from .study_explain import Evidence, Explanations, QueryError, count, fact
from .study_layers import LAYERS
from .study_layers_checks import CELLS, decode
from .study_release import EXPECTED


def grade(row, prefix):
    result = {field: int(row[prefix + field]) for field in ("n", "n0", "n1")}
    for source in "KZ":
        value = row[prefix + source]
        if value in ("A", "B", "C"):
            status = fact("direction", value, "稳健过线。", "Robust direction.")
        else:
            status = fact(value, None, *{
                "no_registration": ("无外侧登记。", "No registered outer tip."),
                "unobserved": ("已登记但无实测号。", "Registered but unobserved."),
                "insufficient": ("至少一半不足两号。", "Fewer than two loci in a half."),
                "unresolved": ("有观测，未稳健过线。", "Observed without a robust direction."),
            }[value])
        result[source] = status
        result[source + "_bounds"] = {d: row[prefix + source + "_" + d] or None for d in "ABC"}
    return result


def site(b, k, step, layer, position, cell):
    r = b.take("g73.counts.cells", k[0], *k[2:], k[1], position)
    out = dict(position=position, locus=r["locus"], cell=cell)
    if r["missing_file"] == "1":
        full = fact("missing_file", None, "旧版树文件缺失。", "Earlier tree file missing.")
    elif not r["AA"]:
        full = fact("missing_tip", None, "共同四叶所需叶未齐。", "Required shared tips missing.")
    else:
        full = count(int(r[cell]), "全域该格数", "Full cell count")
    out["full"] = full
    if full["value"] is None:
        return out
    saved = b.take("g76.counts.observed", *k, position)
    parts = list(map(decode, saved["counts"].split(";")[:int(step)]))
    index = CELLS.index(cell)
    if not int(layer["size"]):
        shell = fact("no_registration", None, "该层无登记。", "No registration at this layer.")
    elif parts[-1] is None:
        shell = fact("unobserved", None, "该号本层无共同四叶。", "No matched quartet here.")
    else:
        shell = count(parts[-1][index], "单层该格数", "Single-layer cell count")
    out["shell"] = shell
    seen = [v for v in parts if v]
    if seen:
        leaf = Fraction(sum(v[index] for v in seen), sum(map(sum, seen)))
        equal = sum(Fraction(v[index], sum(v)) for v in seen) / len(seen)
        out["cumulative"] = fact("measured_zero" if not leaf else "measured_positive",
                                 dict(leaf=str(leaf), equal=str(equal), layers=len(seen)),
                                 "该号该格累计份额，未解计入分母。",
                                 "Cumulative cell shares at this locus including unresolved quartets.")
    else:
        p = b.take("g76.results.profiles", *k, step)
        out["cumulative"] = (fact("no_registration", None, "累计无登记。", "No registration yet.")
                             if p["cumulative"] == "0" else
                             fact("unobserved", None, "该号累计无观测。", "Locus not observed yet."))
    return out


class Scope(Explanations):
    def __init__(self, base=ROOT):
        self.book = Ledger(base=base, release=LAYERS)
        self.tables = {}

    def explain(self, version, panel, node, block, record, step, *, position=None, cell=None, sources=False):
        if cell is not None and (cell not in CELLS or position is None):
            raise QueryError("invalid_cell", "格名须配原位置，并取 A、B、C、U 中两个字母。",
                             "A joint cell requires a position and two letters from A, B, C, U.")
        if not step.isascii() or not step.isdigit() or step.startswith("0"):
            raise QueryError("invalid_step", "层号从 1 起。", "Steps start at 1.")
        b = Evidence(self)
        k = version, panel, node, block, record
        facts = {"inclusion": self.quartet(b, *k)}
        coverage = b.take("g73.counts.coverage", version, node, block, record)
        argv = [*k, step]
        if position is not None:
            argv.extend(["--position", position, "--cell", cell or "CC"])
        if coverage["missing"]:
            facts["exclusion"] = fact("missing_arm", coverage["missing"],
                                      "排除题缺臂，未建分层面板。", "Missing exclusion arms. No layer panel.")
        else:
            own = b.take("g73.results.summary", *k, "own")
            facts["exclusion"] = fact("direction", {s: own[s + "_O"] for s in "KZ"},
                                      "排除题各用自身范围。", "Exclusion on its own matched loci.")
            layer = b.take("g76.counts.layers", version, node, step)
            leaf = b.take("g76.results.profiles", *k, step)
            equal = b.take("g79.results.profiles", *k, step)
            facts.update(shell=grade(leaf, "shell_"), leaf=grade(leaf, "near_"), equal=grade(equal, ""))
            if position is not None:
                facts["site"] = site(b, k, step, layer, position, cell or "CC")
        result = dict(release=LAYERS, document=EXPECTED[LAYERS], argv=argv, facts=facts, basis=b.output())
        if sources:
            result["sources"] = self.book.citation_chain(
                *(self.book.index["file." + role] for role in b.selected))
        return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for field in "version panel node block record step".split():
        parser.add_argument(field)
    parser.add_argument("--position")
    parser.add_argument("--cell")
    parser.add_argument("--sources", action="store_true")
    args = parser.parse_args()
    try:
        value = Scope().explain(**vars(args))
    except (ValueError, OSError, KeyError) as exc:
        problem = exc.detail if isinstance(exc, QueryError) else dict(
            code="evidence_error", zh="附件缺失、已变或不可读。", en="Evidence missing, changed or unreadable.")
        print(json.dumps({"release": LAYERS, "error": problem}, ensure_ascii=False), file=sys.stderr)
        return 2
    print(json.dumps(value, ensure_ascii=False, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
