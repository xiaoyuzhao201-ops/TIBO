"""Compare fixed native domains. Supplying the Chen supplement also recovers the individual classes."""

import argparse
import json
import sys
from fractions import Fraction
from hashlib import sha256
from pathlib import Path

if __name__ == "__main__":
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from tibo.ledger import Ledger
from tibo.study_projections import PROJECTIONS
from tibo.study_projections_checks import BLOCK, TARGET
from tibo.study_release import EXPECTED
from tibo.validate import require


def signature(counts):
    data = "".join(f"{s}\t{k}\t{n}\n" for (s, k), n in sorted(counts.items()))
    return sha256(data.encode()).hexdigest()


def reconstruct(book, chen):
    from study.g62.independent import pareto
    from study.g62.independent.slices import restrict
    from study.g83.audit import independently
    from study.marine_inputs.inputs import load
    from tibo import ROOT

    coding = load(ROOT, chen)
    states = {r["g27"]: int(r["marine"]) for r in coding if r["marine"]}
    domain = {r["block"]: frozenset(r["owners"].split(","))
              for r in book.rows("g77.results.domains") if r["profile"] == "d4"}
    owners = book.row("g92.results.domains", ["d4-080.092"])["row"]["owners"]
    domain[BLOCK] = frozenset(owners.split(","))
    with restrict(1, 1, True):
        shape = next(v for (p, layer, rep), v in pareto.data() if p == "g40" and layer == "strict" and not rep)
        return independently(shape, domain, states)


def compare(chen=None, sources=False):
    book = Ledger(release=PROJECTIONS)
    roles = ["g92.results.histories", "g83.results.spectrum", "g92.results.cases"]
    basis = [book.row(roles[0], [d, "native", "1", "11"])
             for d in ("d4-092", "d4-080.092", "d5-092.101")]
    base, withdrawn, released = [r["row"] for r in basis]
    cases = list(book.rows(roles[2]))
    require(all(r["domain"] == (withdrawn if r["step"] == "5" else base)["domain"] for r in cases),
            "Wrong withdrawal projection")
    counts = {"d4": {}, "d5": {}}
    for r in book.rows(roles[1]):
        if r["policy"] == "native":
            counts[r["profile"]][int(r["score"]), r["optima"]] = int(r["count"])
    original, later = counts["d4"], counts["d5"]
    require(signature(original) == base["sha256"] and signature(later) == released["sha256"]
            and original.keys() <= later.keys(), "Unmatched original classes")
    common_extra = int(withdrawn["overlap"])
    require(withdrawn["lost"] == "0" and int(withdrawn["classes"]) == len(original) + int(withdrawn["added"])
            and 0 <= common_extra <= min(int(withdrawn["added"]), len(later)-len(original)),
            "Aggregation requires the same retained baseline")
    result = dict(release=PROJECTIONS, document=EXPECTED[PROJECTIONS], policy="native", root=0, cost="1:1",
                  baseline=len(original), common_extra=common_extra, shared=len(original) + common_extra,
                  g69_only=int(withdrawn["added"]) - common_extra,
                  g77_only=len(later) - len(original) - common_extra,
                  target_shares={r["domain"]: str(Fraction(int(r["target"]), int(r["total"])))
                                 for r in (withdrawn, released)},
                  basis=basis, independently_recounted=False)
    if chen is not None:
        roles += ["g77.results.domains", "g92.results.domains"]
        moved = reconstruct(book, chen)
        require(signature(moved) == withdrawn["sha256"] and original.keys() <= moved.keys()
                and moved[TARGET] == int(withdrawn["target"]) and sum(moved.values()) == int(withdrawn["total"]),
                "Mismatch in reconstructed histogram")
        sets = dict(common_extra=(later.keys() & moved.keys()) - original.keys(),
                    g69_only=moved.keys() - later.keys(), g77_only=later.keys() - moved.keys())
        require(all(len(items) == result[name] for name, items in sets.items()), "Class differences disagree")
        result.update(independently_recounted=True, classes={k: sorted(v) for k, v in sets.items()})
    if sources:
        result["sources"] = book.citation_chain(*(book.index["file." + r] for r in roles))
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--chen", type=Path)
    parser.add_argument("--sources", action="store_true")
    args = parser.parse_args()
    print(json.dumps(compare(args.chen, args.sources), ensure_ascii=False, indent=2))
