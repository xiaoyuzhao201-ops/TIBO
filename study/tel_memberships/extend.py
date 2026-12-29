"""Count G91 assignments and G94 extensions for simultaneous node-mask restrictions."""

import argparse
import json
import sys
from collections import Counter, defaultdict
from math import prod
from pathlib import Path

if __name__ == "__main__":
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from tibo.ledger import Ledger
from tibo.study_memberships import MEMBERSHIPS
from tibo.study_release import EXPECTED
from tibo.validate import require


def project(choices=(), *, prior=False, sources=False, book=None):
    if book is None:
        book = Ledger(release=MEMBERSHIPS)
    require(book.doc["release"] == MEMBERSHIPS, "requires p20261229.8")
    require(not (choices and prior), "choose masks or prior")
    roles = [
        "g91.results.nodes",
        "g91.results.patterns",
        "g94.results.patterns",
        "g94.results.blocks",
    ]
    valid = {}
    for r in book.rows(roles[0]):
        valid[r["node"], r["mask"]] = r
    if prior:
        choices = [k for k, r in valid.items() if r["prior"] == "1"]
    requested = {}
    for n, m in choices:
        require(n not in requested, "duplicate node " + n)
        require((n, m) in valid, "unknown node or mask " + n + "/" + m)
        requested[n] = m
    options = defaultdict(list)
    labels = {}
    for r in book.rows(roles[1]):
        b, j = r["block"], int(r["bit"])
        labels[b] = j
        options[b]
        if all(
            int(r["bits"][int(valid[n, m]["index"])]) == int(m) >> j & 1
            for n, m in requested.items()
        ):
            options[b].append(r["option"])
    weights = Counter((r["block"], r["option"]) for r in book.rows(roles[2]))
    breakdown = []
    for r in book.rows(roles[3]):
        b = r["block"]
        restricted = options.get(b, [""])
        breakdown.append(
            {
                "block": b,
                "bit": labels.get(b),
                "unit": r["unit"],
                "record": r["record"],
                "options": restricted,
                "positions": sum(weights[b, x] for x in restricted),
            }
        )
    projected = prod(map(len, options.values()))
    extended = prod(row["positions"] for row in breakdown)
    result = {
        "release": MEMBERSHIPS,
        "sha256": EXPECTED[MEMBERSHIPS],
        "choices": requested,
        "scope": "minimum_record",
        "g91": projected,
        "g94": extended,
        "status": "compatible" if projected else "incompatible",
        "blocks": breakdown,
    }
    if sources:
        result["sources"] = book.citation_chain(
            *(book.index["file." + r] for r in roles)
        )
    return result


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    mode = cli.add_mutually_exclusive_group()
    mode.add_argument(
        "--choose", action="append", nargs=2, metavar=("NODE", "MASK"), default=[]
    )
    mode.add_argument("--prior", action="store_true")
    cli.add_argument("--sources", action="store_true")
    args = cli.parse_args()
    try:
        print(
            json.dumps(
                project(args.choose, prior=args.prior, sources=args.sources),
                ensure_ascii=False,
                indent=2,
            )
        )
    except ValueError as e:
        cli.error(str(e))
