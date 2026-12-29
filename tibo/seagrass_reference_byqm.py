"""G58. Same-tree substitution via a separate, non-run OneKP source code."""

import argparse
from collections import Counter
from itertools import product
from pathlib import Path

from .benchmark import deliver
from .kew3 import META, E, S, bridge, release_rows
from .optional_scores import HALVES, classify
from .quartet_rows import integers, leaves
from .seagrass_reference_counts import K3
from .seagrass_reference_input import HOME, SAMPLE, STUDY, VERSION
from .systematics import dump, ensure, rows

BYQM = 8086
DIR = HOME / "byqm"
VOTES = "ABCU"
PAIRS = tuple(a + b for a in VOTES for b in VOTES)


def regions():
    audit = [
        r
        for r in rows(META / "audit.tsv.gz")
        if r["release"] == "3" and r["identifier"] in {"BYQM", "SRR18139173", "ERR4180185"}
    ]
    ensure(
        len(audit) == 3
        and all(
            r["terminal"] == "unique" and r["id_multiple"] == r["reused"] == "0" for r in audit
        ),
        "old Kew terminals",
    )
    ensure(
        {(int(r["row"]), r["identifier"], r["repository"], r["type"]) for r in audit}
        == {
            (BYQM, "BYQM", "oneKP", "Transcript"),
            (S, "SRR18139173", "INSDC", "Read"),
            (E, "ERR4180185", "INSDC", "Read"),
        },
        "source identity",
    )
    for name, key, target in (
        ("registry/inputs/records", "expanded", SAMPLE),
        ("voucher2/incidence", "tip", "581"),
    ):
        hit = [
            r
            for r in rows(STUDY / (name + ".tsv.gz"))
            if (r["study"], r["sample"]) == ("onekp", "1kp-BYQM")
        ]
        ensure(
            len(hit) == 1 and hit[0]["record"] == "tbm014287" and hit[0][key] == target,
            "unverified OneKP code",
        )
    old = bridge()
    right = {i for i, j in old.items() if 44 <= j <= 67}
    sister = {i for i, j in old.items() if 37 <= j <= 42}
    ensure(
        old[S] == 43 and BYQM not in old and E not in old and (len(right), len(sister)) == (10, 3),
        "G10 regions",
    )
    return right, sister


def cuts(tree):
    """Every edge separating the two paths leaves an entire pair on either side."""
    result = set()

    def visit(t):
        if isinstance(t, int):
            return frozenset({t})
        group = frozenset().union(*(visit(child) for child in t))
        result.add(group)
        return group

    if tree is not None:
        visit(tree)
    return result


def direction(parts, source, r, e, c):
    quartet = {source, r, e, c}
    ensure(len(quartet) == 4, "same tip in two arms")
    matches = set()
    for split in parts:
        side = split & quartet
        if len(side) == 2:
            mate = (side if source in side else quartet - side) - {source}
            matches.add(dict(zip((r, e, c), "ABC", strict=True))[next(iter(mate))])
    ensure(len(matches) <= 1, "incompatible quartet")
    return next(iter(matches), "U")


def cell(tree, right, sister, focus=BYQM, base=S, swap=E):
    present = leaves(tree)
    ne, ns, nx = [int(i in present) for i in (focus, base, swap)]
    r, c = right & present, sister & present
    v, w, z = Counter(), Counter(), Counter()
    if ne:
        parts = cuts(tree)
        for t, u in product(r, c):
            if ns:
                a = direction(parts, base, t, focus, u)
                v[a] += 1
            if nx:
                b = direction(parts, swap, t, focus, u)
                w[b] += 1
            if ns and nx:
                z[a + b] += 1
    ensure(sum(z.values()) == ne * ns * nx * len(r) * len(c), "transfer size")
    for k in VOTES:
        ensure(
            sum(z[k + j] for j in VOTES) == nx * v[k] and sum(z[j + k] for j in VOTES) == ns * w[k],
            "row or column sum",
        )
    return {
        "ne": ne,
        "nr": len(r),
        "nc": len(c),
        "ns": ns,
        "nx": nx,
        **{k: v[k] for k in VOTES},
        **{k.lower(): w[k] for k in VOTES},
        **{k: z[k] for k in PAIRS},
    }


def verdicts(ledger):
    scores, detail = [], []
    for scope, candidate in product(("own", "common"), ("original", "replacement")):
        fields = VOTES if candidate == "original" else VOTES.lower()
        entries = []
        for r in ledger:
            if r["position"] < 0 or (scope == "common" and not r["ns"] * r["nx"]):
                continue
            votes = tuple(r[k] for k in fields)
            if sum(votes):
                entries.append((r["position"], r["locus"], votes))
        key = {"scope": scope, "source": candidate}
        summary, parts = classify(entries)
        scores.append({**key, **summary})
        for half, part in zip(HALVES, parts, strict=True):
            detail.append({**key, "part": half, **part})
    return scores, detail


def run(out=None):
    right, sister = regions()
    labels = {str(i).encode(): i for i in right | sister | {S, E, BYQM}}
    ledger = []
    for i, locus, raw in release_rows(K3):
        ledger.append(
            {"position": i - 1, "locus": locus, **cell(integers(raw, labels), right, sister)}
        )
    ensure(len(ledger) == 354 and ledger[0]["locus"] == "species", "K3 order")
    grades, details = verdicts(ledger)
    transfer = {k: sum(r[k] for r in ledger[1:]) for k in PAIRS}
    return deliver(
        out or DIR,
        {
            "ledger": ledger,
            "grades": grades,
            "details": details,
            "summary.json": dump(
                {
                    "version": VERSION,
                    "scope": "OneKP-code-only",
                    "positions": 353,
                    "gene_transfers": transfer,
                }
            ),
        },
        out is None,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path)
    print(run(**vars(p.parse_args())))
