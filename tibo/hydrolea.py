"""G38. Query paired and unpaired Hydrolea counts, visibility and five-tip witnesses."""

import argparse
import json
from collections import Counter

from .early_counts import GENES, SIGNALS, WORDS
from .early_decisions import source
from .hydrolea_balance import OUTPUT as BALANCE
from .hydrolea_counts import BOTH, ENDPOINTS, STATES, decode
from .hydrolea_input import CELLS, NODE, VERSION, Design, Z
from .hydrolea_scores import RESULTS
from .hydrolea_scores import run as score
from .hydrolea_witness import OUTPUT as EXAMPLES
from .quartet_rows import direction, distances, integers, leaves
from .systematics import ensure, rows


def witness(r):
    """Read one numerical five-tip tree and verify both directions by distance."""
    xyz = tuple(int(r[k]) for k in ("x", "y", "d"))
    x, y, d = xyz
    tree = integers(r["tree"].encode("ascii"))
    tips = {*Z, *xyz}
    ensure(
        len(tips) == 5 and leaves(tree) == tips and (int(r["z1"]), int(r["z2"])) == Z,
        "wrong leaves",
    )
    distances_ = distances(tree)
    word = "".join(WORDS[direction(distances_, x, z, y, d)] for z in Z)
    ensure(word == r["word"] and int(r["n"]) > 0, "wrong witness direction")
    return r


def inspect_cell(r):
    cell = decode(r)
    n = sum(cell[13:])
    return {
        "gene": r["gene"],
        "coverage": dict(zip(("x", *ENDPOINTS, "y", "d"), cell[:5], strict=True)),
        "endpoints": {
            s: dict(zip(SIGNALS, cell[5 + 4 * i : 9 + 4 * i], strict=True))
            if sum(cell[5 + 4 * i : 9 + 4 * i])
            else None
            for i, s in enumerate(ENDPOINTS)
        },
        "paired_choices": n,
        "paired": dict(zip(STATES, cell[13:], strict=True)) if n else None,
    }


def query(test=None, scope=None, version=None, gene=None, change=None):
    """The two endpoints always refer to the same X,Y,D choices on paired rows."""
    ensure(not (gene and change), "choose a locus or a first observed transition")
    summary = json.loads(source(RESULTS, "summary.json").read_bytes())
    if test is None:
        ensure(all(v is None for v in (scope, version, gene, change)), "choose a test first")
        return {
            "node": NODE,
            "version": VERSION,
            "primary": summary["primary"],
            "halves": summary["half"],
            "tests": list(dict.fromkeys(r["test"] for r in rows(source(RESULTS, "contexts.tsv")))),
        }
    spec = json.loads(source(CELLS, "summary.json").read_bytes())
    ensure(test in spec["tests"], "unknown test")
    reference = {
        "node": NODE,
        "version": VERSION,
        "test": test,
        "positions": [r for r in rows(source(RESULTS, "contexts.tsv")) if r["test"] == test],
    }
    if scope is None:
        ensure(version is None and gene is None and change is None, "choose scope and version")
        return {
            **reference,
            "primary": [r for r in rows(source(RESULTS, "primary.tsv")) if r["test"] == test],
        }
    ensure(
        scope in spec["scopes"] and version in spec["scopes"][scope][0], "invalid scope and version"
    )
    key = {"scope": scope, "version": version, "test": test}

    def selected(folder, file):
        return (r for r in rows(source(folder, file)) if all(r[k] == v for k, v in key.items()))

    reference["panel"] = key
    if gene is not None:
        ensure(gene in GENES, "unknown locus")
        (cell,) = (r for r in selected(CELLS, "switches.tsv.gz") if r["gene"] == gene)
        return {**reference, "locus": inspect_cell(cell)}
    if change is not None:
        ensure(scope in BOTH and change in STATES, "first examples cover primary scopes only")
        hits = [witness(r) for r in selected(EXAMPLES, "examples.tsv") if r["word"] == change]
        ensure(len(hits) <= 1, "repeated example")
        return {**reference, "transition": change, "example": hits[0] if hits else None}
    return {
        **reference,
        "visibility": next(selected(RESULTS, "visibility.tsv.gz")),
        "profiles": list(selected(RESULTS, "profiles.tsv.gz")),
        "paired": list(selected(RESULTS, "switches.tsv.gz")),
        "post_hoc_balance": list(selected(BALANCE, "means.tsv.gz")),
    }


def check_examples():
    """Check completeness, first positive locus, five-tip roles and source identifiers."""
    spec = Design()
    wanted = {}
    for r in rows(source(CELLS, "switches.tsv.gz")):
        if r["scope"] in BOTH and r["joint"]:
            for word, n in zip(STATES, decode(r)[13:], strict=True):
                if n:
                    wanted.setdefault((r["scope"], r["version"], r["test"], word), (r["gene"], n))
    count = Counter()
    from .early_counts import Questions

    lookup = Questions().pairs
    reverse = {v: k for k, v in spec.coding[spec.scopes[BOTH[1]][0][-1]].items()}
    for r in rows(source(EXAMPLES, "examples.tsv")):
        witness(r)
        k = (r["scope"], r["version"], r["test"], r["word"])
        ensure(
            wanted.pop(k, None) == (r["gene"], int(r["n"])),
            "incorrect example count or first locus",
        )
        for role in ("x", "y", "d", "z1", "z2"):
            x = int(r[role])
            ensure(x in spec.sets[r["test"]][role[0]], "wrong arm")
            ensure(
                lookup[x]["runs"] == r[role + "_run"]
                and str(reverse.get(x, "")) == r[role + "_z24"],
                "wrong mapping",
            )
        count[r["word"]] += 1
    meta = json.loads(source(EXAMPLES, "summary.json").read_bytes())
    ensure(
        not wanted and meta == {"examples": sum(count.values()), "cells": dict(count)},
        "missing examples",
    )
    return meta


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("test", nargs="?")
    p.add_argument("--scope")
    p.add_argument("--version")
    p.add_argument("--gene")
    p.add_argument("--change", choices=STATES)
    p.add_argument(
        "--check", action="store_true", help="recompute profiles, balances and five-tip checks"
    )
    a = p.parse_args()
    if a.check:
        from .hydrolea_balance import run as balance

        ensure(not any((a.test, a.scope, a.version, a.gene, a.change)), "use --check on its own")
        score()
        balance()
        result = {**query(), **check_examples()}
    else:
        result = query(a.test, a.scope, a.version, a.gene, a.change)
    print(json.dumps(result, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
