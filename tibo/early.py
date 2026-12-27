"""G36. Query a shared-locus comparison, or reconstruct a quartet on historical numerical trees."""

import argparse
import json
from collections import Counter
from fractions import Fraction
from pathlib import Path

from . import early_counts, early_results
from .early_counts import (
    CELLS,
    COLUMNS,
    GENES,
    MODES,
    Questions,
    source_tables,
    versions,
)
from .early_results import RESULTS, VERSION, restrict, witness
from .registry import verify_files
from .systematics import ensure, rows
from .window_counts import decimal


def path(name):
    return RESULTS / (name + ".tsv.gz")


def validate():
    verify_files(
        RESULTS,
        (
            "summary.json",
            *(
                path(k).name
                for k in (
                    "profiles",
                    "margins",
                    "comparison",
                    "sensitivity",
                    "contexts",
                    "example",
                    "reuse",
                )
            ),
        ),
    )
    verify_files(CELLS, ("windows.tsv.gz", "summary.json"))


def compare(folder):
    """Compare the entire independent replay, including zero coverage and original halves."""
    validate()

    def signatures(file, columns=()):
        return Counter(
            tuple(r[c] for c in columns) if columns else tuple(r.values()) for r in rows(file)
        )

    for name, reference, columns in [
        ("audit", CELLS / "windows.tsv.gz", ("mode", "gene", "test", *COLUMNS, "counts")),
        ("example", path("example"), ("gene", "test", *COLUMNS, "word")),
        ("reuse", path("reuse"), ("mode", "gene", "identity", "tests", "n")),
    ]:
        ensure(
            signatures(folder / (name + ".tsv.gz"), columns) == signatures(reference, columns),
            "independent mismatch " + name,
        )
    fields = ("mode", "test", "version", "usable", "vote", "n0", "n1", "half0", "half1")
    fraction_fields = ("xz", "xy", "yz", "unresolved", "min_xz", "min_xy", "min_yz")

    def key(r, convert=False):
        values = []
        for name in fraction_fields:
            if convert:
                value = r["u" if name == "unresolved" else name]
                values.append(decimal(Fraction(value)) if value else "")
            else:
                values.append(r[name])
        return tuple(r[c] for c in fields) + tuple(values)

    ensure(
        Counter(key(r, True) for r in rows(folder / "votes.tsv.gz"))
        == Counter(key(r) for r in rows(path("profiles"))),
        "independent profile mismatch",
    )
    return "joint integers, reuse, focal quartets, margins and directions agree"


def query(topic=None, mode=None, gene=None, quartet=None):
    validate()
    if topic is None:
        ensure(not any((mode, gene, quartet)), "supply a test or node")
        return json.loads((RESULTS / "summary.json").read_bytes())
    contexts = [r for r in rows(path("contexts")) if topic in (r["node"], r["test"])]
    tests = {r["test"] for r in contexts}
    ensure(tests, "unknown G36 identifier")
    ensure(mode in MODES or mode is None, "unknown window")
    ensure(not quartet or gene, "a quartet requires a locus")
    ensure(
        not gene or (gene in GENES and mode and len(tests) == 1),
        "select one test, --mode and a known gene ID",
    )

    def selected(source):
        return [
            r
            for r in rows(source)
            if r["test"] in tests
            and (not mode or r["mode"] == mode)
            and (not gene or r.get("gene", gene) == gene)
        ]

    result = {
        "edition": VERSION,
        "contexts": contexts,
        "comparison": selected(path("comparison")),
        "profiles": selected(path("profiles")),
        "withdrawal": selected(path("sensitivity")),
    }
    if not gene:
        return result
    (test,) = tests
    q = Questions()
    pack = next(p for g, p in source_tables() if g == gene)
    arms = restrict(q, pack, mode, test)
    (cell,) = selected(CELLS / "windows.tsv.gz")
    ensure(all(int(cell[k]) == len(a) for k, a in zip(COLUMNS, arms)), "wrong membership")
    result.update(
        joint=cell,
        margins=selected(path("margins")),
        sources=[pack[v][1] for v in versions(mode)],
        material=dict(zip(COLUMNS, arms)),
    )
    if quartet or all(arms):
        chosen = quartet if quartet else [a[0] for a in arms]
        ensure(
            len(chosen) == 4 and all(t in a for t, a in zip(chosen, arms)),
            "quartet not in this ordered, measured panel (X Z Y D)",
        )
        word, answer = witness(q, pack, mode, chosen)
        ensure(
            any(z.startswith(word + ":") for z in cell["counts"].split(",")), "missing witness state"
        )
        result["witness"] = {
            "word": word,
            "material": {k: q.pairs[t] for k, t in zip(COLUMNS, chosen)},
            "sources": answer,
        }
    return result


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("topic", nargs="?", help="G10 node or G33 question")
    p.add_argument("--mode", choices=MODES)
    p.add_argument("--gene")
    p.add_argument("--quartet", type=int, nargs=4, metavar=("X", "Z", "Y", "D"))
    group = p.add_mutually_exclusive_group()
    group.add_argument(
        "--check", action="store_true", help="recount and regrade from the released numerical trees"
    )
    group.add_argument("--independent", type=Path, help="compare a fresh study/g36/independent replay")
    a = p.parse_args()
    try:
        if a.check or a.independent:
            ensure(not any((a.topic, a.mode, a.gene, a.quartet)), "choose check or query")
            if a.check:
                early_counts.run()
                early_results.run()
                print(VERSION, "verified")
            else:
                print(VERSION, compare(a.independent))
        else:
            print(json.dumps(query(a.topic, a.mode, a.gene, a.quartet), ensure_ascii=False, indent=2))
    except ValueError as e:
        p.error(str(e))


if __name__ == "__main__":
    main()
