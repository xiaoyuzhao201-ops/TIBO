"""G59. Read equal-identifier contrasts, original leaves, or a deposited tree's projection."""

import argparse
import json

from .benchmark import deliver
from .early_decisions import source
from .early_kew import GENES
from .historical_counts import COUNTS
from .historical_results import AXES, EXCLUDE, RESULTS, calculate
from .historical_sources import VERSION
from .systematics import dump, ensure, rows


def read(directory, table):
    return rows(source(directory, table + (".tsv" if table == "grades" else ".tsv.gz")))


def verify():
    for d in (COUNTS, RESULTS):
        for f in json.loads((d / "manifest.json").read_text()):
            source(d, f)
    deliver(RESULTS, calculate(), True)
    return dict(
        version=VERSION,
        counts=json.loads(source(COUNTS, "summary.json").read_text()),
        checks=json.loads(source(RESULTS, "summary.json").read_text()),
        raw_replayed=False,
    )


def query(scope="triple", drop=0, locus="", identifier=""):
    ensure(scope in AXES and drop in EXCLUDE, "invalid comparison or reference")

    def chosen(row):
        return row["scope"] == scope and int(row["drop"]) == drop

    if identifier:
        found = [r for r in read(COUNTS, "registers") if r["identifier"] == identifier]
        ensure(found, "identifier not in registered scope")
        return dict(
            version=VERSION,
            identifier=identifier,
            registration=found,
            records=[r for r in read(COUNTS, "scope") if identifier in (r["source"], r["code"])],
            deleted=[r for r in read(COUNTS, "deletions") if r["identifier"] == identifier],
        )
    info = dict(
        version=VERSION,
        columns=AXES[scope],
        withdrawn=drop,
        interpretation="x1, x2, x3 use ERR4180185 in Kew 1.1, 2.1, 3.0. s3 uses SRR18139173 in 3.0. BYQM is a code only.",
        order=["Maundia", "R", "BYQM", "C"],
        directions="A = 12, B = 13, C = 14, U = unresolved. '-' lacks an arm, '.' lacks a file.",
    )
    if locus:
        ensure(locus in GENES or locus == "species", "use published Gene_ID or species")
        info["ledger"] = [
            r
            for r in read(COUNTS, "ledger")
            if r["locus"] == locus and drop not in (int(r["r"]), int(r["c"]))
        ]
        for name in ("occurrences", "locations"):
            info[name] = [r for r in read(COUNTS, name) if r["locus"] == locus]
        info["words"] = [
            r for r in read(RESULTS, "transitions") if chosen(r) and r["locus"] == locus
        ]
    else:
        for name in ("grades", "details", "contrasts", "joint"):
            info[name] = [
                r for r in read(RESULTS, name) if chosen(r) and (name != "joint" or int(r["count"]))
            ]
    return info


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--scope", choices=AXES, default="triple")
    p.add_argument("--drop", choices=EXCLUDE, type=int, default=0)
    group = p.add_mutually_exclusive_group()
    group.add_argument("--identifier", default="")
    group.add_argument("--locus", default="")
    group.add_argument("--verify", action="store_true")
    args = p.parse_args()
    try:
        print(
            dump(
                verify()
                if args.verify
                else query(args.scope, args.drop, args.locus, args.identifier)
            )
        )
    except (ValueError, KeyError) as exc:
        p.error(str(exc))
