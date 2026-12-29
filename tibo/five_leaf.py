"""Look up G43 by node or unit, including raw five-leaf witnesses for a Z24 locus."""

import argparse
from collections import Counter

from .early_decisions import source
from .five_leaf_counts import COUNTS, METRIC, PANELS, PRIMARY, TIPS, VERSION
from .five_leaf_scores import RESULTS, WINDOWS
from .five_leaf_theory import THEORY, check_witness
from .systematics import dump, ensure, rows


def query(member=None, *, panel=PRIMARY, window="native", locus=None, pattern=None):
    ensure(panel in PANELS and window in WINDOWS, "unknown panel or window")
    selected = [
        r
        for r in rows(source(RESULTS, "units.tsv"))
        if r["panel"] == panel
        and r["window"] == window
        and (member is None or member in (r["unit"], r["record"], r["node"], r["block"]))
    ]
    ensure(selected, "unknown G43 identifier")
    result = {"version": VERSION, "panel": panel, "window": window, "decisions": selected}
    if member is None or len(selected) > 1:
        ensure(locus is None and pattern is None, "choose one G43 unit to see witnesses")
        return result
    key = selected[0]

    def matches(r):
        return r["panel"] == panel and r["node"] == key["node"] and r["unit"] == key["unit"]

    result["profiles"] = [
        r for r in rows(source(RESULTS, "profiles.tsv.gz")) if matches(r) and r["window"] == window
    ]
    ensure(len(result["profiles"]) == 2, "profile count")
    if pattern is not None:
        ensure(pattern in THEORY, "impossible five-leaf word")
        result["theory"] = THEORY[pattern]
        result["raw_pattern"] = next(
            r
            for r in rows(source(RESULTS, "observed.tsv.gz"))
            if matches(r) and r["pattern"] == pattern
        )
    if locus is not None:
        site = next(
            (
                r
                for r in rows(source(RESULTS, "sites.tsv.gz"))
                if matches(r) and r["window"] == window and r["locus"] == locus
            ),
            None,
        )
        ensure(site is not None, "unknown G43 locus")
        result["site"] = site
        result["raw_margins"] = next(
            r for r in rows(source(COUNTS, "margins.tsv.gz")) if matches(r) and r["locus"] == locus
        )
    if locus is not None or pattern is not None:
        # The witness is from the unfiltered five-leaf population. A window may
        # omit it even when a particular topology occurs in the original tree.
        witnesses = []
        for r in rows(source(COUNTS, "witnesses.tsv.gz")):
            if (
                matches(r)
                and (locus is None or r["locus"] == locus)
                and (pattern is None or r["pattern"] == pattern)
            ):
                check_witness(
                    r["pattern"], tuple(int(r[k]) for k in TIPS), tuple(int(r[k]) for k in METRIC)
                )
                witnesses.append(r)
                if locus is None:
                    break
        result["raw_witnesses"] = witnesses
        if locus is not None:
            found = Counter({r["pattern"]: int(r["count"]) for r in witnesses})
            if pattern is None:
                ensure(sum(found.values()) == int(site["joint"]), "incomplete locus witnesses")
            else:
                result["raw_locus_count"] = found[pattern] if int(site["joint"]) else None
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("member", nargs="?")
    parser.add_argument("--panel", choices=PANELS, default=PRIMARY)
    parser.add_argument("--window", choices=WINDOWS, default="native")
    parser.add_argument("--locus")
    parser.add_argument("--pattern")
    try:
        print(dump(query(**vars(parser.parse_args()))), end="")
    except ValueError as e:
        parser.error(str(e))
