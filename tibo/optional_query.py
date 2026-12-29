"""G39. Look up an optional unit, its linked block, or a single study's quartet counts."""

import argparse

from .optional_contractions import OUT
from .optional_counts import check_cell
from .optional_input import AUDIT, G28, LAYERS, NODE, PANELS, PRIMARY
from .optional_scores import HALVES, RESULTS
from .systematics import dump, ensure, rows


def query(member=None, *, panel=None, question="O", locus=None, window="own", subset="all"):
    ensure(panel is None or panel in (*PANELS, "chen-loci"), "unknown panel")
    ensure(question in ("O", "I", "Ostar", "O579", "O584", "Iprojected"), "unknown question")
    ensure(window in ("own", "joint") and subset in HALVES, "unknown window or subset")
    ensure(window == "own" or question in ("O", "I"), "joint is limited to original O/I")
    ensure(locus is None or (member and panel), "choose one member and panel for a locus")
    bounds = [
        r
        for r in rows(RESULTS / "bounds.tsv")
        if r["policy"] == "split" and r["treatment"] == "all"
    ]
    result = {"node": NODE, "scope": "single_target", "bounds": bounds}
    if member is None:
        ensure(
            not panel and (question, window, subset) == ("O", "own", "all"),
            "choose a unit or record",
        )
        return result
    identities = [
        r
        for r in rows(G28 / "units.tsv.gz")
        if member == r["unit"] or member in r["records"].split(",")
    ]
    ensure(len(identities) == 1, "unknown or ambiguous G28 identifier")
    unit = identities[0]["unit"]
    linked = [
        r for r in rows(RESULTS / "members.tsv") if r["unit"] == unit and r["policy"] == "split"
    ]
    ensure(linked, "unit is not an optional G39 member")
    selected = [r for r in rows(RESULTS / "profiles.tsv.gz") if r["unit"] == unit]
    available = {r["panel"] for r in selected}
    result.update(
        identity=identities[0],
        layers={layer: next((r for r in linked if r["layer"] == layer), None) for layer in LAYERS},
        primary_registration={p: p in available for p in PRIMARY},
    )
    if panel is not None and panel not in available:
        result["status"] = "not_registered"
        return result
    profiles = [
        r
        for r in selected
        if (not panel or panel == r["panel"])
        and r["question"] == question
        and r["window"] == window
        and r["subset"] == subset
    ]
    ensure(profiles, "question not defined on the selected panel")
    result.update(status="registered", profiles=profiles)
    if panel in ("onekp-loci", "onekp-uncontracted") and question == "O":
        result["posthoc_O"] = next(r for r in rows(OUT / "limits.tsv") if r["unit"] == unit)
    if locus is not None:
        # Return the raw row even when a window excludes it, and label that distinction.
        ensure(
            subset == "all" and window == "own",
            "raw locus lookup uses the original own window only",
        )
        found = next(
            (
                r
                for r in rows(AUDIT / "cells.tsv.gz")
                if r["panel"] == panel
                and r["unit"] == unit
                and r["question"] == question
                and r["locus"] == locus
            ),
            None,
        )
        ensure(found is not None, "unknown study-specific marker")
        data = tuple(int(found[k]) for k in ("x", "z", "y", "d", "xz", "xy", "yz", "u"))
        check_cell(question, data)
        result["cell"] = {
            "locus": locus,
            "sizes": list(data[:4]),
            "A": data[4],
            "B": data[5],
            "C": data[6],
            "U": data[7],
            "measured": bool(sum(data[4:])),
        }
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("member", nargs="?")
    p.add_argument("--panel", choices=(*PANELS, "chen-loci"))
    p.add_argument("--question", default="O")
    p.add_argument("--locus")
    p.add_argument("--window", choices=("own", "joint"), default="own")
    p.add_argument("--subset", choices=HALVES, default="all")
    try:
        print(dump(query(**vars(p.parse_args()))), end="")
    except ValueError as error:
        p.error(str(error))
