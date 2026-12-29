"""Reconcile G41 treatment substitutions with the archived score and count ledgers."""

from collections import Counter, defaultdict
from hashlib import sha256

from .boundary_input import FOCUS, QUESTIONS
from .boundary_scores import FLAGS, PROFILE
from .sensitivity_counts import REPLACE, VERSION
from .sensitivity_scores import merge
from .study_followup_decisions import agrees, index
from .validate import loads, require


def markers(files, design):
    count = Counter(r["panel"] for r in files.read("g40.counts.markers"))
    base = index(files, "g40.counts.ledger", "panel", "node", "question")
    focus = {
        (r["panel"], r["question"]): r
        for r in files.read("g39.counts.all")
        if r["panel"] in REPLACE and r["question"] in QUESTIONS
    }
    totals = Counter()
    entries = 0
    for r in files.read("g41.counts.ledger"):
        panel, node, q = r["panel"], r["node"], r["question"]
        old = base[REPLACE[panel], node, q]
        agrees(r, loci=count[REPLACE[panel]], units=old["units"])
        require(
            int(r["units"]) == len(design.available(node, REPLACE[panel])),
            "wrong G41 available samples",
        )
        if int(r["units"]) == 0:
            agrees(r, sha256=sha256().hexdigest())
        if node == FOCUS and (panel, q) in focus:
            require(r == focus.pop((panel, q)), "changed G39 alternate count")
        totals[panel] += int(r["loci"]) * int(r["units"])
        entries += 1
    expected = dict(
        version=VERSION,
        by_panel=dict(totals),
        replacements=REPLACE,
        cells=sum(totals.values()),
        blocks=entries,
    )
    require(
        not focus and expected == loads(files.load("g41.counts.metadata").decode()),
        "G41 replacement count metadata",
    )
    return count


def profiles(files, source, counts):
    prior = {}
    if source == "g41":
        prior = {
            (r["panel"], r["question"], r["unit"], r["subset"]): r
            for r in files.read("g39.results.profiles")
            if r["panel"] in REPLACE and r["question"] in QUESTIONS and r["window"] == "own"
        }
    for r in files.read(source + ".scores.profiles"):
        p = r["panel"]
        k = counts[REPLACE.get(p, p)]
        require(int(r["n0"]) <= (k + 1) // 2 and int(r["n1"]) <= k // 2, "impossible G41 coverage")
        if source == "g41" and r["node"] == FOCUS:
            for subset, n, call in (
                ("all", "n", "vote"),
                ("even", "n0", "half0"),
                ("odd", "n1", "half1"),
            ):
                agrees(
                    prior.pop((p, r["question"], r["unit"], subset)),
                    record=r["record"],
                    tip=r["tip"],
                    n=r[n],
                    vote=r[call],
                )
        yield tuple(int(r[k]) if k in ("tip", "n", "n0", "n1") else r[k] for k in PROFILE)
    require(not prior, "G39 unpaired alternate grade")


def score(files, design):
    counts = markers(files, design)
    for group, key in (("counts", "ledger"), ("scores", "profiles")):
        main = files.load(f"g41.{group}.{key}")
        require(main == files.load("g41.independent." + key), "changed independent G41 " + key)
        del main
    result = merge(
        design, profiles(files, "g41", counts), base_profiles=profiles(files, "g40", counts)
    )
    for key, raw in result.items():
        role = "metadata" if key == "summary.json" else key.removesuffix(".tsv.gz")
        require(
            files.load("g41.scores." + role) == raw.encode(), "G41 reconstructed profiles " + key
        )


def requirements(files, panel):
    """Compare the five alternate block matrices by key, reusing only the G40 baseline."""
    role = "g40.scores.blocks" if panel == "g40" else "g41.scores." + panel + ".blocks"
    by_layer = defaultdict(dict)
    for r in files.read(role):
        key = r["node"], r["block"]
        matrix = by_layer[r["layer"]]
        require(key not in matrix, "duplicate block requirement")
        matrix[key] = tuple(int(r[k]) for k in FLAGS)
    if panel != "g40":
        n = 0
        for r in files.read("g41.independent." + panel + ".blocks"):
            fields = by_layer[r["layer"]][r["node"], r["block"]]
            require(fields == tuple(int(r[k]) for k in FLAGS), "changed G41 independent block")
            n += 1
        require(n == sum(map(len, by_layer.values())), "G41 independent block count")
    (row,) = files.read("g41.constraints." + panel + ".inputs")
    agrees(row, source="blocks.tsv.gz", sha256=files.scans[role])
    return by_layer
