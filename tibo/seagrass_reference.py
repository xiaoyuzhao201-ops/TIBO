"""G58. Grade the registered removals, missing arms and same-leaf controls from exact votes."""

import argparse
import gzip
import json
import re
from collections import Counter, defaultdict
from itertools import groupby
from pathlib import Path

from . import ROOT
from .benchmark import deliver
from .kew3 import META
from .optional_scores import HALVES, classify
from .seagrass_reference_counts import COUNTS, KEY
from .seagrass_reference_input import (
    ALTERNATE,
    BASE,
    G54,
    HOME,
    PANEL,
    SAMPLE,
    STUDIES,
    STUDY,
    VERSION,
    M,
    P,
    Z,
)
from .systematics import dump, ensure, rows

RESULTS = HOME / "results"
RUN = re.compile(r"[DES]RR[0-9]+")
DETAILS = ("n", "vote", "n0", "half0", "n1", "half1")
STAGES = ("before", "shared", "after")
CATALOG = ROOT / "site/data/catalog.json.gz"


def audit_sources():
    target = list(rows(COUNTS / "coverage.tsv.gz"))
    anchor = {r["anchor"] for r in target}
    tested = {r["unit"] for r in target}
    by_record = {r["record"]: r for r in rows(STUDY / "voucher2/incidence.tsv.gz")}
    units = {
        rec: r["unit"]
        for r in rows(STUDY / "g28/results/units.tsv.gz")
        for rec in r["records"].split(",")
    }
    registered = {r[k] for r in target for k in ("record", "reference") if r[k]}
    catalog = json.loads(gzip.decompress(CATALOG.read_bytes()))["rows"]
    old = list(rows(META / "audit.tsv.gz"))
    ids = defaultdict(list)
    for r in old:
        for run in RUN.findall(r["identifier"]):
            ids[r["release"], run].append(r)
    tally = Counter((r[3], id_) for r in catalog for id_ in RUN.findall(r[10]))
    output = []
    for rec, sample, _, study, name, *_rest in catalog:
        if units.get(rec) not in anchor | tested:
            continue
        source = _rest[5]
        v = by_record[rec]
        ensure((sample, study) == (v["sample"], v["study"]), "source registry")
        code = sample.removeprefix("1kp-") if study == "onekp" else ""
        row = {
            "record": rec,
            "unit": units[rec],
            "role": "t" if units[rec] in anchor else "e",
            "study": study,
            "sample": sample,
            "tip": v["tip"],
            "label": name,
            "source": source,
            "code": code,
        }
        for release in ("3", "4"):
            if code:
                hits = [
                    r
                    for r in old
                    if r["release"] == release
                    and r["identifier"] == code
                    and r["repository"] == "oneKP"
                    and r["type"] == "Transcript"
                ]
                policy = "code"
            elif RUN.fullmatch(source):
                ensure(tally[study, source] == 1, "nonunique run in current study")
                hits = ids[release, source]
                policy = "run"
            else:
                hits = []
                policy = "not_run"
            usable = (
                len(hits) == 1
                and hits[0]["terminal"] == "unique"
                and hits[0]["trimmed"] == hits[0]["reused"] == hits[0]["id_multiple"] == "0"
                and (
                    policy == "code"
                    or (hits[0]["identifier"], hits[0]["repository"], hits[0]["type"])
                    == (source, "INSDC", "Read")
                )
            )
            row["k" + release + "_status"] = (
                policy
                if usable
                else "not_run"
                if policy == "not_run"
                else "absent"
                if not hits
                else "unverified"
            )
            row["k" + release + "_row"] = hits[0]["row"] if usable else ""
        output.append(row)
    ensure(registered == {r["record"] for r in output if r["study"] != "kew4"}, "material scope")
    hits = {(r["unit"], r["k3_status"], r["k3_row"]) for r in output if r["k3_row"]}
    ensure(
        hits
        == {(M, "run", "6174"), (P, "run", "7723"), (Z, "run", "10693"), (SAMPLE, "code", "8086")},
        "old counterparts",
    )
    ensure(not any(r["k4_row"] and r["role"] == "e" for r in output), "additional old e")
    return sorted(output, key=lambda r: r["record"])


def parse(r):
    return (
        int(r["position"]),
        r["locus"],
        tuple(int(r[k]) for k in "ABCU"),
        tuple(int(r[k]) for k in "abcu"),
    )


def stages(data):
    before = []
    shared = []
    after = []
    shifts = [0] * 4
    for i, locus, u, v in data:
        if i < 0:
            continue
        ensure(all(a >= b >= 0 for a, b in zip(u, v, strict=True)), "removal not nested")
        if sum(u):
            before.append((i, locus, u))
        if sum(v):
            shared.append((i, locus, u))
            after.append((i, locus, v))
            for j in range(4):
                shifts[j] += u[j] * sum(v) != v[j] * sum(u)
    return (before, shared, after), shifts


def signature(r):
    return tuple(str(r[k]) for k in DETAILS)


def profile(group):
    return tuple(str(r[k]) for r in group for k in ("n", "vote"))


def tables():
    for name, field in (("ledger", None), ("common", "alternate"), ("kew3", "scope")):

        def key(r, field=field):
            return (r.get(field, "native"), *(r[k] for k in KEY))

        for key_, it in groupby(rows(COUNTS / (name + ".tsv.gz")), key):
            scope, *tag = key_
            group = list(it)
            start = int(group[0]["position"])
            ensure(
                start == (-1 if scope == "full" else 0)
                and all(int(r["position"]) == j for j, r in enumerate(group, start)),
                "gene order",
            )
            yield {"dataset": name, "scope": scope, **dict(zip(KEY, tag, strict=True))}, group


def compare(versions):
    summaries = []
    for (scope, t, node, u, q), panels in sorted(versions.items()):
        if scope == "paired":
            p, a = PANEL, "kew3"
        else:
            a = scope
            p = ALTERNATE[a]
        ensure(panels.keys() == {a, p}, "incomplete shared leaf pair")
        for stage, k in (("before", 2), ("after", 3)):
            stats = Counter()
            for x, y in zip(panels[p], panels[a], strict=True):
                left, right = x[k], y[k]
                ensure(x[:2] == y[:2] and sum(left) == sum(right), "shared leaf denominator")
                if scope == "z24-contracted":
                    ensure(left == right, "projected contraction mismatch")
                elif scope != "paired":
                    more, less = (left, right) if scope == "chen-contracted" else (right, left)
                    ensure(
                        all(more[i] >= less[i] for i in range(3)) and more[3] <= less[3],
                        "contraction reversal",
                    )
                stats["measured"] += bool(sum(left))
                stats["different"] += left != right
                for j, c in enumerate("ABCU"):
                    stats[c] += left[j] != right[j]
            summaries.append(
                {
                    "scope": scope,
                    "anchor": t,
                    "node": node,
                    "unit": u,
                    "question": q,
                    "first": p,
                    "second": a,
                    "stage": stage,
                    **stats,
                }
            )
    return summaries


def losses(group, data):
    entries, shifts = stages(data)
    side = group[0]["role"]
    q = group[0]["question"]
    n, shared, after = map(len, entries)
    counts = Counter()
    for r in group:
        if int(r["position"]) < 0:
            continue
        counts["positions"] += 1
        counts["t_seen"] += int(r["present"])
        counts["e_seen"] += int(r["n3" if q == "I" else "n1"])
        for j in range(1, 5):
            counts["absent" + str(j)] += r["n" + str(j)] == "0"
        counts["unresolved"] += int(r["U"]) > 0 and all(r[c] == "0" for c in "ABC")
    ensure(shared == after, "unmatched positions")
    evidence = {"role": side, **counts, "measured": n, "lost": n - shared, "shared": shared}
    for j, c in enumerate("ABCU"):
        evidence["shift_" + c] = shifts[j] if shared else ""
    return entries, evidence


def verify(results):
    requested = {k[1:]: k for k in results}
    ensure(len(requested) == len(results), "nonunique native series")
    seen = {}
    for f in (BASE, STUDY / "g41/scores"):
        for r in rows(f / "profiles.tsv.gz"):
            k = tuple(r[v] for v in KEY[1:])
            if k in requested:
                ensure(k not in seen, "duplicate native profile")
                seen[k] = signature(r)
    removed = {}
    for r in rows(G54 / "scores/changes.tsv.gz"):
        if r["anchor"] in (M, P):
            k = tuple(r[v] for v in KEY)
            if k in results:
                ensure(k not in removed, "duplicate withdrawal")
                removed[k] = signature(r)
    for key, (own, post) in results.items():
        ensure(seen[key[1:]] == own, "G40/G41 disagreement")
        if key[2] in STUDIES:
            ensure(removed.get(key, own) == post, "G54 disagreement")
    return len(seen), len(removed)


def score():
    native = {}
    comparisons = defaultdict(dict)
    profiles, details, missing = [], [], []
    for key, series in tables():
        tag = tuple(key[k] for k in KEY)
        data = [parse(r) for r in series]
        windows, why = losses(series, data)
        missing.append({**key, **why})
        grades = []
        for stage, window in zip(STAGES, windows, strict=True):
            summary, parts = classify(window)
            grades.append(profile(parts))
            profiles.append({**key, "stage": stage, **summary})
            for half, part in zip(HALVES, parts, strict=True):
                details.append({**key, "stage": stage, "part": half, **part})
        if key["dataset"] == "ledger":
            ensure(tag not in native, "duplicate ledger")
            native[tag] = (grades[0], grades[-1])
        elif key["scope"] in {*ALTERNATE, "paired"}:
            comparisons[key["scope"], tag[0], tag[1], tag[3], tag[4]][tag[2]] = data
    n, m = verify(native)
    return {
        "profiles": profiles,
        "details": details,
        "losses": missing,
        "comparisons": compare(comparisons),
        "materials": audit_sources(),
        "summary.json": dump(
            {"version": VERSION, "series": len(missing), "original_verified": n, "G54_changes": m}
        ),
    }


def run(out=None):
    return deliver(out or RESULTS, score(), out is None)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path)
    print(run(**vars(p.parse_args())))
