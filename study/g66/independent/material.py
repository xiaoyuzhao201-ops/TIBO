"""Audit G66 from study-level registrations, ENA, and the G24 numeric trees."""

import argparse
import gzip
import json
import re
from copy import copy
from fractions import Fraction
from pathlib import Path
from tempfile import TemporaryDirectory

from tibo.benchmark import deliver
from tibo.boundary_counts import CELL, compile_counter, submit
from tibo.boundary_input import STUDY, Design
from tibo.early_decisions import source
from tibo.published_panels import numerical
from tibo.systematics import DATA, ensure, rows, tsv

HOME = STUDY / "g66"
OUT = HOME / "independent/materials"


def links(d, votes):
    inc = {r["record"]: r for r in rows(STUDY / "voucher2/incidence.tsv.gz")}
    catalog = json.loads(
        gzip.decompress((STUDY.parent / "site/data/catalog.json.gz").read_bytes())
    )
    index = {r[0]: r for r in catalog["rows"]}
    metadata = list(rows(source(HOME / "independent/material-inputs", "links.tsv")))
    ena = {r["run_accession"]: r["secondary_sample_accession"] for r in metadata}
    if (DATA / "registry/ena.tsv").is_file():
        ensure(
            metadata
            == [
                r for r in rows(DATA / "registry/ena.tsv") if r["run_accession"] in ena
            ],
            "different ENA accession",
        )
    samples = {}
    for path in ("genetic/onekp", "genetic/chen", "genetic/nuclear", "kew4/kew4"):
        full = DATA / (path + "_samples.tsv.gz")
        if full.is_file():
            samples.update({r["sample"]: r for r in rows(full)})
    units = {(r["node"], r[k], k) for r in votes for k in ("unit", "anchor")}
    for node, u, role in sorted(units):
        raw = {}
        for s, (record, t) in sorted(d.samples[u].items()):
            sample = inc[record]["sample"]
            item = index[record]
            ensure(item[1:4] == [sample, u, s], "different catalog registration")
            code = item[10].replace(" ", "")
            if sample in samples:
                r = samples[sample]
                original = (
                    r["data_source"].removeprefix("$")
                    if s == "chen"
                    else r["accession"]
                )
                ensure(
                    original == code and r["scientific_name"] == item[4],
                    "different sample source",
                )
            raw[s] = code
            yield {
                "node": node,
                "role": role,
                "unit": u,
                "study": s,
                "tip": t,
                "record": record,
                "sample": sample,
                "name": item[4],
                "accession": code,
                "secondary": ena.get(code, ""),
            }
        z = raw.get("nuclear")
        if role == "anchor":
            ensure(raw["kew4"] == z, "non-literal Kew link")
        if "chen" in raw:
            ensure(z == raw["chen"], "different Chen run")
        if "onekp" in raw and z:
            code = inc[d.samples[u]["onekp"][0]]["sample"].removeprefix("1kp-")
            ensure(
                code == z or ena.get(z) in raw["onekp"].split(","),
                "unexplained OneKP match",
            )


def visibility(d, votes, trees):
    for p in sorted({r["panel"] for r in votes}):
        s = d.panel_map[p][0]
        pool = set(d.registered[s].values())
        lookups = []
        for r in votes:
            if r["panel"] != p:
                continue
            n, u = r["node"], r["unit"]
            l, right, c = map(set, d.arms(n, p))
            e = {d.samples[u][s][1]}
            parts = (
                {"L": l, "R": right, "e": e, "C": c}
                if r["question"] == "I"
                else {"e": e, "A": l | right, "C": c, "D": pool - l - right - c}
            )
            t = d.samples[r["anchor"]][s][1]
            ensure(t in parts[r["role"]] and not t in e, "wrong withdrawal side")
            lookups.append((r, t, parts))
        for i, (gene, raw) in enumerate(numerical(trees, p)):
            tips = set(map(int, re.findall(rb"\d+", raw)))
            for r, t, parts in lookups:
                role = r["role"]
                before = len(parts[role] & tips)
                valid = all(not tips.isdisjoint(v) for v in parts.values())
                after = before - int(t in tips)
                yield {
                    "node": r["node"],
                    "panel": p,
                    "record": r["record"],
                    "position": i,
                    "locus": gene,
                    "role": role,
                    "registered": len(parts[role]),
                    "removed_tip": t,
                    "seen": int(t in tips),
                    "before": before,
                    "after": after,
                    "measured": int(valid),
                    "remaining": int(valid and after > 0),
                }


def recount(d, votes, trees):
    with TemporaryDirectory() as tmp:
        exe = Path(tmp) / "check"
        compile_counter(exe)
        for panel, n in sorted({(r["panel"], r["node"]) for r in votes}):
            selected = [r for r in votes if r["panel"] == panel and r["node"] == n]
            (anchor,) = {r["kew"] for r in selected}
            s = d.panel_map[panel][0]
            for remove in (0, 1):
                trial = copy(d)
                trial.candidates = {n: tuple(r["unit"] for r in selected)}
                trial.registered = {**d.registered, s: d.registered[s].copy()}
                if remove:
                    del trial.registered[s][anchor]

                def inspect(
                    p, node, q, samples, genes, raw, selected=selected, remove=remove
                ):
                    for col, r in enumerate(selected):
                        if r["question"] != q:
                            continue
                        ensure(
                            list(samples.values())[col][0] == r["record"],
                            "counter order",
                        )
                        cells = list(CELL.iter_unpack(raw))[col :: len(samples)]
                        vals = [
                            (i, row[4:]) for i, row in enumerate(cells) if sum(row[4:])
                        ]
                        ensure(
                            len(vals) == int(r["after_n" if remove else "n"]),
                            "changed count",
                        )
                        for j, k in enumerate(
                            ("after", "after0", "after1")
                            if remove
                            else ("vote", "even", "odd")
                        ):
                            part = [seq for i, seq in vals if j == 0 or i % 2 == j - 1]
                            if not part:
                                ensure(r[k] == "missing", "unsupported missing claim")
                                continue
                            f = [Fraction(a["ABC".index(r[k])], sum(a)) for a in part]
                            ensure(
                                len(f) > 1 and (sum(f) - max(f)) * 2 > len(f) - 1,
                                "not robust",
                            )

                submit(exe, trial, trees, panel, inspect)


def main(trees, out):
    d = Design()
    votes = list(rows(source(HOME / "witness", "votes.tsv.gz")))
    units = {
        (r["node"], s, u)
        for r in rows(source(HOME / "witness", "effects.tsv.gz"))
        for u in d.blocks[r["block"]]
        for s in d.samples[u]
    }
    ensure(
        units == {(r["node"], d.panel_map[r["panel"]][0], r["unit"]) for r in votes},
        "omitted sources",
    )
    materials = list(links(d, votes))
    cells = list(
        visibility(d, votes, trees) if trees else rows(source(OUT, "presence.tsv.gz"))
    )
    summary = []
    for r in votes:
        series = [z for z in cells if z["record"] == r["record"]]
        before = sum(int(z["measured"]) for z in series)
        after = sum(int(z["remaining"]) for z in series)
        ensure(
            (before, after) == (int(r["n"]), int(r["after_n"])), "different numerator"
        )
        for j, k in enumerate(("n0", "n1")):
            ensure(
                sum(int(z["measured"]) for z in series if int(z["position"]) % 2 == j)
                == int(r[k]),
                "half count",
            )
        summary.append(
            {
                "node": r["node"],
                "panel": r["panel"],
                "record": r["record"],
                "role": r["role"],
                "registered": series[0]["registered"],
                "before": before,
                "after": after,
                "lost": before - after,
            }
        )
    if trees:
        recount(d, votes, trees)
    ensure(trees or not out, "cannot create an archive without trees")
    print(
        deliver(
            out or OUT,
            {
                "materials.tsv": tsv(materials),
                "summary.tsv": tsv(summary),
                "presence": cells,
            },
            not out,
        )
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--trees", type=Path)
    p.add_argument("--out", type=Path)
    a = p.parse_args()
    main(a.trees, a.out)
