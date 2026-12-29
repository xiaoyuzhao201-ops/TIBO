"""G73. At G67 positions, pair the four exact same runs in historical O tests."""

import argparse
from hashlib import sha256
from itertools import product
from pathlib import Path

from .benchmark import deliver
from .boundary_input import STUDY, Design
from .early_decisions import source
from .early_kew import map_old, originals, registered
from .eminium_old import masks
from .inner_counts import targets
from .published_panels import numerical
from .quartet_rows import integers, leaves
from .residual_counts import PANELS
from .systematics import ensure, rows, tsv

HOME = STUDY / "g73"
VERSION = "g20261228.73"
CODES = tuple(a + b for a, b in product("ABCU", repeat=2))


def plan():
    d = Design()
    z = {
        int(r["left"]): int(r["right"])
        for r in rows(source(STUDY / "g27/g23/inputs", "matching.tsv.gz"))
        if r["policy"] == "literal_runs" and r["peer"] == "nuclear"
    }
    ensure(
        len(z) == len(set(z.values())) == 7273
        and all(d.registered["nuclear"][d.tips["kew4"][i]] == t for i, t in z.items()),
        "wrong original unit",
    )
    history = registered()
    results, links, coverage = {}, [], []
    goals = targets()
    for v, pool in history.items():
        skip = {
            int(r["left"])
            for r in rows(STUDY / "older_kew/identity/accepted.tsv.gz")
            if r["version"] == v and r["correction_list"] == "1"
        }
        register = {
            run: (z[i], digest)
            for run, (i, digest) in pool.items()
            if i in z and i not in skip
        }
        domain = {t for t, digest in register.values()}
        for run, (t, digest) in sorted(register.items()):
            links.append({"version": v, "run": run, "tip": t, "left": pool[run][0]})
        extras = {
            r["record"]: r
            for r in rows(source(STUDY / "g70/counts", "registration.tsv"))
            if r["version"] == v and r["eligible"] == "1"
        }
        active = []
        for node, b in goals:
            l, r, c = d.arms(node, PANELS[0])
            a, s = (set(l) | set(r)) & domain, set(c) & domain
            outer = domain - a - s
            for u in sorted(d.blocks[b]):
                m, e = d.samples[u]["nuclear"]
                if m in extras:
                    item = extras[m]
                    ensure(
                        e == int(item["tip"]) and e not in domain,
                        "unexpected e identity",
                    )
                    register[item["run"]] = (e, item["leaf_sha256"])
                key = {"version": v, "node": node, "block": b, "record": m, "e": e}
                missing = "".join(
                    k for k, x in zip("eACD", (m in extras, a, s, outer)) if not x
                )
                coverage.append(
                    dict(
                        **key,
                        A=",".join(map(str, sorted(a))),
                        C=",".join(map(str, sorted(s))),
                        D=len(outer),
                        missing=missing,
                    )
                )
                if not missing:
                    ensure(len(s) == 1, "unexpected sister size")
                    if v == "2.1":
                        ensure(a == set(l + r) and s == set(c), "G70 I arms changed")
                    active.append((key, a, s, outer))
        results[v] = (register, active)
    return results, links, coverage


def replay(directory, trees):
    plans, links, coverage = plan()
    files = originals()
    cells = []
    z24 = {p: iter(numerical(trees, p)) for p in PANELS}
    order = [
        r["locus"]
        for r in rows(source(STUDY / "g40/counts", "markers.tsv.gz"))
        if r["panel"] == PANELS[0]
    ]
    for i, gene in enumerate(order):
        if i % 25 == 0:
            print("locus", i, flush=True)
        current = {}
        for p, it in z24.items():
            marker, raw = next(it)
            ensure(gene == marker, "ordinal mismatch")
            z = integers(raw)
            current[p] = (z, leaves(z))
        for v, (mapping, active) in plans.items():
            f = files.get((v, gene))
            seen = set()
            if f:
                blob = (directory / f"{v}-{gene}.tree").read_bytes()
                ensure(sha256(blob).hexdigest() == f["sha256"], "Kew hash mismatch")
                old, _, changed = map_old(blob, mapping)
                ensure(not changed, "renamed legacy leaf")
                seen = leaves(old)
            for key, a, c, d in active:
                e = key["e"]
                ov = (
                    masks(old, a & seen, c & seen, d & seen, e)
                    if e in seen and a & seen and c & seen
                    else {}
                )
                for p, (z, tips) in current.items():
                    common = seen & tips
                    aa, cc, dd = a & common, c & common, d & common
                    kwargs = dict(
                        **key,
                        panel=p,
                        position=i,
                        locus=gene,
                        missing_file=int(f is None),
                        old_e=int(e in seen) if f else "",
                        new_e=int(e in tips),
                        A=len(aa),
                        C=len(cc),
                        D=len(dd),
                    )
                    if ov and e in tips and aa and cc and dd:
                        zv = masks(z, aa, cc, dd, e)
                        vals = [
                            sum((ov[k][x] & zv[k][y]).bit_count() for k in zv)
                            for x, y in product(range(4), repeat=2)
                        ]
                        ensure(sum(vals) == len(aa) * len(cc) * len(dd), "joint volume")
                    else:
                        vals = [""] * 16
                    cells.append(dict(**kwargs, **dict(zip(CODES, vals, strict=True))))
    ensure(all(next(it, None) is None for it in z24.values()), "unused trees")
    return {"links": links, "coverage.tsv": tsv(coverage), "cells": cells}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--originals", type=Path, required=True)
    parser.add_argument("--trees", type=Path, required=True)
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    print(
        deliver(
            args.out or HOME / "counts",
            replay(args.originals, args.trees),
            args.out is None,
        )
    )
