"""Check registration changes and replay the six G22 columns plus the runs-only diagnostic."""

import argparse
import csv
import gzip
import io
import json
import math
import struct
import sys
from collections import Counter
from contextlib import contextmanager
from fractions import Fraction
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

from replay import (
    LEFT,
    MAIN,
    PAIR,
    POLICIES,
    ZIPID,
    Context,
    N,
    binary,
    check,
    digest,
    dump,
    identities,
)

CODES = ("ab", "ac", "bc")
CELL = struct.Struct("<4H4Q")


@contextmanager
def writer(path, columns):
    with path.open("wb") as out:
        target = (
            gzip.GzipFile(filename="", mode="wb", fileobj=out, mtime=0, compresslevel=6)
            if path.suffix == ".gz"
            else out
        )
        with io.TextIOWrapper(target, encoding="ascii", newline="") as file:
            emit = csv.writer(file, delimiter="\t", lineterminator="\n").writerow
            emit(columns)

            def write(row):
                check(len(row) == len(columns), "output row width")
                emit(row)

            yield write


def score(rows):
    # After deleting a largest term, the remaining sum of scaled floors is
    # a lower bound. Its deficit from the exact scaled sum is < n - 1.
    n = len(rows)
    counts = [sum(t[j] for t in rows) for j in range(1, 5)]
    vote = ""
    mins = []
    if n > 1:
        for j, code in enumerate(CODES, 1):
            f = [(t[j] << 48) // t[0] for t in rows]
            margin = sum(f) - max(f) - ((n - 1) << 47)
            accept = margin > 0
            if -(n - 1) < margin <= 0:
                exact = [Fraction(t[j], t[0]) for t in rows]
                accept = 2 * (sum(exact) - max(exact)) > n - 1
            if accept:
                check(not vote, "two robust directions")
                vote = code
            terms = [t[j] / t[0] for t in rows]
            terms.remove(max(terms))
            mins.append(format(math.fsum(terms) / (n - 1), ".15g"))
    else:
        mins = [""] * 3
    return [vote, n, *counts, *mins]


def classify(scope, metrics):
    if not scope.visible:
        return "absent"
    if scope.state != "direct":
        return "changed_sister"
    if not metrics[1]:
        return "unseen"
    return metrics[0] or "undecided"


def region(scope):
    return next((j for j, t in enumerate(scope[:3]) if LEFT in t), 3)


def checked_scope(ctx, p):
    old, new = (ctx.scope[p, v] for v in ("expanded", "scoped"))
    for k, a in old.items():
        b = new[k]
        check(not a.visible or b.visible, ("vanished edge", k))
        if b.visible:
            small = tuple(tuple(t for t in g if t != LEFT) for g in b[:3])
            # Fail closed on non-nested scopes instead of subtracting incomparable arms.
            check(
                a[:3] == small
                and a.up == b.up
                and (not a.visible or a.state == b.state),
                ("not nested", p, k),
            )
            check(a.visible or not all(small), ("new edge without empty old side", k))
    return old, new


def sizes(ctx, p, v, k, edge):
    child = ctx.children[ctx.parent[k]]
    sister = child[1] if child[0] == k else child[0]
    links = ctx.maps[p, v]
    a, b, c = map(len, edge[:3])
    sibling = sum(t in links for t in ctx.desc[sister])
    check(edge.state != "direct" or c == sibling, ("sister", k))
    return [
        edge.state,
        edge.up if edge.visible else "",
        a,
        b,
        sibling,
        c if edge.visible else "",
        len(links) - a - b - c if edge.visible else "",
    ]


def scope_table(ctx, path):
    fields = [
        v + "_" + key
        for v in ("old", "new")
        for key in ("scope", "up", "a", "b", "sister", "c", "internal_d")
    ]
    with writer(
        path, ["policy", "node", "id", "parent", *fields, "added_side"]
    ) as emit:
        for p in POLICIES:
            old, new = checked_scope(ctx, p)
            for k, original in ctx.order.items():
                a, b = old[k], new[k]
                emit(
                    [
                        p,
                        k,
                        original["id"],
                        ctx.parent[k],
                        *sizes(ctx, p, "expanded", k, a),
                        *sizes(ctx, p, "scoped", k, b),
                        "abcd"[region(b)] if b.visible else "",
                    ]
                )


def frames(stream, index):
    stream.seek(index * N * CELL.size)
    buf = stream.read(N * CELL.size)
    check(len(buf) == N * CELL.size, "truncated cell")
    return list(CELL.iter_unpack(buf))


def compare(before, after, side, obs, is_kew):
    old = []
    new = []
    gained = []
    retained = []
    for i, (x, y, (_, visible, base, external)) in enumerate(
        zip(before, after, obs, strict=True)
    ):
        if (
            sum(x[:4]) != base + external
            or x[side] + visible != y[side]
            or (x[:side] + x[side + 1 : 4]) != (y[:side] + y[side + 1 : 4])
        ):
            raise ValueError(("non-nested sizes", i, x, y))
        a = x[0] * x[1] * x[2] * x[3]
        b = y[0] * y[1] * y[2] * y[3]
        if (
            a != sum(x[4:])
            or b != sum(y[4:])
            or x[4] > y[4]
            or x[5] > y[5]
            or x[6] > y[6]
            or x[7] > y[7]
        ):
            raise ValueError(("non-nested quartets", i, x, y))
        if is_kew and y[7]:
            raise ValueError("unresolved Kew")
        if b:
            t = (b, *y[4:])
            new.append(t)
            if a:
                old.append((a, *x[4:]))
                retained.append(t)
            else:
                gained.append(i)
    check(len(old) == len(retained) and len(new) == len(old) + len(gained), "coverage")
    x, y = score(old), score(new)
    shared_vote = score(retained)[0] if gained else y[0]
    return x, y, shared_vote, gained


def decision_table(ctx, p, saved, path):
    cols = MAIN if p == "same_unit" else PAIR
    totals = Counter()
    with writer(
        path, ["node", "id", *cols, *("old_" + c for c in cols), "changed"]
    ) as emit:
        for k, r in ctx.order.items():
            x, y = zip(
                *(saved.get((p, c, k), ("absent", "absent")) for c in cols), strict=True
            )
            if p == "same_unit":
                check(tuple(r[c] for c in cols) == x, ("old candidate states", k, x, r))
            changed = [c for c, a, b in zip(cols, x, y, strict=True) if a != b]
            if changed:
                totals[",".join(changed)] += 1
            emit([k, r["id"], *y, *x, ",".join(changed)])
    return totals


def run(scratch, out):
    meta = json.loads((scratch / "counts.json").read_bytes())
    check(meta["source"] == identities() and meta["archive"] == ZIPID, "input digest")
    for filename, sha in meta["cells"].items():
        check(digest(scratch / filename) == sha, ("binary digest", filename))
    out.mkdir(exist_ok=True, parents=True)
    ctx = Context()
    scope_table(ctx, out / "scope.tsv.gz")
    trace = meta["trace"]
    with writer(
        out / "loci.tsv.gz",
        [
            "profile",
            "locus",
            "added_visible",
            "old_internal",
            "new_internal",
            "external",
        ],
    ) as emit:
        for name, obs in trace.items():
            check([r[0] for r in obs] == [r[0] for r in trace["z24"]], "gene order")
            for locus, seen, base, external in obs:
                emit([name, locus, seen, base, base + seen, external])
    saved = {}
    metrics = ["vote", "usable", "ab", "ac", "bc", "u", "min_ab", "min_ac", "min_bc"]
    fields = [
        "policy",
        "panel",
        "node",
        "id",
        "added_side",
        "old_state",
        "new_state",
        "new_vote_common",
        "new_only",
        "gained_indices",
        *[v + "_" + k for v in ("old", "new") for k in metrics],
    ]
    detail = [
        "policy",
        "panel",
        "node",
        "index",
        "locus",
        "added_visible",
        *[
            v + "_" + k
            for v in ("without", "with")
            for k in ("a", "b", "c", "d", "ab", "ac", "bc", "u")
        ],
    ]
    stats = {}
    with (
        writer(out / "observations.tsv.gz", fields) as all_rows,
        writer(out / "changes.tsv", fields) as differences,
        writer(out / "change_cells.tsv.gz", detail) as emit,
    ):
        for p in POLICIES:
            indices = {k: j for j, k in enumerate(ctx.queries(p, "expanded"))}
            old = ctx.edges(p, "expanded")
            new = ctx.edges(p, "scoped")
            for col in MAIN if p == "same_unit" else PAIR:
                obs = trace[p + "_paired" if col in PAIR else col]
                stats[p + "_" + col] = panel = {
                    "projected_old": len(old),
                    "projected_new": len(new),
                    "visible_loci": sum(r[1] for r in obs),
                    "added_side": Counter(),
                    "directions": Counter(),
                    "loci": Counter(),
                }
                print(p, col, flush=True)
                with (
                    (scratch / binary(p, "expanded", col)).open("rb") as f,
                    (scratch / binary(p, "scoped", col)).open("rb") as g,
                ):
                    for j, (k, b) in enumerate(new.items()):
                        a = ctx.scope[p, "expanded"][k]
                        side = region(b)
                        before = frames(f, indices[k if a.visible else "removed_" + k])
                        after = frames(g, j)
                        x, y, shared_vote, gained = compare(
                            before, after, side, obs, col == "paired_kew4"
                        )
                        left, right = classify(a, x), classify(b, y)
                        if not a.visible:
                            check(
                                x[1] == 0 and len(gained) == y[1],
                                "nonempty deleted arm",
                            )
                        saved[p, col, k] = left, right
                        if p == "same_unit":
                            check(
                                ctx.order[k][col] == left,
                                ("original vote", k, col, left),
                            )
                        panel["added_side"]["abcd"[side]] += 1
                        panel["directions"][left + "->" + right] += 1
                        counts = panel["loci"]
                        counts["old_usable"] += x[1]
                        counts["new_usable"] += y[1]
                        counts[
                            "gained_existing" if a.visible else "gained_restored"
                        ] += len(gained)
                        counts["rows_with_gain"] += int(bool(gained))
                        rec = [
                            p,
                            col,
                            k,
                            ctx.order[k]["id"],
                            "abcd"[side],
                            left,
                            right,
                            shared_vote,
                            len(gained),
                            ",".join(str(i + 1) for i in gained),
                            *(x if a.visible else [""] * len(x)),
                            *y,
                        ]
                        all_rows(rec)
                        if left != right:
                            print(
                                "change", p, col, k, left, right, x[1], y[1], flush=True
                            )
                            differences(rec)
                            for i, ((gene, visible, _, _), u, v) in enumerate(
                                zip(obs, before, after, strict=True), 1
                            ):
                                emit([p, col, k, i, gene, visible, *u, *v])
    changed = {}
    for p, name in zip(POLICIES, ("decisions", "literal_runs"), strict=True):
        changed[p] = decision_table(ctx, p, saved, out / (name + ".tsv.gz"))
    summary = {
        "candidates": len(ctx.order),
        "panels": stats,
        "changed": changed,
        "old_cells": N * sum(s["projected_old"] for s in stats.values()),
        "new_cells": N * sum(s["projected_new"] for s in stats.values()),
    }
    dump(out / "summary.json", summary)
    dump(out / "hashes.json", {k: v for k, v in meta.items() if k != "trace"})
    print(summary["old_cells"], summary["new_cells"], changed)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("scratch", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    run(args.scratch, args.output)
