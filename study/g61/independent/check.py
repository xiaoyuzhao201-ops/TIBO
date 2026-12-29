"""G61. Delete unsupported endpoints of the G44 graph and pass G28 blocks up and down."""

import argparse
import gzip
import json
import sys
from collections import defaultdict
from hashlib import sha256
from itertools import product
from math import prod
from pathlib import Path

HERE = Path(__file__).resolve().parent
STUDY = HERE.parents[1]
sys.path.insert(0, str(STUDY.parent))
from study.g40.constraints.audit import baseline, requests
from study.g40.constraints.history import Universe, check, read
from study.g44.independent.check import components, options

OLD = STUDY / "g44/results"
LOCAL = STUDY / "g43/results"
PANEL = (
    "g40",
    "z24-retained",
    "z24-contracted",
    "z24-raw",
    "onekp-uncontracted",
    "chen-contracted",
)
NODES = ("i10-n00496", "i10-n08258", "i10-n08415")
WINDOWS = ("paired", "balanced", "base_A", "omit")


def table(base, name):
    ordered = base / "manifest.tsv"
    manifest = (
        {r["file"]: r for r in read(ordered)}
        if ordered.is_file()
        else json.loads((base / "manifest.json").read_text())
    )
    (filename,) = [f for f in (name + ".tsv", name + ".tsv.gz") if f in manifest]
    path = base / filename
    raw = path.read_bytes()
    if path.suffix == ".gz":
        raw = gzip.decompress(raw)
    check(sha256(raw).hexdigest() == manifest[filename]["sha256"], ("bad digest", filename))
    return read(path)


def extracted(folder, name):
    result = defaultdict(list)
    for r in table(folder, name):
        result[r["panel"], int(r["mask"]), r["window"]].append(r)
    return result


def term(r, p=""):
    return tuple(r[p + k] for k in ("node", "block", "action"))


def active(r):
    return r["layer"] == "working" and r["scope"] == "split"


def graph(edges):
    links = defaultdict(set)
    for a, b in edges:
        links[a].add(b)
        links[b].add(a)
    families = [list(map(len, options(v, links))) for v in components(links)]
    return dict(
        vertices=len(links),
        components=len(families),
        maximal=prod(len(y) for y in families),
        maximum=prod(y.count(max(y)) for y in families),
        min_removed=len(links) - sum(map(max, families)),
    )


def local_support(out, whole):
    """Recover changes from G44 eligible providers and G43 named block supports."""
    blocks = {(r["node"], r["block"]) for r in table(LOCAL, "blocks")}
    sites = sorted(blocks)
    check(tuple(n for n, b in sites) == NODES, "wrong focus")
    direct = defaultdict(set)
    expected = {}
    for r in table(OLD, "sources"):
        if not active(r) or term(r)[:2] not in blocks:
            continue
        if r["status"] == "direct":
            direct[r["panel"], term(r)].add(r["source_panel"])
        if r["status"] != "no_study_material":
            expected[r["panel"], r["node"], r["record"], r["question"]] = r
    grades = {
        (r["panel"], r["node"], r["record"], r["question"], r["window"]): r
        for r in table(LOCAL, "profiles")
    }
    actual = {}
    for r in table(out, "sources"):
        z = r["panel"], r["node"], r["record"], r["question"]
        original = expected[z]
        w = r["window"]
        check(
            z + (w,) not in actual
            and int(r["bit"]) == NODES.index(z[1])
            and whole.u.unit[z[2]] == r["unit"] == original["unit"]
            and r["source"] == original["source_panel"]
            and r["block"] == original["block"]
            and r["tip"] == original["tip"],
            "wrong eligible provider",
        )
        cols = "n vote n0 half0 n1 half1".split()
        initial = [original[k] for k in cols]
        if r["source"].startswith("z24-"):
            line = grades.get((r["source"], *z[1:], w))
            values = (
                [""] * 6
                if w == "omit"
                else [line[k] for k in "n vote n_even even n_odd odd".split()]
            )
            if w == "native":
                check(initial == values, "G44 source differs")
        else:
            values = initial
        trigger = values[1] in ("B", "C") and values[1] == values[3] == values[5]
        check(
            values == [r[k] for k in cols]
            and int(r["flag"]) == (1 + (r["question"] == "O") if trigger else 0),
            "source verdict",
        )
        actual[(*z, w)] = trigger
    check(
        set(actual) == {(*k, w) for k in expected for w in ("native", *WINDOWS)},
        "incomplete evidence record",
    )
    records = {(r["panel"], r["node"], r["window"]): r for r in table(LOCAL, "blocks")}
    removed = defaultdict(set)
    for p, j, w in product(PANEL, range(3), WINDOWS):
        n, b = sites[j]
        z = p if p.startswith("z24-") else "z24-loci"
        for action, field in (("in", "include"), ("out", "exclude")):
            lit = n, b, action
            providers = direct[p, lit]
            check(
                z in providers
                and set(records[z, n, "native"][field].split(","))
                <= {m for u in whole.u.blocks[b] for m in whole.u.records[u]},
                "unverified native source",
            )
            other = providers - {z}
            available = w != "omit" and bool(records[z, n, w][field])
            if not other and not available:
                removed[p, j, w].add(lit)
    return sites, removed


def state(s, n, b):
    return "in" if b in s.lower[n] else "out" if b not in s.upper[n] else "open"


def bounds(whole, s, n, prefix):
    t = whole.frame.targets[n]
    a, b = s.lower[n], s.upper[n]
    low, lo, _ = whole.members(n, a)
    high, hi, _ = whole.members(n, b)
    ways = 1 + sum(2 ** len(set(group) & (b - a)) - 1 for _, group in t.bands)
    return {
        prefix + k: str(v)
        for k, v in zip(
            ("low", "high", "min_units", "max_units", "ways"),
            (low, high, len(lo), len(hi), ways),
            strict=True,
        )
    }


def recompute(whole, original, edges, current, old):
    fr = whole.frame
    held = {x for pair in edges for x in pair}
    result = fr.solve(current - held)
    check(not result.conflicts, "not compatible after deferral")
    if old is None:
        old = result
    moves = {}
    affected = {}
    plus = minus = free = single = locked = affected_single = 0
    for n, t in fr.targets.items():
        required = result.lower[n]
        possible = result.upper[n]
        plus += len(required - t.low)
        minus += len(t.high - possible)
        free += len(possible - required)
        single += required == possible
        locked += t.ways == 1
        change = (required ^ old.lower[n]) | (possible ^ old.upper[n])
        if change:
            affected_single += required == possible or old.lower[n] == old.upper[n]
            affected[n] = bounds(whole, old, n, "old_") | bounds(whole, result, n, "")
        for b in change:
            moves[n, b] = state(old, n, b), state(result, n, b)
    facts = dict(
        demands=len(current),
        conflicts=len(edges),
        feasible=int(not edges),
        **graph(edges),
        deferred=len(held),
        forced_in=plus,
        forced_out=minus,
        open=free,
        unique=single,
        newly_unique=single - locked,
        variables_changed=len(moves),
        groups_changed=len(affected),
        unique_affected=affected_single,
        direct_all=sum(x[:2] == y[:2] for x, y in edges),
        removed=len(original - current),
        added=len(current - original),
    )
    return facts, moves, affected, result


def verify(folder):
    whole, _ = baseline(Universe(STUDY), "working")
    sites, missing = local_support(folder, whole)
    cases = extracted(folder, "cases")
    observed = {
        k: extracted(folder, k) for k in ("actions", "edges", "variables", "groups", "focus")
    }
    pairs = defaultdict(set)
    for r in table(OLD, "edges"):
        if active(r):
            pairs[r["panel"]].add(tuple(sorted((term(r), term(r, "other_")))))
    chain = {
        (r["panel"], tuple(sorted((term(r), term(r, "other_"))))): r
        for r in table(STUDY / "g41/results", "paths")
        if r["layer"] == "working" and r["policy"] == "split"
    }
    outputs = 0
    for p in PANEL:
        path = STUDY / (
            "g40/scores/blocks.tsv.gz" if p == "g40" else f"g41/scores/{p}.blocks.tsv.gz"
        )
        original = requests(path, "working", whole.frame, {})["split"]
        check(set(whole.frame.solve(original).conflicts) == pairs[p], "wrong graph")
        endpoint = {x for z in pairs[p] for x in z}
        check(
            {(n, b, v) for n, b in sites for v in ("in", "out")} <= endpoint,
            "not originally conflicting",
        )
        base = None
        cached = {}
        representatives = {}
        for m, w in [(0, "native"), *product(range(1, 8), WINDOWS)]:
            key = p, m, w
            (given,) = cases.pop(key)
            edited = {k for i, k in enumerate(sites) if m >> i & 1}
            lose = frozenset(x for j in range(3) if m >> j & 1 for x in missing[p, j, w])
            check(lose <= original, "invented removal")
            expected = {edge for edge in pairs[p] if lose.isdisjoint(edge)}
            if lose not in cached:
                facts, moves, affected, result = recompute(
                    whole, original, expected, original - lose, base
                )
                if base is None:
                    base = result
                cached[lose] = (facts, moves, affected)
                local = {k: state(result, *k) for k in sites}
                cached[lose] += (local,)
            facts, moves, affected, local = cached[lose]
            family = representatives.setdefault(frozenset(moves.items()), f"{m}/{w}")
            actions = observed["actions"].pop(key, [])
            check(
                len(actions) == len(lose)
                and {(term(r), r["change"]) for r in actions} == {(x, "removed") for x in lose},
                "non-deletion",
            )
            links = observed["edges"].pop(key)
            check(
                len(links) == len(pairs[p])
                and {(term(r), term(r, "other_")) for r in links} == pairs[p],
                "not the original edges",
            )
            for r in links:
                e = term(r), term(r, "other_")
                frozen = chain[p, e]
                check(
                    r["change"] == ("same" if e in expected else "lost")
                    and int(r["outside"]) == int(not any(x[:2] in edited for x in e))
                    and all(r[f] == frozen[f] for f in ("kind", "first_path", "second_path")),
                    "not an induced edge",
                )
            incident = observed["focus"].pop(key)
            check(sorted(int(r["bit"]) for r in incident) == list(range(3)), "wrong scope")
            for r in incident:
                k = r["node"], r["block"]
                live = {e for e in expected if any(x[:2] == k for x in e)}
                later = sum(
                    any(
                        "/".join(k) in chain[p, e][a].split(",")
                        for a in ("first_path", "second_path")
                    )
                    for e in expected - live
                )
                bits = sum(1 << i for i, a in enumerate(("in", "out")) if (*k, a) not in lose)
                suspend = sum(
                    1 << i for i, a in enumerate(("in", "out")) if any((*k, a) in e for e in live)
                )
                check(
                    k == sites[int(r["bit"])]
                    and r["status"] == local[k]
                    and int(r["incidents"]) == len(live)
                    and int(r["intermediate"]) == later
                    and int(r["flags"]) == bits
                    and int(r["deferred"]) == suspend
                    and int(r["direct"]) == int(bits == 3),
                    "wrong incident",
                )
            facts = facts | dict(
                conflicts_lost=len(pairs[p] - expected),
                conflicts_added=0,
                outside=sum(all(x[:2] not in edited for x in e) for e in expected),
                direct=sum(not any(x[:2] == k for x in lose) for k in sites),
                deferred_class=family,
            )
            check(all(str(z) == given[k] for k, z in facts.items()), ("case mismatch", key))
            variables = observed["variables"].pop(key, [])
            check(
                len(variables) == len(moves)
                and {(r["node"], r["block"]): (r["before"], r["after"]) for r in variables}
                == moves,
                "wrong forced variables",
            )
            groups = observed["groups"].pop(key, [])
            check(
                len(groups) == len(affected)
                and {r["node"] for r in groups} == affected.keys()
                and all(all(r[k] == z for k, z in affected[r["node"]].items()) for r in groups),
                "wrong conditional limits",
            )
            outputs += 1
        print(
            p,
            "distinct edits",
            len(cached),
            "conditional families",
            len(representatives),
            flush=True,
        )
    check(
        outputs == 174 and not cases and not any(observed.values()),
        "incomplete intervention ledger",
    )
    print("All masks and windows matched", outputs)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--results", type=Path, default=HERE.parent / "results")
    verify(cli.parse_args().results)
