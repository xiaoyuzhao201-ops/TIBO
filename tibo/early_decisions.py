"""G37 conservative screen of G35 branches. Keep rival positions and the two old releases separate."""

import argparse
import gzip
import json
from collections import Counter, defaultdict
from hashlib import sha256
from itertools import product
from pathlib import Path

from .benchmark import deliver
from .early_profiles import BANDS, G33, HOME, LAYERS, PROFILES, VERSION, load_scope
from .early_results import opposed
from .grass_result import GROUPS, PRIMARY, REVERSE, ROLES
from .grass_source import OUTPUT as G35
from .registry import verify_files
from .systematics import check_file, dump, ensure, rows, tsv
from .systematics.tree import Index

RESULTS = HOME / "results"
BASE = G33 / "results"
INDEPENDENT = HOME / "independent"
GRADED = ("working", "strict", "whole_working", "whole_strict")


def source(folder, key):
    file = folder / key
    label = json.loads((folder / "manifest.json").read_bytes())[key]
    body = file.read_bytes()
    if file.suffix == ".gz":
        body = gzip.decompress(body)
    ensure(
        label["bytes"] == len(body) and label["sha256"] == sha256(body).hexdigest(), "unexpected " + key
    )
    return file


def baseline():
    old = {r["node"]: r for r in rows(source(BASE, "decisions.tsv.gz"))}
    previous = list(rows(source(G35, "decisions.tsv.gz")))
    ensure(
        len(old) == len(previous) == 11764 and old.keys() == {r["node"] for r in previous},
        "wrong G35 frame",
    )
    for r in previous:
        original = old[r["node"]]
        ensure(
            r["id"] == original["id"]
            and r["prior"] == original["MN"]
            and r["strict_before"] == original["MN_strict"]
            and r["working_before"] == original["MN_working"]
            and r["disputed"] == original["disputed"],
            "misaligned G33 decision",
        )
        for layer in ("working", "strict"):
            ensure(
                r[layer] <= r[layer + "_before"]
                and int(r["whole_" + layer])
                == int(r[layer] == "1" and original["g28_" + layer] == "one"),
                "incompatible G35 projection",
            )
    return previous, old


def flags(a, b):
    """Never combine a direction across different releases, questions or roles."""
    x, y = a["vote"], b["vote"]
    both = x == y and x in REVERSE
    either = x in REVERSE or y in REVERSE
    halves = all(
        r["vote"] in ("xz", *REVERSE) and r["half0"] == r["half1"] == r["vote"] for r in (a, b)
    )
    return {
        "counter": int(both),
        "either": int(either),
        "one": int((x in REVERSE) != (y in REVERSE)),
        "opposite": int(opposed(x, y)),
        "stable_halves": int(halves),
        "support": int(x == y == "xz"),
    }


def compare(tests, cases):
    verify_files(PROFILES, ("summary.json", "scores.tsv.gz", "totals.tsv"))
    panels = {(r["panel"], r["test"]): r for r in rows(PROFILES / "scores.tsv.gz")}
    ensure(len(panels) == len(LAYERS) * len(tests), "incomplete panels")
    roles = defaultdict(set)
    for r in cases:
        for role in ROLES:
            if r[role]:
                roles[r[role]].add(role)
    checks = {}
    for band, test in product(BANDS, tests):
        v = band[0]
        n = panels["n" + v, test]
        m = panels["m" + band + "_" + v, test]
        k3, k4 = [panels["m" + band + "_" + late, test] for late in ("3", "4")]
        ensure(
            m["usable"] == k3["usable"] == k4["usable"] and int(n["usable"]) >= int(m["usable"]),
            "wrong shared loci",
        )
        checks[v, test] = dict(
            early=v,
            test=test,
            roles=",".join(c for c in ROLES if c in roles[test]),
            primary=int(bool(roles[test].intersection(PRIMARY))),
            n_native=int(n["usable"]),
            n_shared=int(m["usable"]),
            native=n["vote"],
            shared=m["vote"],
            native0=n["half0"],
            native1=n["half1"],
            shared0=m["half0"],
            shared1=m["half1"],
            k3=k3["vote"],
            k4=k4["vote"],
            **flags(n, m),
        )
    return checks


def disposition(pairs):
    if not pairs:
        return "not_challenged"
    if any(r["counter"] for r in pairs):
        return "counter"
    if any(r["opposite"] for r in pairs):
        return "opposite"
    if any(r["either"] for r in pairs):
        return "one_scope"
    if not any(r["n_native"] for r in pairs):
        return "uncovered"
    if not any(r["n_shared"] for r in pairs):
        return "native_only"
    if not all(r["n_shared"] for r in pairs):
        return "partial"
    return "supports" if all(r["support"] for r in pairs) else "insufficient"


def coverage(pairs):
    return {
        "state": disposition(pairs),
        "questions": len(pairs),
        "native": sum(bool(r["n_native"]) for r in pairs),
        "shared": sum(bool(r["n_shared"]) for r in pairs),
        "support": sum(r["support"] for r in pairs),
        "double": sum(r["counter"] for r in pairs),
        "stable_counter": sum(r["counter"] * r["stable_halves"] for r in pairs),
        "one": sum(r["one"] for r in pairs),
        "opposite": sum(r["opposite"] for r in pairs),
        "either": sum(r["either"] for r in pairs),
    }


def decide(previous, old, cases, checks):
    detail = []
    summary = []
    distinct = defaultdict(set)
    opponents = defaultdict(set)
    for r in cases:
        node = r["node"]
        opponents[node].add(r["b_sha256"])
        for role in ROLES:
            test = r[role]
            if not test:
                continue
            for band in BANDS:
                v = band[0]
                info = checks[v, test]
                primary = role in PRIMARY
                detail.append(
                    dict(
                        node=node,
                        published=r["published"],
                        b_sha256=r["b_sha256"],
                        role=role,
                        **{**info, "primary": int(primary)},
                    )
                )
                if primary:
                    distinct[node].add((v, test))
    scores = []
    for s in previous:
        node = s["node"]
        oldrow = old[node]
        keys = sorted(distinct[node])
        ensure(
            (oldrow["status"] == "crossing") == bool(keys)
            and len(opponents[node]) == int(oldrow["opponents"]),
            "missing rival positions",
        )
        values = [checks[k] for k in keys]
        bands = {}
        for v in ("1", "2"):
            band = coverage([r for r in values if r["early"] == v])
            if keys:
                scores.append(dict(node=node, early=v, **band))
            bands["state" + v] = band["state"]
        stat = coverage(values)
        d = dict(
            node=node,
            id=s["id"],
            full=oldrow["full"],
            projected=oldrow["projected"],
            earlier_dispute=s["disputed"],
            k3_status=oldrow["status"],
            g33=s["prior"],
            g35=s["state"],
            opposite_groups=len(opponents[node]),
            **bands,
            **stat,
        )
        for layer in GRADED:
            present = int(s[layer])
            d["before_" + layer] = present
            d[layer] = present * int(not stat["double"])
            d["any_" + layer] = present * int(not stat["either"])
            ensure(d["any_" + layer] <= d[layer] <= present, "reintroduced previous collapse")
        for flag in ("", "any_"):
            ensure(d[flag + "strict"] <= d[flag + "working"], "strict promotion")
        summary.append(d)
    return summary, scores, detail


def contract(layer, records):
    """Locate exact previous groups, then verify parent chains and descendant intervals."""
    source_tree = Index(rows(source(BASE, layer + ".tsv.gz")))
    newick = source(BASE, layer + ".nwk").read_text()
    ensure(source_tree.newick() == newick, "source topology and Newick disagree")
    whole = layer.startswith("whole_")
    target = "target" if whole else "id"
    tips = 22005 if whole else 20475
    previous = {r["node"]: r for r in records if r["before_" + layer]}
    keep = {source_tree.root, *source_tree.leaf.values()}
    removed = []
    for key in source_tree.pre:
        if key in keep:
            continue
        row = source_tree.records[key]
        d = previous.pop(row["source"])
        ensure(row[target] == d["id"], "mismatched G28 target")
        if d[layer]:
            keep.add(key)
        else:
            removed.append(row["source"])
    ensure(not previous, "incomplete G35 layer")
    tree = Index(source_tree.contraction(keep))
    ensure(
        tree.root == source_tree.root
        and tree.tips == source_tree.tips
        and len(tree.leaf) == tips
        and tree.leaf == source_tree.leaf
        and len(tree.pre) == len(keep)
        and tree.newick() == source_tree.newick(keep=keep),
        "membership or encoding changed",
    )
    moves = []
    for k in tree.pre:
        ensure(tree.bounds[k] == source_tree.bounds[k], "changed descendants")
        p = source_tree.parent[k]
        while p and p not in keep:
            p = source_tree.parent[p]
        ensure(tree.parent[k] == p, "retained parent skipped")
        if p != source_tree.parent[k]:
            moves.append(
                {
                    "layer": layer,
                    "id": k,
                    "sample": tree.records[k]["sample"],
                    "before": source_tree.parent[k],
                    "parent": p,
                    "descendants": tree.n(k),
                }
            )
    stats = {
        "terminals": len(tree.leaf),
        "root": tree.root,
        "nonroot": len(tree.pre) - len(tree.leaf) - 1,
        "removed": removed,
        "parent_changes": len(moves),
        "root_degree": len(tree.children[tree.root]),
        "max_degree": max(map(len, tree.children.values())),
        "identical": not removed,
    }
    tables = {layer: [tree.records[k] for k in tree.pre], layer + ".nwk": tree.newick()}
    if not removed:
        ensure(
            tsv(tables[layer]).encode() == gzip.decompress((BASE / (layer + ".tsv.gz")).read_bytes())
            and tree.newick() == newick,
            "unchanged tree altered",
        )
    return tables, stats, moves


def verify_independent(decisions, detail):
    """Cross-check all classifications, conditions, integer panels and full / half votes."""

    def equal(table, subset):
        data = list(rows(INDEPENDENT / table))
        ensure(len(data) == len(subset), "wrong independent length " + table)
        compare = lambda values: Counter(tuple(str(r[k]) for k in data[0]) for r in values)
        ensure(compare(data) == compare(subset), "independent mismatch " + table)

    equal("conditions.tsv.gz", detail)
    equal("counts.tsv", list(rows(PROFILES / "totals.tsv")))
    equal(
        "decisions.tsv.gz",
        [
            {
                "node": r["node"],
                "id": r["id"],
                "prior": r["g33"],
                "state": r["g35"],
                "disputed": r["earlier_dispute"],
                "g33_status": r["k3_status"],
                "working": r["before_working"],
                "strict": r["before_strict"],
                "compared": r["questions"],
                "double": r["double"],
                "either": r["either"],
                "main_working": r["working"],
                "main_strict": r["strict"],
                "any_working": r["any_working"],
                "any_strict": r["any_strict"],
            }
            for r in decisions
        ],
    )
    votes = {}
    for r in rows(PROFILES / "scores.tsv.gz"):
        for part, n, v in [("all", "usable", "vote"), ("even", "n0", "half0"), ("odd", "n1", "half1")]:
            votes[r["panel"], r["test"], part] = (r[n], r[v])
    for r in rows(INDEPENDENT / "scores.tsv.gz"):
        ensure(
            votes.pop((r["panel"], r["test"], r["part"])) == (r["measured"], r["vote"]),
            "different full or half call",
        )
    ensure(not votes, "incomplete independent scores")


def count_by_test(comparisons, v):
    a = [r for r in comparisons if r["early"] == v and r["primary"]]
    return dict(
        questions=len(a),
        native=sum(r["n_native"] > 0 for r in a),
        shared=sum(r["n_shared"] > 0 for r in a),
        **{c: sum(r[c] for r in a) for c in ("counter", "one", "opposite", "support", "stable_halves")},
        stable_counter=sum(r["stable_halves"] * r["counter"] for r in a),
        same_counter_votes=dict(Counter(r["native"] for r in a if r["counter"])),
    )


def run(folder=RESULTS, verify=True):
    tests, cases = load_scope()
    prev, old = baseline()
    checks = compare(tests, cases)
    decisions, scopes, detail = decide(prev, old, cases, checks)
    verify_independent(decisions, detail)
    challenges = [r for r in decisions if r["opposite_groups"]]
    retained = [
        r
        for r in decisions
        if r["before_strict"] and (r["earlier_dispute"] == "1" or r["k3_status"] == "crossing")
    ]
    ensure(
        {r["node"] for r in retained} == {r["node"] for r in rows(source(BASE, "retained.tsv"))},
        "lost old disagreements",
    )
    changes = [r for r in decisions if r["before_working"] and not r["any_working"]]
    focus = {r["node"] for r in changes}
    tables = dict(
        decisions=decisions,
        conditions=detail,
        scopes=scopes,
        comparison=list(checks.values()),
        **{
            "retained.tsv": tsv(retained),
            "changes.tsv": tsv(changes),
            "changed_cases.tsv": tsv([r for r in detail if r["node"] in focus]),
        },
    )
    summary = {
        "version": VERSION,
        "previous": check_file(G35 / "manifest.json"),
        "profiles": check_file(PROFILES / "manifest.json"),
        "questions": {v: count_by_test(checks.values(), v) for v in ("1", "2")},
        "nodes": len(decisions),
        "challenges": len(challenges),
        "states": dict(Counter(r["state"] for r in decisions)),
        "by_release": {v: dict(Counter(r["state" + v] for r in challenges)) for v in ("1", "2")},
        "old_disputes": {
            "previous": len(retained),
            "kept": sum(r["strict"] for r in retained),
            "prior": sum(int(r["earlier_dispute"]) for r in retained),
            "k3_states": dict(Counter(r["state"] for r in retained if r["k3_status"] == "crossing")),
        },
        "counter": {
            "total": sum(bool(r["double"]) for r in challenges),
            "already_out": sum(bool(r["double"]) and not r["before_working"] for r in challenges),
            "new": [r["node"] for r in changes if not r["working"]],
        },
        "sensitivity": {k: sum(r["any_" + k] for r in decisions) for k in GROUPS},
        "trees": {},
    }
    edges = []
    for layer in GROUPS:
        products, stats, moves = contract(layer, decisions)
        ensure(stats["nonroot"] == sum(r[layer] for r in decisions), "count mismatch")
        tables.update(products)
        summary["trees"][layer] = stats
        edges.extend(moves)
    tables["parents.tsv"] = tsv(edges)
    tables["summary.json"] = dump(summary)
    deliver(folder, tables, verify)
    return summary


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, help="generate in a new folder")
    args = p.parse_args()
    print(dump(run(args.out or RESULTS, args.out is None)))
