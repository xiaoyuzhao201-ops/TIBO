"""Cross-check all extent conflicts against earlier anchor-only questions."""

import argparse
import csv
import gzip
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from bridge import Index, check, old_tree, prepare, rooted_relations, tab


def index(rows, *fields):
    ans = {}
    for row in rows:
        k = tuple(row[col] for col in fields)
        if len(k) == 1:
            k = k[0]
        check(k not in ans, "duplicate " + str(k))
        ans[k] = row
    return ans


def read(folder, name):
    return tab(folder / (name + ".tsv.gz"))


def kew(root, reg):
    rows = json.loads(gzip.decompress((root / "site/data/kew4.json.gz").read_bytes()))[
        "rows"
    ]
    members = defaultdict(list)
    lookup = {}
    for i in range(len(rows) - 1, -1, -1):
        parent, k, s, *_ = rows[i]
        if s:
            members[i].append(reg.raw["gen.kew4", s])
        else:
            cohort = tuple(sorted(members[i]))
            check(cohort not in lookup, "repeated Kew branch")
            lookup[cohort] = k
        if parent >= 0:
            members[parent].extend(members.pop(i))
    return lookup


def relations(root):
    regs, views, target = prepare(root, False)
    h = target["working"]
    idx = Index(h, set(h.ids))
    histories = {}
    for policy, reg in regs.items():
        name = policy + "_extent"
        t = old_tree(name, views[name], reg)
        _kinds, _, blocked = rooted_relations(t, h, idx)
        histories[policy] = {
            (h.ids[k], g): (t.raw[g], t.proj[g]) for k, v in blocked.items() for g in v
        }
    check(
        histories["previous"] == histories["expanded"], "different raw extent conflicts"
    )
    raw = histories["expanded"]
    kmap = kew(root, regs["expanded"])
    cases = [
        (node, old, kmap.get(a, ""), a, full)
        for (node, old), (full, a) in sorted(raw.items())
    ]
    print(
        "pairs",
        len(cases),
        "targets",
        len({r[0] for r in cases}),
        "rivals",
        len({r[1] for r in cases}),
        "Kew direct",
        sum(bool(r[2]) for r in cases),
        "distinct",
        len({r[2] for r in cases if r[2]}),
    )
    return cases, regs, h


def components(mapping):
    # Connect targets by a shared opposing branch or any reused inner record.
    labels = {k: k for k in mapping}

    def rep(k):
        while labels[k] != k:
            k = labels[k]
        return k

    seen = {}
    for k, items in mapping.items():
        for i in items:
            x = rep(seen.setdefault(i, k))
            y = rep(k)
            labels[max(x, y)] = min(x, y)
    return {k: rep(k) for k in mapping}


def review(root):
    cases, regs, h = relations(root)
    folder = root / "study"
    ids = {h.ids[k]: k for k in h.ids}
    c = index(read(folder / "g23/inputs", "candidates"), "node")
    p = index(read(folder / "g23/results", "decisions"), "node")
    q = index(read(folder / "g24/results", "decisions"), "node")
    r = index(read(folder / "g25/results", "decisions"), "node")
    k24 = index(read(folder / "g24/results", "checks"), "node", "branch")
    prior = index(tab(folder / "audits/g24_reuse.tsv"), "node", "branch")
    key = ["origin", "node", "branch", "test"]
    start = index(read(folder / "g25/inputs", "contexts"), *key)
    end = index(read(folder / "g25/results", "contexts"), *key)
    g23_by_test = index((v for v in start.values() if v["origin"] == "g23"), "test")
    targets = {k for k, *_ in cases}
    check(len(targets) == 27 and len(cases) == 98, "unexpected crossing scope")
    direct = {}
    close = set()
    map_old = defaultdict(set)
    map_material = defaultdict(set)
    previous = {}
    expanded = {}
    originals = {}
    anchors = {}
    details = []
    for k, g, b, m, raw in cases:
        check(b and (k, b) in k24, ("missing direct question", k, g))
        a = set(h.proj[ids[k]])
        rival = set(m)
        check(a & rival and a - rival and rival - a, "crossing")
        map_old[k].add(g)
        map_material[k].update(a | rival)
        originals[g] = raw
        anchors[g] = rival
        previous[g] = {regs["previous"].owner[m] for m in raw}
        expanded[g] = {regs["expanded"].owner[m] for m in raw}
        earlier = k24[k, b]
        reuse = prior[k, b]
        for kind in ("full", "unit", "runs"):
            t = earlier[kind]
            check(t == reuse[kind], "audit ID")
            if not t:
                continue
            signature = "g24", k, b, t
            before = start[signature]
            after = end[signature]
            check(
                after["base"] == earlier["full_verdict"] if kind == "full" else True,
                "base mismatch",
            )
            if kind == "full":
                check(
                    int(before["d"]) == len(regs["expanded"].focal) - len(a | rival),
                    "D does not match",
                )
            old = tuple(filter(None, reuse.get(kind + "_g23", "").split(",")))
            identical = [
                u
                for u in old
                if all(before[f] == g23_by_test[u][f] for f in ("base", "a", "b"))
            ]
            near = {before["a"], before["b"]}
            close.update(near)
            check(signature not in direct, "duplicated case")
            direct[signature] = before
            details.append(
                {
                    "node": k,
                    "extent": g,
                    "kew": b,
                    "scope": kind,
                    "test": t,
                    "context": after["context"],
                    "old_records": len(raw),
                    "old_anchors": len(rival),
                    "previous_units": len(previous[g]),
                    "expanded_units": len(expanded[g]),
                    "same_units": int(previous[g] == expanded[g]),
                    "old_neighbourhood": reuse.get(kind + "_g22", reuse["g10_on_f"]),
                    "g23_base": ",".join(old),
                    "g23_same_near": ",".join(identical),
                    **{s: before[s] for s in ("d", "da", "db", "overlap", "shape")},
                    **{
                        s: after[s]
                        for s in ("base", "main", "common_loci", "first", "second")
                    },
                    **{s + "_query": before[s] for s in ("base", "a", "b")},
                }
            )
    related = [row for row in end.values() if row["node"] in targets]
    by_branch = components(map_old)
    by_inner = components(map_material)
    groups = []
    for k in sorted(targets):
        cases_here = [v for v in details if v["node"] == k]
        check(
            q[k]["working"] == r[k]["working"] == "1"
            and q[k]["strict"] == r[k]["strict"] == "0",
            "tree status",
        )
        groups.append(
            {
                "node": k,
                "target": ids[k],
                "anchors": len(h.proj[ids[k]]),
                "extent_pairs": len(map_old[k]),
                "branch_component": by_branch[k],
                "inner_component": by_inner[k],
                "direct_contexts": len(cases_here),
                "g22_both": c[k]["both"],
                "g23_strict": p[k]["challenged"],
                "g24_reason": q[k]["reason"],
                "g25_contexts": r[k]["contexts"],
                "g25_main": r[k]["main"],
                "g25_halves": r[k]["halves"],
                "g11_pass": r[k]["g11_pass"],
                "g25_working": r[k]["working"],
                "g25_strict": r[k]["strict"],
            }
        )
    selected = {rec[f] for rec in direct.values() for f in ("a", "b", "base")}
    ev = index(
        (r for r in read(folder / "g25/results", "evidence") if r["test"] in selected),
        "test",
        "side",
    )
    contexts = {end[s]["context"] for s in direct}
    control = index(
        (
            r
            for r in read(folder / "g25/results", "controls")
            if r["context"] in contexts
        ),
        "context",
        "side",
        "view",
    )
    measurements = []
    for sig, rec in direct.items():
        outcome = end[sig]
        for side in ["left"] if rec["peer"] == "kew4" else ["left", "right"]:
            row = {
                "context": outcome["context"],
                "test": rec["test"],
                "node": rec["node"],
                "branch": rec["branch"],
                "policy": rec["policy"],
                "side": side,
            }
            for name in ("base", "a", "b", "base_shared", "a_shared", "b_shared"):
                arm = (
                    ev[rec[name], side]
                    if name in ("base", "a", "b")
                    else control[outcome["context"], side, name]
                )
                for field in ("usable", "vote", "min_xz", "half0", "half1"):
                    row[name + "_" + field] = arm[field]
            measurements.append(row)
    full = [v for v in details if v["scope"] == "full"]
    aux = [v for v in details if v["scope"] != "full"]
    summary = {
        "raw_pairs_in_both_versions": len(cases),
        "extent_groups": len(originals),
        "targets": len(groups),
        "only_kew_records": sum(
            len(raw) == len(anchors[g]) for g, raw in originals.items()
        ),
        "previous_no_added_units": sum(
            len(v) == len(anchors[g]) for g, v in previous.items()
        ),
        "expanded_no_added_units": sum(
            len(v) == len(anchors[g]) for g, v in expanded.items()
        ),
        "changed_partition": sum(previous[g] != expanded[g] for g in originals),
        "direct_contexts": len(details),
        "direct_panel_summaries": len(measurements),
        "distinct_near_queries": len(close),
        "all_contexts_of_targets": len(related),
        "all_distinct_contexts": len({v["context"] for v in related}),
        "full_base": Counter(v["base"] for v in full),
        "full_near": Counter(v["main"] for v in full),
        "full_near_common": Counter(v["common_loci"] for v in full),
        "full_near_both_halves": sum(
            v["first"] == v["second"] == "supports" for v in full
        ),
        "full_base_and_near_both_halves": sum(
            v["first"] == v["second"] == v["base"] == "supports" for v in full
        ),
        "full_shape": Counter(v["shape"] for v in full),
        "paired_near": Counter(v["main"] for v in aux),
        "paired_g23_same_near": sum(bool(v["g23_same_near"]) for v in aux),
        "targets_g23_strict": sum(v["g23_strict"] == "1" for v in groups),
        "targets_g24": Counter(v["g24_reason"] for v in groups),
        "targets_g25": Counter(v["g25_main"] for v in groups),
        "components_by_opposing_branch": len(set(by_branch.values())),
        "components_by_inner_record": len(set(by_inner.values())),
    }
    return groups, details, measurements, summary


def main(args):
    groups, details, measurements, summary = review(args.root)
    if args.out:
        args.out.mkdir(parents=True, exist_ok=False)
    where = args.out or args.verify
    for label, table in [
        ("groups", groups),
        ("comparisons", details),
        ("panels", measurements),
    ]:
        file = where / (label + ".tsv")
        if args.out:
            with file.open("x", encoding="ascii", newline="") as dst:
                writer = csv.DictWriter(
                    dst, fieldnames=tuple(table[0]), delimiter="\t", lineterminator="\n"
                )
                writer.writeheader()
                writer.writerows(table)
        else:
            expected = [{k: str(v) for k, v in r.items()} for r in table]
            check(list(tab(file)) == expected, ("different records", label))
    data = (json.dumps(summary, sort_keys=True, indent=2) + "\n").encode("ascii")
    if args.out:
        with (where / "summary.json").open("xb") as dest:
            dest.write(data)
    else:
        check((where / "summary.json").read_bytes() == data, "different summary")
    print(data.decode(), end="")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root", type=Path, default=Path.cwd())
    mode = p.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out", type=Path)
    mode.add_argument("--verify", type=Path)
    main(p.parse_args())
