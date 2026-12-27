"""Compare full raw membership across three partitions. Python 3.10+, offline."""

import argparse
import csv
import gzip
import io
import json
from collections import Counter, defaultdict
from hashlib import sha256
from pathlib import Path

HERE = Path(__file__).resolve().parent
REG = Path("study/registry/inputs")
VOUCHER = Path("study/voucher2")
LAYERS = ("working", "strict")
POLICIES = ("previous", "expanded", "scoped")
BOTH = frozenset(("tbm009489", "tbm019281"))
UNIT = "tbu34d4d46f76cace77e2b7"
csv.field_size_limit(1_000_000)


def require(value, label):
    if not value:
        raise ValueError(label)


def load(path):
    with (gzip.open if path.suffix == ".gz" else open)(
        path, "rt", encoding="ascii", newline=""
    ) as f:
        yield from csv.DictReader(f, delimiter="\t")


def read_json(path):
    return json.loads(path.read_text(encoding="utf8"))


def signature(ids):
    return sha256("\0".join(sorted(ids)).encode("ascii")).hexdigest()


def name(prefix, ids):
    return prefix + signature(ids)[:20]


def unique_map(rows, key):
    result = {}
    for r in rows:
        target = r[key]
        require(target not in result, "duplicate " + target)
        result[target] = r
    return result


def add_unit(table, key, members):
    require(
        table.setdefault(key, members) == members,
        "one ID with different members " + key,
    )


def registry():
    for filename, meta in read_json(REG / "manifest.json").items():
        raw = (REG / filename).read_bytes()
        if filename.endswith(".gz"):
            raw = gzip.decompress(raw)
        require(
            len(raw) == meta["bytes"] and sha256(raw).hexdigest() == meta["sha256"],
            filename,
        )
    src = unique_map(load(REG / "records.tsv.gz"), "record")
    inc = unique_map(load(VOUCHER / "incidence.tsv.gz"), "record")
    require(src.keys() == inc.keys() and len(src) == 30770, "record IDs")
    tips = defaultdict(set)
    for i, r in src.items():
        other = inc[i]
        require(
            r["study"] == other["study"] and r["sample"] == other["sample"],
            "study sample " + i,
        )
        require(i == f"tbm{int(i[3:]):06d}", "record format")
        tips[r["study"]].add(r["sample"])
    require(
        {k: len(v) for k, v in tips.items()}
        == {"kew4": 20475, "nuclear": 9512, "onekp": 692, "chen": 91},
        "study check",
    )
    require(
        {i for i, r in inc.items() if r["literal"] == "run:SRR11109040"} == BOTH,
        "literal pair",
    )
    require(
        all(inc[i]["expanded"] == "biosample:SAMN13895404" for i in BOTH), "source pair"
    )
    changes = {
        r["record"]: r for r in load(VOUCHER / "changes.tsv") if r["rule"] == "joint"
    }
    require(
        {i for i, r in changes.items() if r["unit_before"] != r["unit_after"]} == BOTH,
        "change set",
    )
    tables = {p: {} for p in POLICIES}
    checked = {}
    profiles = {}
    assignments = {p: {} for p in POLICIES}
    for p, expected in zip(POLICIES, (22729, 22006, 22005), strict=True):
        grouped = defaultdict(set)
        for i, r in src.items():
            if p == "scoped":
                key = UNIT if i in BOTH else r["expanded"]
                if i in changes:
                    delta = changes[i]
                    require(
                        (r["expanded"], key, r["sample"])
                        == (delta["unit_before"], delta["unit_after"], delta["sample"]),
                        "changed unit",
                    )
            else:
                key = r[p]
            assignments[p][i] = key
            grouped[key].add(i)
        require(len(grouped) == expected, p)
        for u, batch in grouped.items():
            require(
                u == name("tbu", batch)
                and len({src[i]["study"] for i in batch}) == len(batch),
                "unit " + u,
            )
            members = frozenset(batch)
            add_unit(checked, u, members)
            tables[p][u] = members
        profiles[p] = {
            "units": len(grouped),
            "units_sha": signature(grouped),
            "sizes": dict(sorted(Counter(map(len, grouped.values())).items())),
        }
    adj = defaultdict(set)
    for i in src:
        for p in POLICIES[:2]:
            adj[i].update(tables[p][assignments[p][i]])
    remaining = set(src)
    joined = set()
    while remaining:
        group = set()
        queue = [remaining.pop()]
        while queue:
            cur = queue.pop()
            if cur in group:
                continue
            group.add(cur)
            queue.extend(adj[cur] - group)
        remaining -= group
        joined.add(frozenset(group))
    require(joined == set(tables["scoped"].values()), "not a common coarsening")
    changes = []
    for left, right in (
        ("previous", "expanded"),
        ("expanded", "scoped"),
        ("previous", "scoped"),
    ):
        u, v = tables[left], tables[right]
        changes.append(
            {
                "source": left,
                "target": right,
                "retained": len(u.keys() & v.keys()),
                "lost": Counter(len(u[k]) for k in u.keys() - v.keys()),
                "gained": Counter(len(v[k]) for k in v.keys() - u.keys()),
                "changed_records": sum(
                    assignments[left][k] != assignments[right][k] for k in src
                ),
            }
        )
    overview = {
        "records": len(src),
        "records_sha": signature(src),
        "registrations": profiles,
        "changes": changes,
    }
    return (
        tables,
        assignments,
        frozenset(i for i, r in src.items() if r["study"] == "kew4"),
        overview,
    )


def historic(authority):
    groups = {}
    views = defaultdict(set)
    pool = {int(i[3:]): i for i in authority}
    for r in load(REG / "clades.tsv.gz"):
        g = r["id"]
        ids = [pool[int(i)] for i in r["records"].split(",")]
        require(
            g not in groups and sorted(set(ids)) == ids and g == name("tbg", ids),
            "invalid G20/21 group " + g,
        )
        groups[g] = frozenset(ids)
        for v in r["views"].split(","):
            require(g not in views[v], "duplicate historical group")
            views[v].add(g)
    require(len(groups) == 8843 and len(views) == 18, "historical input")
    return groups, views


def anchor_trees(kew):
    result = {}
    seen = {}
    for layer, n in zip(LAYERS, (11782, 2794), strict=True):
        rows = unique_map(load(Path("study/g25/results") / (layer + ".tsv.gz")), "id")
        kids = defaultdict(list)
        used = set()
        for key, r in rows.items():
            require(not r["parent"] or r["parent"] in used, "anchor tree order")
            kids[r["parent"]].append(key)
            used.add(key)
        members = {}
        targets = {}
        (root,) = kids[""]
        for k in reversed(rows):
            if rows[k]["sample"]:
                require(
                    k == rows[k]["sample"] and k in kew and not kids[k],
                    "invalid anchor terminal",
                )
                members[k] = frozenset((k,))
                continue
            child = kids[k]
            require(len(child) > 1, "unary anchor")
            batch = frozenset().union(*(members[x] for x in child))
            require(
                len(batch) == sum(len(members[x]) for x in child),
                "overlapping children",
            )
            require(name("tbc", batch) == k, "G25 target " + k)
            add_unit(seen, k, batch)
            members[k] = batch
            if k != root:
                targets[batch] = k
        require(members[root] == kew and len(targets) == n, "G25 target coverage")
        result[layer] = (
            targets,
            [(k, kids[k]) for k in reversed(rows) if kids[k] and k != root],
        )
    return result


class Hierarchy:
    """Rebuild the parent relation from full record sets, imposing no prior leaf order."""

    def __init__(self, groups, ids, root, units, assignment):
        self.root = root
        self.parent = {}
        self.children = defaultdict(list)
        last = dict.fromkeys(assignment, root)
        for node in sorted(ids, key=lambda n: (-len(groups[n]), n)):
            records = groups[node]
            parent = last[next(iter(records))]
            require(len(records) < len(groups[parent]), "non-proper group " + node)
            for i in records:
                require(last[i] == parent, "non-laminar " + node)
                last[i] = node
            self.parent[node] = parent
            self.children[parent].append(node)
        for unit, records in units.items():
            owner = {last[i] for i in records}
            require(len(owner) == 1, "cut source unit " + unit)
            p = owner.pop()
            self.parent[unit] = p
            self.children[p].append(unit)
        require(
            len(self.children) == len(ids) + 1
            and all(len(s) > 1 for s in self.children.values()),
            "unary branch",
        )
        self.depth = {root: 0}
        for k, p in self.parent.items():
            self.depth[k] = 1 + self.depth[p]
        self.members = groups
        self.units = units

    def raw(self, k):
        if k in self.units:
            return self.units[k]
        return self.members[k]

    def ancestor(self, a, b):
        while a != b:
            if self.depth[a] >= self.depth[b]:
                a = self.parent[a]
            else:
                b = self.parent[b]
        return a


def consensus(groups, ids, root, kew, units, assignment, aim):
    targets, postorder = aim
    selected = {}
    displayed = set()
    for k in ids:
        anchors = groups[k] & kew
        target = targets.get(anchors, "")
        if target or len(anchors) < 2 or anchors == kew:
            selected[k] = ("old", target)
            if target:
                displayed.add(target)
    kept = set(selected)
    partial = Hierarchy(groups, kept, root, units, assignment)
    empty = defaultdict(set)
    for parent, kids in partial.children.items():
        for child in kids:
            if kew.isdisjoint(partial.raw(child)):
                empty[parent].add(child)
    relatives = {i: assignment[i] for i in kew}
    anchors_by_id = {k: s for s, k in targets.items()}
    for target, children in postorder:
        # Project G25 child LCAs upwards. All the children of this LCA are retained.
        upper = relatives[children[0]]
        for c in children[1:]:
            upper = partial.ancestor(upper, relatives[c])
            if upper == root:
                break
        relatives[target] = upper
        if target in displayed or empty[upper]:
            continue
        # Nontrivial, not already shown. Every immediate child of the LCA has an anchor.
        target_anchors = anchors_by_id[target]
        blocks = []
        for child in partial.children[upper]:
            subset = partial.raw(child)
            if not target_anchors.isdisjoint(subset):
                require((subset & kew) <= target_anchors, "crossing on retained group")
                blocks.append(subset)
        members = frozenset().union(*blocks)
        require(
            len(blocks) > 1
            and members & kew == target_anchors
            and members < groups[upper],
            "invalid expression",
        )
        new = name("tbg", members)
        require(new not in selected and new not in ids, "duplicate unique")
        add_unit(groups, new, members)
        selected[new] = ("unique", target)
    final = Hierarchy(groups, set(selected), root, units, assignment)
    return selected, final


SEQUENCE = (
    "extent",
    "strict",
    "conditional",
    "compatible",
    "bundled",
    "guarded",
    "combined",
    "joint",
)
VIEW_ORDER = tuple(
    f"{version}_{label}" for version in POLICIES[:2] for label in SEQUENCE
) + ("expanded_stable", "expanded_tested")
CONSENSUS = "484fc26fe0ba1923a1a8cc4166b4ae1a3900ad255319e8caf6cca47523f7aeae"


def check_model(
    groups, ids, layer, view, root, kew, units, assignment, aim, encoder, baseline
):
    selected, tree = consensus(groups, ids, root, kew, units, assignment, aim)
    unit_sizes = dict.fromkeys(units, 1)
    for kid in reversed(tree.parent):
        p = tree.parent[kid]
        unit_sizes[p] = unit_sizes.get(p, 0) + unit_sizes[kid]
    require(unit_sizes[root] == len(units), "root unit count")
    for g in sorted(selected):
        source, target = selected[g]
        encoder.writerow(
            (
                view,
                layer,
                g,
                tree.parent[g],
                source,
                target,
                len(groups[g]),
                unit_sizes[g],
            )
        )
    if baseline:
        b = baseline["views"][view][layer]["2"]
        require(
            signature(selected) == b["joint_hash"]
            and len(selected) == b["full_branches"],
            "model signature",
        )
        require(sum(s == "old" for s, t in selected.values()) == b["kept"], "retention")
        require(
            sum(s == "unique" for s, t in selected.values()) == b["no_display_unique"],
            "new groups",
        )
        require(
            len({t for s, t in selected.values() if t}) == b["projected_groups"],
            "anchor projection",
        )
    return selected


def models(raw=None, cons=None):
    units, maps, kew, info = registry()
    authority = frozenset(maps["previous"])
    groups, views = historic(authority)
    root = name("tbg", authority)
    require(root not in groups and set(VIEW_ORDER) == views.keys(), "scope")
    groups[root] = authority
    aims = anchor_trees(kew)
    reference = read_json(raw) if raw else None
    if raw:
        require(reference["views"].keys() == views.keys(), "G26 models")
    out = io.StringIO()
    encoder = csv.writer(out, delimiter="\t", lineterminator="\n")
    encoder.writerow(
        ["view", "layer", "id", "parent", "source", "target", "occurrences", "units"]
    )
    trees = {}
    for v in VIEW_ORDER:
        old = views[v]
        policy = v.split("_", 1)[0]
        Hierarchy(groups, old, root, units[policy], maps[policy])
        trees[v, "history"] = {g: ("history", "") for g in old}
        for l in LAYERS:
            trees[v, l] = check_model(
                groups,
                old,
                l,
                v,
                root,
                kew,
                units[policy],
                maps[policy],
                aims[l],
                encoder,
                reference,
            )
    del groups[root]
    data = out.getvalue().encode("ascii")
    info["consensus"] = {
        "sha256": sha256(data).hexdigest(),
        "rows": data.count(b"\n") - 1,
    }
    require(info["consensus"]["sha256"] == CONSENSUS, "unexpected G26 table")
    if raw:
        require(
            info["consensus"] == reference["tables"]["consensus"],
            "G26 consensus summary",
        )
    if cons:
        with gzip.open(cons, "rb") as f:
            require(f.read() == data, "G26 consensus rows")
    return groups, units, maps, kew, trees, info, reference


def csv_ids(members):
    return ",".join(sorted(members))


def examined(g, records, units, maps, splits):
    counts = {}
    severed = {}
    fingerprints = {}
    statuses = []
    for p in POLICIES:
        touched = {maps[p][i] for i in records}
        whole = {u for u in touched if units[p][u] <= records}
        partial = touched - whole
        severed[p] = len(partial)
        statuses.append("0" if partial else "1")
        counts[p] = len(whole) if not partial else ""
        fingerprints[p] = signature(whole) if not partial else ""
        if not partial:
            require(
                frozenset().union(*(units[p][u] for u in whole)) == records,
                "reconstruction",
            )
        for u in sorted(partial):
            batch = units[p][u]
            splits.append((g, p, u, csv_ids(batch & records), csv_ids(batch - records)))
    require((statuses[2] == "1") == ("0" not in statuses[:2]), "coarsening test")
    require(
        severed["scoped"] == severed["expanded"] + (len(records & BOTH) == 1),
        "unit delta",
    )
    if not severed["scoped"]:
        require(
            counts["expanded"] - counts["scoped"] == int(BOTH <= records), "unit count"
        )
    return "".join(statuses), counts, severed, fingerprints


def check_between(trees, statuses, reference):
    for m in SEQUENCE:
        for layer in LAYERS:
            for p, q in (POLICIES[:2], POLICIES[1::-1]):
                origin = trees[f"{p}_{m}", layer]
                target = trees[f"{q}_{m}", layer]
                counts = Counter()
                for g in origin:
                    _, n, cut, _ = statuses[g]
                    state = (
                        "same"
                        if g in target
                        else "split"
                        if cut[q]
                        else "one_unit"
                        if n[q] == 1
                        else "representable"
                    )
                    counts[state] += 1
                b = reference["between"][m + "_" + layer][p]["counts"]
                require(dict(counts) == b, "between " + m + " " + layer + " " + p)


def audit(raw=None, cons=None):
    groups, units, maps, kew, trees, info, reference = models(raw, cons)
    tables = defaultdict(list)
    occurrences = defaultdict(lambda: defaultdict(list))
    for (view, l), rows in trees.items():
        for k, (s, t) in rows.items():
            category = l if l == "history" else l + "_" + s
            occurrences[k][category].append(view)
    require(groups.keys() == occurrences.keys(), "missing branch")
    statuses = {}
    anchors = unique_map(load(Path("study/g25/results/working.tsv.gz")), "id")
    for v in VIEW_ORDER:
        require(
            trees[v, "strict"].keys() <= trees[v, "working"].keys(), "layers in " + v
        )
    for g in sorted(groups):
        r = groups[g]
        stats = examined(g, r, units, maps, tables["splits"])
        statuses[g] = stats
        pattern, counts, cut, fingerprints = stats
        pair = (
            "both" if BOTH <= r else "none" if BOTH.isdisjoint(r) else csv_ids(r & BOTH)
        )
        index = occurrences[g]
        kinds = (
            "history",
            "working_old",
            "working_unique",
            "strict_old",
            "strict_unique",
        )
        locations = [csv_ids(index[q]) for q in kinds]
        target = name("tbc", r & kew)
        anchor = anchors.get(target, {})
        tables["groups"].append(
            (
                g,
                len(r),
                len(r & kew),
                signature(r),
                pair,
                pattern,
                *(x for p in POLICIES for x in (counts[p], cut[p], fingerprints[p])),
                *locations,
                anchor.get("id", ""),
                anchor.get("source", ""),
            )
        )
        if not index["history"]:
            tables["extra"].append((g, ",".join(str(int(t[3:])) for t in sorted(r))))
    if reference:
        check_between(trees, statuses, reference)
    for (view, l), rows in trees.items():
        for g, (s, t) in rows.items():
            if s != "unique" or statuses[g][0][-1] == "1":
                continue
            require(l == "working" and t in anchors, "witness anchor")
            parent = min(
                (k for k in rows if groups[g] < groups[k]), key=lambda k: len(groups[k])
            )
            require(rows[parent][1] == anchors[t]["parent"], "witness parent")
            for (v, layer), rivals in trees.items():
                if layer != l or view == v:
                    continue
                for h, (origin, target) in rivals.items():
                    if t != target:
                        continue
                    require((groups[g] & kew) == (groups[h] & kew), "anchor witness")
                    tables["contrast"].append(
                        (
                            anchors[t]["source"],
                            t,
                            l,
                            view,
                            g,
                            v,
                            h,
                            origin,
                            parent,
                            anchors[rows[parent][1]]["source"],
                            csv_ids(groups[g] - groups[h]),
                            csv_ids(groups[h] - groups[g]),
                            csv_ids(groups[parent] - groups[g]),
                        )
                    )
    for (view, l), rows in trees.items():
        base = view.split("_", 1)[0]
        require(
            all(not statuses[g][2][base] and statuses[g][1][base] > 1 for g in rows),
            "source invalid",
        )
        shared = {g for g in rows if not statuses[g][2]["scoped"]}
        failed = set(rows) - shared
        count = Counter(statuses[g][0] for g in rows)
        changed = {
            g for g in shared if statuses[g][3][base] != statuses[g][3]["scoped"]
        }
        reduction = sum(
            statuses[g][1]["expanded"] - statuses[g][1]["scoped"] for g in shared
        )
        require(
            all(statuses[g][1]["scoped"] > 1 for g in shared), "collapsed to one unit"
        )
        pattern_keys = ("111", "100", "010", "000")
        require(set(count) <= set(pattern_keys), "trajectory")
        tables["trees"].append(
            (
                view,
                l,
                len(rows),
                sum(s == "unique" for s, t in rows.values()),
                *(count[q] for q in pattern_keys),
                len(changed),
                reduction,
                len(shared),
                len(failed),
                min(failed, default=""),
                signature(rows),
                signature(shared),
                signature(failed),
            )
        )

    def summarize(layers):
        data = [
            (g, s)
            for (view, l), model in trees.items()
            if l in layers
            for g, (s, t) in model.items()
        ]
        s = {g for g, c in data}
        unique = {g for g, c in data if c == "unique"}
        history = {g for g in groups if occurrences[g]["history"]}
        return {
            "rows": len(data),
            "patterns": Counter(statuses[g][0] for g, c in data),
            "unique_rows": sum(c == "unique" for g, c in data),
            "unique_failed_rows": sum(
                c == "unique" and statuses[g][0][-1] == "0" for g, c in data
            ),
            "both_rows": sum(BOTH <= groups[g] for g, c in data),
            "groups": len(s),
            "different_patterns": Counter(statuses[g][0] for g in s),
            "different_unique": len(unique),
            "unique_in_history": len(unique & history),
            "different_both": sum(BOTH <= groups[g] for g in s),
            "different_split_pair": sum(len(BOTH & groups[g]) == 1 for g in s),
            "group_sha": signature(s),
        }

    info["layers"] = {
        k: summarize(layers)
        for k, layers in (
            ("all", ["history", *LAYERS]),
            ("history", ["history"]),
            ("g26", LAYERS),
            ("working", ["working"]),
            ("strict", ["strict"]),
        )
    }
    info["cuts"] = Counter(r[1] for r in tables["splits"])
    current = [(g, u, i, j) for g, p, u, i, j in tables["splits"] if p == "scoped"]
    require(
        set(current)
        == {(g, u, i, j) for g, p, u, i, j in tables["splits"] if p == "expanded"},
        "different cut units",
    )
    require(all((i in kew) ^ (j in kew) for g, u, i, j in current), "cut pair identity")
    info["scoped_cut_units"] = len({u for g, u, i, j in current})
    info["scoped_cuts_with_kew_inside"] = sum(i in kew for g, u, i, j in current)
    info["scoped_max_cuts"] = max(Counter(g for g, u, i, j in current).values())
    return info, tables


COLUMNS = {
    "trees.tsv": "view layer groups unique p111 p100 p010 p000 changed_units pair_reduction expressible split first_split groups_sha expressible_sha split_sha",
    "groups.tsv.gz": "id n anchors records_sha pair pattern previous_n previous_cut previous_sha expanded_n expanded_cut expanded_sha scoped_n scoped_cut scoped_sha history working_old working_unique strict_old strict_unique g25_target g10_node",
    "extra.tsv.gz": "id records",
    "splits.tsv.gz": "id policy unit inside outside",
    "contrast.tsv": "node target layer from_view from_id to_view to_id to_source parent parent_node from_only to_only parent_only",
}


def encode(filename, rows):
    header = COLUMNS[filename].split()
    s = io.StringIO()
    w = csv.writer(s, lineterminator="\n", delimiter="\t")
    w.writerow(header)
    for row in rows:
        require(len(row) == len(header), filename + " column count")
        w.writerow(row)
    return s.getvalue().encode("ascii")


def run():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--raw", type=Path, help="G26 raw.json from the independent membership review"
    )
    parser.add_argument(
        "--consensus", type=Path, help="G26 consensus.tsv.gz from the same review"
    )
    parser.add_argument(
        "--group", help="also display one tbg entry, its splits and contrasts"
    )
    choose = parser.add_mutually_exclusive_group()
    choose.add_argument(
        "--verify", action="store_true", help="compare with supplied tables (default)"
    )
    choose.add_argument("--out", type=Path, help="write tables to a new directory")
    args = parser.parse_args()
    info, tables = audit(args.raw, args.consensus)
    if args.group:
        require(any(r[0] == args.group for r in tables["groups"]), "unknown group")
    if args.out:
        args.out.mkdir(parents=True, exist_ok=False)
    require(tables.keys() == {f.split(".")[0] for f in COLUMNS}, "table order")
    for filename in COLUMNS:
        key = filename.split(".")[0]
        rows = tables[key]
        payload = encode(filename, rows)
        if args.out:
            dest = args.out / filename
            dest.write_bytes(
                gzip.compress(payload, mtime=0) if filename.endswith("gz") else payload
            )
        else:
            content = (HERE / "results" / filename).read_bytes()
            require(
                (gzip.decompress(content) if filename.endswith("gz") else content)
                == payload,
                filename,
            )
        print(filename, len(rows), sha256(payload).hexdigest())
        if args.group and key != "trees":
            hit = [r for r in rows if args.group in r]
            if hit:
                print(encode(filename, hit).decode("ascii"), end="")
    summary = (json.dumps(info, sort_keys=True, indent=2) + "\n").encode("ascii")
    if args.out:
        (args.out / "summary.json").write_bytes(summary)
    else:
        require((HERE / "results/summary.json").read_bytes() == summary, "summary")
    print("summary.json", sha256(summary).hexdigest())


if __name__ == "__main__":
    run()
