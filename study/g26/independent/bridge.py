"""Independent check of rooted lifts from historical record sets.

Reads only frozen numeric record and tree ledgers, no project imports. No
species names, classifications or sequence observations enter the comparison.
"""

import argparse
import csv
import gzip
import json
from bisect import bisect_right
from collections import Counter, defaultdict
from contextlib import ExitStack
from hashlib import sha256
from math import prod
from pathlib import Path

csv.field_size_limit(1 << 20)
POLICIES = ("previous", "expanded")
MODELS = (
    "extent",
    "strict",
    "conditional",
    "compatible",
    "bundled",
    "guarded",
    "combined",
    "joint",
)
LEVELS = ("working", "strict")


def check(ok, message):
    if not ok:
        raise ValueError(message)


def tab(path):
    with (
        gzip.open(path, "rt", encoding="utf-8")
        if path.suffix == ".gz"
        else path.open(encoding="utf-8")
    ) as f:
        yield from csv.DictReader(f, delimiter="\t")


def digest(strings):
    return sha256("\0".join(sorted(strings)).encode("ascii")).hexdigest()


def stable(prefix, strings):
    return prefix + digest(strings)[:20]


def base(data, policy, model):
    here = data if policy == "previous" else data / "registrations/expanded"
    if model == "extent":
        return here / "extent"
    if model == "joint":
        return here / ("jointfit/g10/comparison" if policy == "previous" else "joint")
    code = {
        "strict": "extensions",
        "conditional": "screened",
        "compatible": "compatible",
    }.get(model, "bundled")
    where = here / code
    if policy == "previous":
        where = where / "g10"
    return where / {
        "bundled": "wide",
        "guarded": "guarded",
        "combined": "compatible",
    }.get(model, "")


class Units:
    def __init__(self, roster):
        rec = defaultdict(list)
        self.raw = {}
        self.owner = {}
        self.anchor = {}
        self.which = {}
        per_unit = set()
        for r in roster:
            u = r["unit"]
            k = r["record"]
            study = r["genealogy"]
            origin = study, r["sample"]
            check(
                k not in self.owner
                and origin not in self.raw
                and (u, study) not in per_unit,
                ("record or study reused", u, k),
            )
            per_unit.add((u, study))
            self.raw[origin] = k
            self.owner[k] = u
            rec[u].append(k)
            if study == "gen.kew4":
                check(u not in self.anchor and k not in self.which, "two anchors")
                self.anchor[u] = k
                self.which[k] = u
        self.records = {u: tuple(sorted(v)) for u, v in rec.items()}
        self.focal = set(self.which)
        self.all = set(self.records)
        self.extra = self.all - self.anchor.keys()
        for u, v in self.records.items():
            check(stable("tbu", v) == u, ("changed unit key", u))
        check(len(self.owner) == 30770 and len(self.focal) == 20475, "record universe")

    def lift(self, h, extras):
        return tuple(self.which[m] for m in h) + tuple(extras)

    def name(self, h, extras):
        return stable("tbg", (m for u in self.lift(h, extras) for m in self.records[u]))


class Tree:
    def __init__(self, rows, registry, anchor=False):
        self.registry = registry
        self.parent = {}
        self.children = defaultdict(list)
        self.leaves = {}
        self.ids = {}
        self.proj = {}
        self.extra = {}
        self.units = {}
        self.raw = {}
        self.by_group = {}
        self.by_proj = defaultdict(list)
        exact = {}
        for r in rows:
            k = r["id"]
            p = r["parent"]
            s = r["sample"]
            check(
                k not in self.parent and (p in self.parent if p else not self.parent),
                ("order", k, p),
            )
            self.parent[k] = p
            self.children[p].append(k)
            if not p:
                self.root = k
            if s:
                check(s == k and s not in self.leaves, ("leaf identity", k, s))
                self.leaves[s] = k
            else:
                self.ids[k] = r.get("source", "")
            if "units" in r:
                exact[k] = (int(r["units"]), int(r["occurrences"]))
        universe = registry.focal if anchor else registry.all
        check(self.leaves.keys() == universe, "terminal sets differ")
        for k in reversed(self.parent):
            kids = self.children[k]
            if not kids:
                check(k in self.leaves, "unlabelled leaf")
                self.units[k] = (k,)
                self.raw[k] = (k,) if anchor else registry.records[k]
                a = k if anchor else registry.anchor.get(k)
                self.proj[k] = (a,) if a else ()
                self.extra[k] = () if a else (k,)
            else:
                check(len(kids) >= 2 and k not in self.leaves, "unary internal")
                for col in (self.units, self.raw, self.proj, self.extra):
                    col[k] = tuple(sorted(v for c in kids for v in col[c]))
                check(
                    stable("tbc" if anchor else "tbg", self.raw[k]) == k,
                    ("wrong group members", k),
                )
                check(self.raw[k] not in self.by_group, "same group twice")
                self.by_group[self.raw[k]] = k
                if k != self.root:
                    self.by_proj[self.proj[k]].append(k)
            if k in exact:
                check(
                    exact[k] == (len(self.units[k]), len(self.raw[k])),
                    ("size mismatch", k),
                )
        check(set(self.proj[self.root]) == registry.focal, "incomplete anchor universe")
        if anchor:
            check(
                all(len(v) == 1 for v in self.by_proj.values()),
                "duplicate anchor targets",
            )

    def subset(self, allow):
        retained = {self.root, *self.leaves, *allow}
        above = {}
        for k, p in self.parent.items():
            parent = above.get(p, "")
            above[k] = k if k in retained else parent
            if k in retained:
                yield {
                    "id": k,
                    "parent": parent,
                    "sample": k if k in self.leaves else "",
                }


class Index:
    """Compressed anchor order with independent rank searches after contraction."""

    def __init__(self, tree, keep):
        self.source = tree
        self.parent = {}
        self.children = defaultdict(list)
        self.depth = {}
        self.left = {}
        self.right = {}
        self.positions = {}
        self.ordered = {}
        self.cardinalities = {}
        self.zero = {}
        self.positive = {}
        self.tip = {}
        order = []
        for r in tree.subset(keep):
            k = r["id"]
            p = r["parent"]
            self.parent[k] = p
            self.children[p].append(k)
            self.depth[k] = self.depth[p] + 1 if p else 0
        for k in self.parent:
            if not self.children[k] and tree.proj[k]:
                (a,) = tree.proj[k]
                self.tip[a] = k
                self.left[k] = self.right[k] = self.positions[a] = len(order)
                order.append(a)
        self.order = order
        for k in reversed(self.parent):
            kids = self.children[k]
            if not kids:
                continue
            self.zero[k] = [c for c in kids if not tree.proj[c]]
            self.positive[k] = [c for c in kids if tree.proj[c]]
            active = self.positive[k]
            if active:
                self.ordered[k] = [self.left[c] for c in active]
                self.left[k] = self.left[active[0]]
                self.right[k] = self.right[active[-1]]
                check(
                    self.right[k] - self.left[k] + 1 == len(tree.proj[k]),
                    ("leaf interval", k),
                )

    def cover(self, a):
        first = min(self.positions[m] for m in a)
        last = max(self.positions[m] for m in a)
        v = self.tip[self.order[first]]
        while self.right[v] < last:
            v = self.parent[v]
        # Count the anchor leaves in the immediate children a target touches.
        starts = self.ordered[v]
        touched = {
            self.positive[v][bisect_right(starts, self.positions[m]) - 1] for m in a
        }
        return v, touched

    def is_crossed(self, a):
        _, kids = self.cover(a)
        return sum(len(self.source.proj[c]) for c in kids) > len(a)

    def profile(self, a):
        v, kids = self.cover(a)
        t = self.source
        check(
            len(kids) >= 2 and sum(len(t.proj[c]) for c in kids) == len(a),
            ("projection crossing left after contraction", v),
        )
        lo = tuple(sorted(m for c in kids for m in t.extra[c]))
        maybe = []
        possible = 1
        count = 1
        r = v
        while True:
            blocks = self.zero[r]
            count += (1 << len(blocks)) - 1
            subset_sizes = 1
            for c in blocks:
                subset_sizes |= subset_sizes << len(t.extra[c])
            possible |= subset_sizes << len(maybe)
            maybe.extend(m for c in blocks for m in t.extra[c])
            if len(t.proj[r]) > len(a):
                break
            check(t.proj[r] == a, "wrong path")
            r = self.parent[r]
        hi = tuple(sorted((*lo, *maybe)))
        check((lo == hi) == (count == 1) and len(hi) == len(set(hi)), "group bounds")
        self.cardinalities[a] = possible.bit_count()
        check(
            possible.bit_length() == len(maybe) + 1 and possible.bit_count() <= count,
            "possible unit totals",
        )
        return v, r, lo, hi, count


def decode_records(registry, records):
    members = tuple(sorted({registry.owner[m] for m in records}))
    if sum(len(registry.records[u]) for u in members) != len(records):
        return None
    return members


def rows_from_sets(reg, branches):
    """Assign the smallest selected strict superset by a descending pass."""
    root = stable("tbg", reg.owner)
    parent = {root: ""}
    children = defaultdict(list)
    above = dict.fromkeys(reg.all, root)
    for k in sorted(branches, key=lambda x: (-len(branches[x]), x)):
        members = branches[k]
        check(1 < len(members) < len(above) and k != root, "trivial internal group")
        p = above[members[0]]
        for u in members:
            check(above[u] == p, ("non-laminar full groups", k, above[u], p))
            above[u] = k
        parent[k] = p
        children[p].append(k)
    for u, p in above.items():
        parent[u] = p
        children[p].append(u)
    stack = [root]
    while stack:
        k = stack.pop()
        yield {"id": k, "parent": parent[k], "sample": k if k in reg.all else ""}
        stack.extend(sorted(children[k], reverse=True))


def file_check(path, meta):
    data = path.read_bytes()
    if path.suffix == ".gz":
        data = gzip.decompress(data)
    check(
        len(data) == int(meta["bytes"]) and sha256(data).hexdigest() == meta["sha256"],
        ("source ledger", path),
    )


def rosters(root, folder):
    catalogue = list(tab(folder / "records.tsv.gz"))
    policies = {}
    for policy, size in zip(POLICIES, (22729, 22006)):
        reg = Units(
            {
                "unit": r[policy],
                "record": r["record"],
                "genealogy": "gen." + r["study"],
                "sample": r["sample"],
            }
            for r in catalogue
        )
        check(len(reg.all) == size, ("unit count", policy))
        policies[policy] = reg
    check(policies["previous"].raw == policies["expanded"].raw, "archive drift")
    repo = root / "study/g23/inputs"
    anchors = {
        r["sample"]: r["id"] for r in tab(repo / "scaffold.tsv.gz") if r["sample"]
    }
    units = policies["expanded"]
    expected = {(k, s) for k, s in units.raw}
    for study in ("kew4", "nuclear", "chen", "onekp"):
        src = json.loads(
            gzip.decompress((root / "site/data" / (study + ".json.gz")).read_bytes())
        )["rows"]
        for _, _, sample, *_ in src:
            if sample:
                expected.remove(("gen." + study, sample))
    check(not expected, "missing source terminal")
    check(
        len(anchors) == len(units.focal)
        and all(units.raw["gen.kew4", s] == m for s, m in anchors.items()),
        "anchor sample mismatch",
    )
    actual = {
        (r["peer"], int(r["left"]), r["peer_sample"])
        for r in tab(repo / "matching.tsv.gz")
        if r["policy"] == "same_unit"
    }
    linked = {units.owner[v]: int(s[4:]) for s, v in anchors.items()}
    predicted = {
        (r["study"], linked[r["expanded"]], r["sample"])
        for r in catalogue
        if r["study"] != "kew4" and r["expanded"] in linked
    }
    check(predicted == actual, "registration does not match G23")
    return policies


def source_groups(folder, policies):
    names = [p + "_" + m for p in POLICIES for m in MODELS] + [
        "expanded_stable",
        "expanded_tested",
    ]
    result = {s: {} for s in names}
    groups = {}
    records = {int(k[3:]): k for k in policies["previous"].owner}
    check(len(records) == 30770, "duplicate numeric raw ID")
    for row in tab(folder / "clades.tsv.gz"):
        k = row["id"]
        raw = tuple(sorted(records[int(i)] for i in row["records"].split(",")))
        check(
            len(set(raw)) == len(raw) and k not in groups and stable("tbg", raw) == k,
            "raw group ID",
        )
        groups[k] = raw
        for s in row["views"].split(","):
            check(k not in result[s], "duplicate in view")
            result[s][k] = raw
    common = set.intersection(*(set(result[s]) for s in names[:-2]))
    check(common == result["expanded_stable"].keys(), "stable across registrations")
    return result, groups


def verify_originals(root, folder, regs, views):
    listed = {r["path"]: r for r in tab(folder / "sources.tsv")}

    def original(path):
        file_check(path, listed.pop(path.relative_to(root).as_posix()))
        return tab(path)

    for p, r in regs.items():
        local = Units(original(base(root / "data", p, "extent") / "roster.tsv.gz"))
        check(local.raw == r.raw and local.records == r.records, ("original roster", p))
        for name, g in views.items():
            prefix, model = name.split("_", 1)
            if prefix != p:
                continue
            path = (
                root / "build/atlas" / model / "nodes.tsv"
                if model in ("stable", "tested")
                else base(root / "data", p, model) / "hierarchy.tsv.gz"
            )
            t = Tree(original(path), r)
            full = {k: t.raw[k] for k in t.ids if k != t.root}
            check(g == full, ("original groups", name))
            print("frozen", name, len(g), flush=True)
    check(not listed, "unused sources")


def prepare(root, local):
    folder = root / "study/registry/inputs"
    for name, meta in json.loads((folder / "manifest.json").read_text()).items():
        file_check(folder / name, meta)
    regs = rosters(root, folder)
    views, _ = source_groups(folder, regs)
    reg = regs["expanded"]
    targets = {
        layer: Tree(
            tab(root / "study/g25/results" / (layer + ".tsv.gz")), reg, anchor=True
        )
        for layer in LEVELS
    }
    check(
        targets["strict"].by_proj.keys() <= targets["working"].by_proj.keys(),
        "G25 levels not nested",
    )
    both = {
        r["id"]
        for r in tab(root / "study/g23/inputs/candidates.tsv.gz")
        if r["both"] == "1"
    }
    tested = {
        k
        for k, v in views["expanded_stable"].items()
        if stable("tbc", set(v) & reg.focal) in both
    }
    check(tested == views["expanded_tested"].keys(), "earlier anchor test set")
    if local:
        verify_originals(root, folder, regs, views)
    return regs, views, targets


def decimal(n):
    # Conversion in short blocks also works with Python's decimal input limits.
    if n.bit_length() <= 1600:
        return str(n)
    chunks = []
    while n:
        n, r = divmod(n, 10**400)
        chunks.append(str(r).zfill(400))
    return "".join(reversed(chunks)).lstrip("0")


def rooted_relations(old, h, idx):
    kinds = {}
    witnesses = {}
    blocked = defaultdict(set)
    for a, tags in old.by_proj.items():
        if not a:
            kind = "empty"
        elif len(a) == 1:
            kind = "single"
        elif len(a) == len(idx.order):
            kind = "full"
        elif a in h.by_proj:
            kind = "exact"
        elif not idx.is_crossed(a):
            kind = "compatible"
        else:
            kind = "crossing"
            inside = set(a)
            # Mixed descendants of the smallest containing vertex are exactly
            # the incompatible target groups.
            parent, touched = idx.cover(a)
            pending = list(touched)
            while pending:
                c = pending.pop()
                support = h.proj[c]
                x = inside.intersection(support)
                if not x or len(x) == len(support):
                    continue
                check(x != inside, "improper ancestor")
                for t in tags:
                    blocked[c].add(t)
                    if t not in witnesses:
                        witnesses[t] = c, min(x), min(inside - x), min(set(support) - x)
                pending.extend(h.children[c])
            check(all(t in witnesses for t in tags), ("missing conflict", parent))
        for t in tags:
            kinds[t] = kind
    return kinds, witnesses, blocked


def simultaneous(t, idx, h, paths):
    """Polynomial count with one marker for each unavailable child label."""
    ending = Counter(r for _, r, _, _, _ in paths.values())
    total = {}
    for v in reversed(idx.parent):
        positive = idx.positive.get(v, ())
        e = len(idx.zero.get(v, ()))
        active = t.proj[v] in h.by_proj
        if not positive:
            total[v] = (1, 1)
            continue
        if len(positive) == 1:
            a, b = total[positive[0]]
            total[v] = (a + ((1 << e) - 1) * b, b) if active else (a, a)
            continue
        if not e:
            q = prod(total[c][0] for c in positive)
            total[v] = (q, q)
            continue
        coeff = [1]
        for c in positive:
            all_c, whole_c = total[c]
            if all_c == whole_c:
                if all_c != 1:
                    coeff = [x * all_c for x in coeff]
            else:
                check(
                    all_c > whole_c > 0 and t.proj[c] in h.by_proj,
                    "invalid child state",
                )
                # The non-full child removes its own slot, leaving all other
                # eligible slots unaffected.
                previous = [0, *coeff]
                coeff.append(0)
                coeff = [
                    x * whole_c + y * (all_c - whole_c)
                    for x, y in zip(coeff, previous, strict=True)
                ]
        n = ending[v] + 1
        check(n >= len(coeff), "more blocked slots than targets")
        forced = sum(c * (n - j) ** e for j, c in enumerate(coeff))
        free = (
            sum(c * (n + 1 - j) ** e for j, c in enumerate(coeff)) if active else forced
        )
        total[v] = free, forced
    return total[t.root][0]


def conflicts_of_maxima(idx, h, paths):
    # Maxima may overlap only at an exterior level common to disjoint targets.
    active = Counter()
    nested = Counter()
    levels = {}
    for k in h.ids:
        if k == h.root:
            continue
        r = paths[k][1]
        p = h.parent[k]
        levels[k] = levels[p] + 1 if p in paths and paths[p][1] == r else 0
        active[r] += 1
        nested[r] += levels[k]
    return sum(n * (n - 1) // 2 - nested[r] for r, n in active.items() if idx.zero[r])


def evaluate(old, h, kinds, condition, detail, name, layer, blocked):
    keep = {
        k
        for k, v in kinds.items()
        if v != "crossing" and (condition == 1 or v != "compatible")
    }
    idx = Index(old, keep)
    paths = {tags[0]: idx.profile(a) for a, tags in h.by_proj.items()}
    reg = old.registry
    free = (len(paths) + 1) ** len(reg.extra)
    joint = simultaneous(old, idx, h, paths)
    check(1 <= joint <= free, "total assignment bound")
    n_cross = conflicts_of_maxima(idx, h, paths)
    total = Counter()
    additions = {}
    for k, (_, _, lo, hi, n) in paths.items():
        members = h.proj[k]
        match = old.by_proj.get(members, [])
        check(n >= len(match) and n <= 1 << len(reg.extra), "per-target bound")
        for t in match:
            check(
                set(lo) <= set(old.extra[t]) <= set(hi), "old display outside interval"
            )
        total["displayed"] += bool(match)
        total["multiple_old"] += len(match) > 1
        total["forced"] += n == 1
        total["underdetermined"] += n > 1
        total["no_display_ambiguous"] += not match and n > 1
        total["no_display_unique"] += not match and n == 1
        total["nonempty_min"] += bool(lo)
        total["nonempty_max"] += bool(hi)
        total["noncontiguous_possible_counts"] += (
            idx.cardinalities[members] < len(hi) - len(lo) + 1
        )
        total["same_raw_as_anchor"] += any(old.raw[t] == members for t in match)
        total["same_unit_set_as_anchor"] += any(not old.extra[t] for t in match)
        if not match and n == 1:
            uid = reg.name(members, lo)
            check(
                uid not in additions and uid not in keep,
                "already displayed forced addition",
            )
            additions[uid] = reg.lift(members, lo)
    stats = {
        **total,
        "kept": len(keep),
        "joint": decimal(joint),
        "all_max_possible": not n_cross,
        "conflicting_max_pairs": n_cross,
        "max_single": decimal(max(v[4] for v in paths.values())),
        "max_optional": max(len(v[3]) - len(v[2]) for v in paths.values()),
    }
    if detail:
        detail.claims(name, layer, condition, h, old, paths, blocked, idx)
    consensus = {}
    if condition == 2:
        full = {k: old.units[k] for k in keep}
        full.update(additions)
        tree = Tree(rows_from_sets(reg, full), reg)
        consensus = {k: tree.raw[k] for k in tree.ids if k != tree.root}
        check(len(consensus) == len(keep) + len(additions), "consensus count")
        projected = {
            a for a in tree.by_proj if 1 < len(a) < len(tree.leaves) - len(reg.extra)
        }
        check(
            projected <= h.by_proj.keys()
            and len(projected) == total["displayed"] + len(additions),
            "conservative anchor projection",
        )
        stats["full_branches"] = len(consensus)
        stats["projected_groups"] = len(projected)
        stats["joint_hash"] = digest(consensus)
        if detail:
            detail.tree(name, layer, h, tree, keep)
    return paths, stats, consensus


def compare_bounds(narrow, broad):
    for k in narrow.keys() & broad.keys():
        _, _, lo, hi, n = narrow[k]
        _, _, lo2, hi2, n2 = broad[k]
        check(
            set(lo2) <= set(lo) and set(hi) <= set(hi2) and n <= n2, ("nonmonotone", k)
        )


def old_tree(name, groups, reg):
    units = {k: decode_records(reg, m) for k, m in groups.items()}
    check(all(units.values()), ("unit split in displayed grouping", name))
    old = Tree(rows_from_sets(reg, units), reg)
    check(
        {k: old.raw[k] for k in old.ids if k != old.root} == groups,
        ("wrong raw membership", name),
    )
    return old


def analyse(name, groups, reg, targets, indices, detail=None):
    old = old_tree(name, groups, reg)
    reports = {}
    all_paths = {}
    trees = {}
    for layer, h in targets.items():
        kinds, _, blocked = rooted_relations(old, h, indices[layer])
        if detail:
            detail.history(name, layer, old, h, kinds, blocked)
        counts = Counter(kinds.values())
        summary = {
            "relations": dict(counts),
            "crossed_targets": len(blocked),
            "crossing_pairs": sum(map(len, blocked.values())),
            "no_tree_conditions": decimal((len(h.by_proj) + 1) ** len(reg.extra)),
        }
        for condition in (1, 2):
            paths, stats, tree = evaluate(
                old, h, kinds, condition, detail, name, layer, blocked
            )
            summary[str(condition)] = stats
            all_paths[layer, condition] = paths
            if condition == 2:
                trees[layer] = tree
        compare_bounds(all_paths[layer, 1], all_paths[layer, 2])
        one, two = summary["1"]["joint"], summary["2"]["joint"]
        check((len(one), one) <= (len(two), two), "global count must not decrease")
        reports[layer] = summary
    compare_bounds(all_paths["strict", 1], all_paths["working", 1])
    compare_bounds(all_paths["working", 2], all_paths["strict", 2])
    return reports, trees


def across(one, two, other, detail, model, layer, policy):
    tally = Counter()
    sample = {}
    for k in sorted(one):
        raw = one[k]
        witness = ("", "", "")
        n = 0
        if k in two:
            check(two[k] == raw, "cross-policy hash alias")
            state = "same"
        else:
            units = decode_records(other, raw)
            if units is None:
                state = "split"
                seen = set(raw)
                touched = {other.owner[m] for m in seen}
                cut = sorted(
                    u for u in touched if not seen.issuperset(other.records[u])
                )
                n = len(cut)
                check(n > 0, "missing split witness")
                u = cut[0]
                witness = (
                    u,
                    min(seen.intersection(other.records[u])),
                    min(set(other.records[u]) - seen),
                )
                sample.setdefault(state, [k, *witness])
            else:
                state = "one_unit" if len(units) == 1 else "representable"
                sample.setdefault(state, k)
        tally[state] += 1
        if detail:
            detail.row("registry", model, layer, policy, k, state, n, *witness)
    return {"counts": dict(tally), "examples": sample}


TABLES = {
    "historical": "view layer id occurrences anchors extras kind target",
    "crossings": "view layer id target node shared old_only target_only x old_out target_out",
    "claims": "view layer condition target node anchors original blocked first last minimum maximum optional low_key high_key sizes ways",
    "extras": "key n units",
    "consensus": "view layer id parent source target occurrences units",
    "registry": "model layer from_policy id state split unit inside outside",
}


class Details:
    """Stream the audit. Hash uncompressed lines, independent of the gzip library."""

    def __init__(self, stack, write, verify, certificate):
        self.verify = verify
        self.certificate = certificate
        self.folder = write or verify
        self.files = {}
        self.hashes = {}
        self.keys = {}
        self.parts = {}
        self.counts = Counter()
        if write:
            write.mkdir(parents=True, exist_ok=False)
        for key, header in TABLES.items():
            if not certificate:
                fn = self.folder / (key + ".tsv.gz")
                self.files[key] = stack.enter_context(
                    gzip.open(fn, "rb" if verify else "xb", compresslevel=3)  # noqa: SIM115
                )
            self.hashes[key] = sha256()
            self.row(key, *header.split())

    def row(self, key, *values):
        line = ("\t".join(map(str, values)) + "\n").encode("ascii")
        self.hashes[key].update(line)
        if self.verify:
            if self.files[key].readline() != line:
                raise ValueError(
                    ("audit difference", key, self.counts[key] + 1, values[:5])
                )
        elif not self.certificate:
            self.files[key].write(line)
        self.counts[key] += 1

    def key(self, values):
        # Deduplicate exact tuples before assigning convenient short IDs.
        if values not in self.keys:
            k = "e" + digest(values)[:20]
            check(k not in self.parts, ("unit key collision", k))
            self.parts[k] = values
            self.keys[values] = k
            self.row("extras", k, len(values), ",".join(values))
        return self.keys[values]

    def history(self, name, layer, old, h, kinds, blocked):
        for k in sorted(kinds):
            a = old.proj[k]
            target = h.by_proj.get(a, ("",))[0]
            self.row(
                "historical",
                name,
                layer,
                k,
                len(old.raw[k]),
                len(a),
                len(old.extra[k]),
                kinds[k],
                target,
            )
        for k in sorted(blocked):
            a = set(h.proj[k])
            for b in sorted(blocked[k]):
                other = set(old.proj[b])
                self.row(
                    "crossings",
                    name,
                    layer,
                    b,
                    k,
                    h.ids[k],
                    len(a & other),
                    len(other - a),
                    len(a - other),
                    min(a & other),
                    min(other - a),
                    min(a - other),
                )

    def claims(self, name, layer, condition, h, old, paths, blocked, idx):
        for k in sorted(paths):
            first, last, lo, hi, n = paths[k]
            original = sorted(old.by_proj.get(h.proj[k], ()))
            self.row(
                "claims",
                name,
                layer,
                condition,
                k,
                h.ids[k],
                len(h.proj[k]),
                ",".join(original),
                ",".join(sorted(blocked.get(k, ()))),
                first,
                last,
                len(lo),
                len(hi),
                len(hi) - len(lo),
                self.key(lo),
                self.key(hi),
                idx.cardinalities[h.proj[k]],
                decimal(n),
            )

    def tree(self, name, layer, h, tree, keep):
        for k in sorted(tree.ids):
            if k == tree.root:
                continue
            self.row(
                "consensus",
                name,
                layer,
                k,
                tree.parent[k],
                "old" if k in keep else "unique",
                h.by_proj.get(tree.proj[k], ("",))[0],
                len(tree.raw[k]),
                len(tree.units[k]),
            )

    def finish(self, stats):
        if self.verify:
            check(
                not any(f.read(1) for f in self.files.values()), "extra output records"
            )
        stats["tables"] = {
            k: {"rows": self.counts[k] - 1, "sha256": s.hexdigest()}
            for k, s in self.hashes.items()
        }
        summary = (json.dumps(stats, sort_keys=True, indent=2) + "\n").encode("ascii")
        file = self.certificate or self.folder / "raw.json"
        if self.verify or self.certificate:
            check(file.read_bytes() == summary, "summary differs")
        else:
            with file.open("xb") as f:
                f.write(summary)


def execute(root, check_archive, detail=None):
    reg, views, targets = prepare(root, check_archive)
    indices = {k: Index(h, set(h.ids)) for k, h in targets.items()}
    all_reports = {}
    previous = {}
    comparative = {}
    for name, groups in views.items():
        policy, model = name.split("_", 1)
        report, trees = analyse(name, groups, reg[policy], targets, indices, detail)
        full = trees["working"]
        strict = trees["strict"]
        check(all(full[k] == v for k, v in strict.items()), ("layers not nested", name))
        all_reports[name] = report
        label = ["condition2", name]
        for layer in LEVELS:
            st = report[layer]["2"]
            label += [
                layer,
                st["full_branches"],
                st["projected_groups"],
                st["no_display_unique"],
                st["no_display_ambiguous"],
                report[layer]["relations"].get("crossing", 0),
            ]
        print(*label, flush=True)
        if policy == "previous":
            previous[model] = trees
        elif model in MODELS:
            for k in LEVELS:
                before = previous[model][k]
                after = trees[k]
                comparative[model + "_" + k] = {
                    "previous": across(
                        before, after, reg["expanded"], detail, model, k, "previous"
                    ),
                    "expanded": across(
                        after, before, reg["previous"], detail, model, k, "expanded"
                    ),
                }
            del previous[model]
    check(not previous, "unmatched model")
    return {"views": all_reports, "between": comparative}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root", type=Path, default=Path.cwd())
    p.add_argument("--archive", action="store_true")
    mode = p.add_mutually_exclusive_group()
    mode.add_argument("--out", type=Path, help="write all audit tables to a new folder")
    mode.add_argument(
        "--verify", type=Path, help="read and compare previously generated tables"
    )
    mode.add_argument(
        "--certificate",
        type=Path,
        help="compare the summary and uncompressed audit stream hashes without writing files",
    )
    a = p.parse_args()
    with ExitStack() as stack:
        details = (
            Details(stack, a.out, a.verify, a.certificate)
            if a.out or a.verify or a.certificate
            else None
        )
        result = execute(a.root, a.archive, details)
        if details:
            details.finish(result)
    print("Verified all 18 source trees, 36 pairs and both conditions.")
