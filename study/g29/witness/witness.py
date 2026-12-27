"""Concrete rooted binary refinement witnesses for four G29 views."""

import argparse
import csv
import gzip
import hashlib
import io
import re
import sys
from collections import defaultdict
from functools import cache
from pathlib import Path

BASE = Path(__file__).resolve().parent
sys.path.insert(0, str(BASE))
G29 = Path("study/g29")
VIEWS = ("g27_working", "g27_strict", "g28_working", "g28_strict")
TREATMENTS = ("native", "masked", "one")
FOCUS = {"tbm014958", "tbm009509"}


def check(value, error):
    if not value:
        raise ValueError(error)


def table(path):
    with (
        gzip.open(path, "rt", encoding="ascii")
        if path.suffix == ".gz"
        else path.open(encoding="ascii")
    ) as f:
        yield from csv.DictReader(f, delimiter="\t")


def tab(header, rows):
    s = io.StringIO()
    writer = csv.writer(s, delimiter="\t", lineterminator="\n")
    writer.writerow(header.split())
    writer.writerows(rows)
    return s.getvalue().encode("ascii")


def subscript(s):
    return ",".join(map(str, sorted(s)))


class Source:
    def __init__(self, rows):
        self.ch = defaultdict(list)
        self.leaves = {}
        ids = []
        seen, records, coded = set(), set(), set()
        for r in rows:
            node = r["id"]
            parent = r["parent"]
            check(
                node and node not in seen and (parent in seen if parent else not seen),
                ("tree order or root", node),
            )
            seen.add(node)
            ids.append(node)
            if parent:
                self.ch[parent].append(node)
            else:
                self.root = node
            if r["unit"]:
                check(node == r["unit"], "leaf labels")
                self.leaves[node] = tuple(r["coding"].split(","))
                names, tags = set(r["records"].split(",")), set(self.leaves[node])
                check(
                    "" not in names | tags
                    and not names & records
                    and not tags & coded
                    and (not tags & FOCUS or tags | names <= FOCUS),
                    ("tip registration", node),
                )
                records.update(names)
                coded.update(tags)
            else:
                check(
                    not r["records"]
                    and not r["coding"]
                    and re.fullmatch("a29-[a-f0-9]{20}", node),
                    ("internal label", node),
                )
        check(seen - self.ch.keys() == self.leaves.keys(), "terminal set")
        check(
            sum(bool(FOCUS.intersection(tags)) for tags in self.leaves.values()) == 1,
            "focal tip",
        )
        self.order = ids
        self.bits = {k: 1 << i for i, k in enumerate(sorted(self.leaves))}
        masks = dict(self.bits)
        self.labels = {}
        for k in reversed(ids):
            if k in self.leaves:
                continue
            check(len(self.ch[k]) >= 2, ("non-branch", k))
            masks[k] = sum(masks[j] for j in self.ch[k])
            check(masks[k] not in self.labels, "repeated clade")
            self.labels[masks[k]] = k
        check(masks[self.root] == (1 << len(self.leaves)) - 1, "tip coverage")

    def coding(self, values, treatment):
        tags = {}
        for tip, group in self.leaves.items():
            states = {values[r] for r in group} - {""}
            if FOCUS.intersection(group) and treatment != "native":
                states = set() if treatment == "masked" else {"1"}
            tags[tip] = int(next(iter(states))) if len(states) == 1 else "?"
        return tags


def inputs(path, spectra):
    grouped = defaultdict(list)
    for r in table(path):
        if r["view"] in VIEWS:
            grouped[r["view"]].append(r)
    trees = {v: Source(grouped[v]) for v in VIEWS}
    for group in ("g27", "g28"):
        w, s = trees[group + "_working"], trees[group + "_strict"]
        check(
            w.leaves == s.leaves
            and s.labels.items() <= w.labels.items()
            and s.root == w.root,
            "incompatible level labels",
        )
    target = {(v, t): set() for v in VIEWS for t in TREATMENTS}
    seen = set()
    for r in table(spectra):
        if r["view"] in trees and r["root"] == "0":
            v, t = r["view"], r["treatment"]
            k = int(r["cost"])
            gains = [int(g) for g in r["gains"].split(",")]
            check(
                (v, t, k) not in seen
                and gains == sorted(set(gains))
                and 0 <= min(gains) <= max(gains) <= k,
                ("spectrum entry", v, t, k),
            )
            seen.add((v, t, k))
            target[v, t].update((k, g) for g in gains)
    check(all(target.values()), "spectrum cases")
    return trees, target


def join(trees):
    check(trees, "empty branch")
    while len(trees) > 1:
        trees = [(trees[i], trees[i + 1]) for i in range(0, len(trees) - 1, 2)] + (
            trees[-1:] if len(trees) % 2 else []
        )
    return trees[0]


def attach(t, xs):
    for x in xs:
        t = (t, x)
    return t


def construct(dp, tree, states, reverse=False, prioritize=False):
    focal = next(tip for tip, recs in tree.leaves.items() if FOCUS.intersection(recs))
    # A state stores one actual predecessor for each compressed signature
    # and (score, gains). It is only used to generate a witness.
    spectra = {}
    for node in reversed(tree.order):
        if node in states:
            spectra[node] = dp.atom(states[node])
        else:
            children = [spectra[j] for j in tree.ch[node]]
            spectra[node] = (
                dp.binary(*children) if len(children) == 2 else dp.balanced(children)
            )

    @cache
    def choices(node):
        items = []
        for child in tree.ch[node]:
            variants = []
            for (a, b, c, d, flag), lines in dp.terminal_options(spectra[child]):
                for k, bits in lines:
                    for g, _ in dp.unpack(k, bits):
                        variants.append((a, b, c, d, flag, k, g))
            items.append((child, variants))
        current = {(0, 0, 0, 0, 0, 0, 0): None}
        for child, variants in sorted(
            items, key=lambda z: (prioritize and z[0] == focal, len(z[1]))
        ):
            nxt = {}
            for (a, b, c, d, flag, k, g), pred in current.items():
                for row in variants:
                    e, f, h, i, bit, u, w = row
                    key = a + e, b + f, c + h, d + i, flag | bit, k + u, g + w
                    if key not in nxt:
                        nxt[key] = pred, child, row
            current = nxt
        return current

    def decomposition(node, request, k, g):
        for key, pred in choices(node).items():
            _a, _b, _c, _d, _flags, x, y = key
            if x > k or y > g or x - y > k - g:
                continue
            for p in (0, 1):
                q = 1 - p
                for label, r, n, u in (
                    (p, 1, 0, 0),
                    (4 + p, 0, 1, 0),
                    (2 + q, 0, 0, 1),
                    (6 + p, 0, 1, 1),
                    (6 + p, 0, 0, 2),
                ):
                    if not (
                        request == label or request == 6 + p and label in (p, 4 + p)
                    ):
                        continue
                    if (
                        dict(dp.increments(key[:5], p, r, n, u)).get(k - x, 0)
                        >> (g - y)
                        & 1
                    ):
                        h1 = g - y
                        yield pred, key[:5], p, r, n, u, (k - x - h1, h1)

    @cache
    def build(node, request, k, g):
        check(
            dict(spectra[node][request]).get(k, 0) >> g & 1,
            ("unavailable", node, request, k, g),
        )
        if node in states:
            return node
        options = decomposition(node, request, k, g)
        pred, sig, p, r, n, u, H = next(options)
        q = 1 - p
        dd = [0, 0]
        dd[p] = H[q] - u
        dd[q] = H[p]
        internal = [0, 0]
        internal[p] = int(not r and not dd[p] and sig[p] > sum(H) - u)
        internal[q] = int(sig[q] > sum(H) or dd[q] > 0 or bool(sig[4] & (1 << q)))
        matched = [[], []]
        opposite = [[], []]
        neutral = [[], []]
        direct = [H[s] - internal[s] - sig[2 + s] for s in (0, 1)]
        check(min(direct) >= 0, "terminal budget")
        while pred is not None:
            pred, child, (_a, b, c, d, flag, x, y) = pred
            if flag:
                s = p if flag in (4, 1 << p) else q
                neutral[s].append(build(child, 4 + s, x, y))
            else:
                s = b
                mismatch = c or d
                if not mismatch and direct[s]:
                    direct[s] -= 1
                    mismatch = True
                if mismatch:
                    opposite[s].append(build(child, 2 + s, x + 1, y + s))
                else:
                    matched[s].append(build(child, s, x, y))
        check(not any(direct), "remaining forced terminal")
        if reverse:
            for pool in matched + opposite + neutral:
                pool.reverse()
        if internal[p]:
            check(not dd[p] and not r and len(matched[p]) >= 2, "return")
            opposite[p].append(join(matched[p]))
            matched[p] = []
        if internal[q]:
            check(
                len(opposite[p]) == dd[q] and len(matched[q]) >= dd[q] + 1, "q branch"
            )
            slots = [(matched[q][i], child) for i, child in enumerate(opposite[p])]
            base = matched[q][dd[q] :]
            check(len(base) + len(slots) + len(neutral[q]) >= 2, "q fork")
            opposite[q].append(attach(join(base), slots + neutral[q]))
        else:
            check(not (matched[q] or opposite[p] or neutral[q]), "q impossible")
        check(len(opposite[q]) == dd[p] + u, "outward terminals")
        rest = matched[p][dd[p] :]
        if not r and rest:
            check(dd[p] > 0, "p fork")
            matched[p][0] = join([matched[p][0], *rest])
        slots = [(matched[p][i], opposite[q][i]) for i in range(dd[p])] + neutral[p]
        if r:
            check(not u and rest, "p root")
            return attach(join(rest), slots)
        outside = opposite[q][dd[p] :]
        if n:
            branch = join(slots)
            return (branch, outside[0]) if u else branch
        check(u in (1, 2), "Y root")
        arm = attach(outside[0], slots)
        return arm if u == 1 else (arm, outside[1])

    root = spectra[tree.root][6]
    return {
        (k, g): build(tree.root, 6, k, g)
        for k, bits in root
        for g, _ in dp.unpack(k, bits)
    }


def history(tree, labels):
    # Independent binary Sankoff recursion. Each entry is the best cost
    # and the complete gain-count set under the given fixed root state.
    if isinstance(tree, str):
        v = labels[tree]
        return tuple((0, {0}) if v in (p, "?") else (10**6, set()) for p in (0, 1))
    l, r = (history(x, labels) for x in tree)
    answer = []
    for p in (0, 1):

        def choose(pair, p=p):
            matched, ties = pair[p]
            opposite, others = pair[1 - p]
            score = min(matched, opposite + 1)
            shifted = {g + 1 - p for g in others} if score == opposite + 1 else set()
            return score, (ties if score == matched else set()) | shifted

        a, x = choose(l)
        b, y = choose(r)
        answer.append((a + b, {g + h for g in x for h in y}))
    return tuple(answer)


def encode(tree, src):
    masks = set()

    def rec(t):
        if isinstance(t, str):
            return src.bits[t], t
        x, a = rec(t[0])
        y, b = rec(t[1])
        check(not x & y, "duplicate terminal")
        masks.add(x | y)
        if (x & -x) > (y & -y):
            a, b = b, a
        return x | y, "(" + a + "," + b + ")" + src.labels.get(x | y, "")

    root, newick = rec(tree)
    check(
        root == (1 << len(src.bits)) - 1 and len(masks) == len(src.bits) - 1,
        "binary structure",
    )
    return newick + ";", masks


def key(newick):
    return "w29-" + hashlib.sha256(newick.encode("ascii")).hexdigest()[:20]


def packages(tree, group, trees, target, coding):
    text, masks = encode(tree, trees[group + "_working"])
    identifier = key(text)
    valid = {
        v for v in VIEWS if v.startswith(group) and trees[v].labels.keys() <= masks
    }
    check(valid, "no applicable view")
    covered = set()
    for treatment in TREATMENTS:
        cost, gains = history(tree, coding[group, treatment])[0]
        for view in valid:
            rows = {(cost, g) for g in gains}
            check(
                rows <= target[view, treatment],
                ("not in spectrum", view, treatment, rows),
            )
            covered.update((view, treatment, cost, g) for g in gains)
    return identifier, text, frozenset(covered)


def generate(trees, target, coding):
    sys.path.insert(0, str((G29 / "refinements").resolve()))
    import parsimony as dp

    cache = {}
    for reverse, prioritize in ((False, False), (True, False), (False, True)):
        for view in VIEWS:
            group = view.split("_")[0]
            for treatment in TREATMENTS:
                results = construct(
                    dp, trees[view], coding[group, treatment], reverse, prioritize
                )
                check(
                    results.keys() == target[view, treatment],
                    ("incomplete construction", view, treatment),
                )
                for (cost, gain), tree in results.items():
                    i, text, cover = packages(tree, group, trees, target, coding)
                    check(
                        (view, treatment, cost, gain) in cover,
                        ("nonoptimal witness", view, treatment, cost, gain),
                    )
                    check(
                        i not in cache or cache[i] == (text, cover),
                        "duplicate identifier",
                    )
                    cache[i] = (text, cover)
                print(view, treatment, len(results), len(cache), flush=True)
    return cache


def labels(trees, chen):
    sys.path.insert(0, str(Path("study/marine_inputs").resolve()))
    from inputs import load

    vals = {r["record"]: r["marine"] for r in load(Path("."), chen)}
    check(len(vals) == 576 and all(vals[r] == "0" for r in FOCUS), "focal input")
    return {
        (g, t): trees[g + "_working"].coding(vals, t)
        for g in ("g27", "g28")
        for t in TREATMENTS
    }


def decode(text):
    # Labels on original branches are checked separately by rebuilding the
    # canonical labelled string, including the original root.
    tokens = iter(
        re.findall(r"\(|\)|,|;|[a-z0-9-]+", re.sub("a29-[0-9a-f]{20}", "", text))
    )

    def parse():
        word = next(tokens)
        if word != "(":
            return word
        left = parse()
        check(next(tokens) == ",", "newick fork")
        right = parse()
        check(next(tokens) == ")", "newick closure")
        return left, right

    tree = parse()
    check(next(tokens) == ";" and next(tokens, None) is None, "newick trailer")
    return tree


def placements(raw, src):
    # Reassociate one daughter only within the original parent polytomy.
    # The remaining original children must stay whole.
    tip = next(k for k, m in src.leaves.items() if set(m) & FOCUS)
    parent = next(k for k, children in src.ch.items() if tip in children)
    lookup = {ID: m for m, ID in src.labels.items()} | src.bits
    atomic = {lookup[t] for t in src.ch[parent]}

    @cache
    def mask(t):
        if isinstance(t, str):
            return src.bits[t]
        return mask(t[0]) | mask(t[1])

    def prune(t):
        if t == tip:
            return None
        if not mask(t) & lookup[tip]:
            return t
        x, y = map(prune, t)
        return (x, y) if x and y else x or y

    def replace(t):
        yield (t, tip)
        if mask(t) not in atomic:
            a, b = t
            for w in replace(a):
                yield w, b
            for w in replace(b):
                yield a, w

    def walk(t):
        if mask(t) == lookup[parent]:
            yield from replace(prune(t))
        elif mask(t) & lookup[tip]:
            a, b = t
            if mask(a) & lookup[tip]:
                for u in walk(a):
                    yield u, b
            else:
                for u in walk(b):
                    yield a, u

    yield from walk(raw)
    mask.cache_clear()


def maximal(candidates):
    # Retain only undominated coverage at each equal-size search depth.
    result = {}
    for cov, ids in sorted(candidates.items(), key=lambda q: (-len(q[0]), q[1])):
        if not any(cov <= old for old in result):
            result[cov] = ids
    return result


def required(target):
    return {(v, t, k, g) for (v, t), pairs in target.items() for k, g in pairs}


def search(trees, target, coding):
    from itertools import combinations_with_replacement

    from together import paired

    cache = generate(trees, target, coding)
    for view in VIEWS:
        group = view.split("_")[0]
        for a, b in combinations_with_replacement(TREATMENTS, 2):
            costs, results = paired(
                trees[view], coding[group, a], coding[group, b], join
            )
            for (x, y), raw in results.items():
                i, s, c = packages(raw, group, trees, target, coding)
                check(
                    (view, a, costs[0], x) in c and (view, b, costs[1], y) in c,
                    "dual history",
                )
                cache[i] = (s, c)
    # Only the g28 working polytomy needs further placements for attaining
    # all three treatment spectra at the lower bound.
    for text, cover in list(cache.values()):
        if not any(v == "g28_working" for v, t, k, g in cover):
            continue
        for raw in placements(decode(text), trees["g28_working"]):
            i, s, c = packages(raw, "g28", trees, target, coding)
            cache[i] = s, c
    goal = required(target)
    selected = {}
    for group in ("g27", "g28"):
        todo = frozenset(row for row in goal if row[0].startswith(group))
        costs = sorted({k for v, t, k, g in todo if t == "native"})
        partial = {frozenset(): ()}
        for k in costs:
            need = {x for x in todo if x[1] == "native" and x[2] == k}
            candidates = maximal(
                {
                    cov: i
                    for i, (_, cov) in sorted(cache.items(), reverse=True)
                    if need <= cov
                }
            )
            following = {}
            for seen, ids in partial.items():
                for cov, i in candidates.items():
                    combined = seen | cov
                    path = ids + (i,)
                    if combined not in following or following[combined] > path:
                        following[combined] = path
            partial = maximal(following)
        check(todo in partial, ("lower bound not attained", group))
        for i in partial[todo]:
            selected[i] = cache[i]
    return selected


def outputs(selected):
    trees = []
    supports = []
    refs = defaultdict(list)
    for i, (newick, cov) in sorted(selected.items()):
        views = sorted({v for v, t, c, g in cov})
        group = views[0].split("_")[0]
        trees.append((i, group, ",".join(views), newick))
        records = defaultdict(set)
        for v, t, c, g in cov:
            records[v, t, c].add(g)
            refs[v, t, c, g].append(i)
        for (v, t, c), choices in sorted(records.items()):
            supports.append((i, v, t, c, subscript(choices)))
    index = []
    for v in VIEWS:
        for t in TREATMENTS:
            for a, b, c, g in sorted(refs):
                if a == v and b == t:
                    index.append(
                        (v, t, c, g, c - g, ",".join(sorted(refs[a, b, c, g])))
                    )
    return {
        "trees.tsv.gz": tab("witness group views newick", trees),
        "supports.tsv": tab("witness view treatment cost gains", supports),
        "vectors.tsv": tab("view treatment cost gains losses witnesses", index),
    }


def audit(folder, trees, target, coding=None):
    selected = {}
    fixed = {}
    claimed = defaultdict(set)
    for row in table(folder / "supports.tsv"):
        i, v, t = row["witness"], row["view"], row["treatment"]
        check((i, t, v) not in fixed, "duplicate support row")
        k = int(row["cost"])
        gains = {int(g) for g in row["gains"].split(",")}
        check(all((k, g) in target[v, t] for g in gains), "unexpected vector")
        fixed[i, t, v] = k, gains
        claimed[i].update((v, t, k, g) for g in gains)
    for row in table(folder / "trees.tsv.gz"):
        i, group, text = row["witness"], row["group"], row["newick"]
        check(
            group in ("g27", "g28") and key(text) == i and i not in selected, "identity"
        )
        raw = decode(text)
        canonical, masks = encode(raw, trees[group + "_working"])
        check(text == canonical, "topology labels")
        valid = sorted(
            v for v in VIEWS if v.startswith(group) and trees[v].labels.keys() <= masks
        )
        check(valid and row["views"] == ",".join(valid), "missing old group")
        for t in TREATMENTS:
            states = [fixed[i, t, v] for v in valid]
            check(all(s == states[0] for s in states), "same tree gave two scores")
            if coding is not None:
                check(
                    states[0] == history(raw, coding[group, t])[0],
                    ("fixed tree optimum", i, t),
                )
        selected[i] = (text, frozenset(claimed[i]))
    check(
        set(selected) == set(claimed)
        and set().union(*claimed.values()) == required(target),
        "spectrum coverage",
    )
    for path, data in outputs(selected).items():
        raw = (folder / path).read_bytes()
        if path.endswith(".gz"):
            raw = gzip.decompress(raw)
        check(data == raw, ("index mismatch", path))
    bound = 0
    for group in ("g27", "g28"):
        minimum = len({c for c, g in target[group + "_strict", "native"]})
        achieved = sum(
            1 for text, cov in selected.values() if next(iter(cov))[0].startswith(group)
        )
        check(minimum == achieved, "cardinality lower bound")
        bound += minimum
    check(
        set(trees["g27_strict"].leaves) != set(trees["g28_strict"].leaves),
        "leaf domains",
    )
    print(
        "verified",
        len(selected),
        "trees,",
        len(required(target)),
        "vector claims, lower bound",
        bound,
    )
    if coding is None:
        print("topology and published coverage only")
    else:
        print("all optimal directions re-scored from external trait input")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--nodes", type=Path, default=G29 / "trees/nodes.tsv.gz")
    parser.add_argument(
        "--spectra", type=Path, default=G29 / "refinements/spectra.tsv.gz"
    )
    parser.add_argument("--chen", type=Path)
    parser.add_argument("--folder", type=Path, default=BASE)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--build", type=Path)
    mode.add_argument("--show", help="print one labelled Newick by identifier")
    args = parser.parse_args()
    folder = args.folder
    if args.show:
        matches = [
            r for r in table(folder / "trees.tsv.gz") if r["witness"] == args.show
        ]
        check(len(matches) == 1, "unknown witness")
        print(matches[0]["newick"])
        return
    trees, target = inputs(args.nodes, args.spectra)
    coding = labels(trees, args.chen) if args.chen else None
    if args.build:
        check(coding is not None, "construction needs --chen")
        folder = args.build
        folder.mkdir(parents=True, exist_ok=True)
        selected = search(trees, target, coding)
        for name, data in outputs(selected).items():
            if name.endswith(".gz"):
                data = gzip.compress(data, compresslevel=9, mtime=0)
            (folder / name).write_bytes(data)
    audit(folder, trees, target, coding)


if __name__ == "__main__":
    main()
