"""Audit the effect of one added accession pair on G22-G25 membership only."""

import argparse
import csv
import gzip
import io
import json
from collections import Counter, defaultdict
from functools import lru_cache
from hashlib import sha256
from pathlib import Path

HERE = Path(__file__).resolve().parent
F = ("kew4", "all")
Z = ("nuclear", "same_unit")
R = ("nuclear", "literal_runs")
O = ("nuclear", "overlap")
OTHER = (("chen", "same_unit"), ("onekp", "same_unit"))
MAIN = (Z, R, *OTHER)
ALL = (F, *MAIN)
LABEL = ("x", "z", "y", "d")
ROLES = ("base", "a", "b", "common", "fresh_a", "fresh_b")
FIELDS = ("ancestor_a", "ancestor_b", "fresh_ancestor_a", "fresh_ancestor_b")
EXTRA = 1 << 4368
WIDTH = (20475 + 7) // 8
csv.field_size_limit(2_000_000)


def check(b, msg):
    if not b:
        raise ValueError(msg)


def tsv(path):
    with (gzip.open if path.suffix == ".gz" else open)(
        path, "rt", encoding="utf8", newline=""
    ) as f:
        yield from csv.DictReader(f, delimiter="\t")


def tab(s, file):
    return tsv(Path(f"study/g{s}/inputs/{file}.tsv.gz"))


def bit(i):
    return 1 << (int(i) - 1)


def mask(indices):
    if not indices:
        return 0
    tips = list(map(int, indices.split(",")))
    check(
        len(set(tips)) == len(tips) and 1 <= min(tips) <= max(tips) <= 20475,
        "invalid tip indices",
    )
    return sum(map(bit, tips))


def key4(parts, anonymous=False):
    chunks = sorted(parts) if anonymous else parts
    return sha256(b"".join(m.to_bytes(WIDTH, "little") for m in chunks)).hexdigest()


@lru_cache(maxsize=35000)
def group_16(offset, bits):
    return ",".join(str(offset * 16 + k + 1) for k in range(16) if bits & (1 << k))


def list_tips(value):
    words = value.to_bytes(WIDTH, "little")
    return ",".join(
        group_16(i, word)
        for i, (lo, hi) in enumerate(zip(words[::2], words[1::2], strict=True))
        if (word := lo + 256 * hi)
    )


def projected_id(scope, parts):
    content = "|".join(map(list_tips, parts)).encode("ascii")
    tag = "|".join((*scope, sha256(content).hexdigest())).encode("ascii")
    return "g25-" + sha256(tag).hexdigest()[:20]


def sizes(parts):
    return tuple(m.bit_count() for m in parts)


def partition(a, b, u):
    return (a & b & u, a & ~b & u, b & ~a & u, u & ~(a | b))


def missing(parts):
    return "".join(c for c, v in zip(LABEL, parts, strict=True) if not v)


def role(parts, letters=LABEL):
    tags = [k for k, m in zip(letters, parts, strict=True) if m & EXTRA]
    check(len(tags) <= 1, "multiply counted")
    return tags[0] if tags else ""


class Tree:
    def __init__(self, triples):
        self.order = []
        self.members = {}
        self.children = defaultdict(list)
        self.parents = {}
        for node, p, t in triples:
            check(
                node not in self.members and (not p or p in self.members), "tree order"
            )
            self.order.append(node)
            self.parents[node] = p
            self.children[p].append(node)
            self.members[node] = t
        (self.root,) = self.children[""]
        for n in reversed(self.order):
            if n != self.root:
                self.members[self.parents[n]] |= self.members[n]

        self.trails = {}
        self.totals = {}
        for n in self.order:
            if self.children[n]:
                self.totals[n] = self.members[n].bit_count()
            elif self.members[n]:
                chain = []
                cur = self.parents[n]
                while cur and cur != self.root:
                    chain.append(cur)
                    cur = self.parents[cur]
                self.trails[self.members[n].bit_length()] = tuple(chain)

    def crosses(self, a):
        """Accumulate tip contributions up paths in the rival tree."""
        a &= self.members[self.root]
        size = a.bit_count()
        if size < 2 or a == self.members[self.root]:
            return {}
        observations = Counter()
        while a:
            last = a.bit_length()
            observations.update(self.trails[last])
            a ^= bit(last)
        found = defaultdict(list)
        for n, count in observations.items():
            if count < size and count < self.totals[n]:
                found[self.members[n]].append(n)
        return {b: tuple(chain) for b, chain in found.items()}

    def nearest(self, n, d):
        # Look for the first sibling subtree with any eligible exterior tips.
        check(not self.members[n] & d, "overlap")
        while self.parents[n] and d:
            p = self.parents[n]
            m = self.members[p] ^ self.members[n]
            if m & d:
                return p, m & d
            n = p
        return "", 0


def publication(scope, mapping):
    with gzip.open(Path("site/data") / (scope[0] + ".json.gz"), "rt") as f:
        source = json.load(f)["rows"]
    leaves = [r[2] for r in source if r[2]]
    index = {}
    for i, (j, s) in mapping.items():
        check(leaves[j - 1] == s and s not in index, "tip order")
        index[s] = bit(i)
    tree = Tree(
        (n, source[p][1] if p >= 0 else "", index.get(s, 0)) for p, n, s, *_ in source
    )
    check(tree.members[tree.root].bit_count() == len(mapping), "alignment")
    return tree


def inputs():
    anchor = Tree(
        (r["node"], r["parent"], bit(r["left"]) if r["left"] else 0)
        for r in tab(23, "scaffold")
    )
    cand = {r["node"]: r for r in tab(23, "candidates")}
    base = defaultdict(dict)
    for r in tab(23, "matching"):
        scoped = base[r["peer"], r["policy"]]
        check(int(r["left"]) not in scoped, "alignment duplicated")
        scoped[int(r["left"])] = (int(r["right"]), r["peer_sample"])
    check(
        tuple(len(base[s]) for s in (Z, R, O)) == (8123, 7272, 8179), "original scopes"
    )
    base[F] = {i: (i, f"k4-s{i:05d}") for i in range(1, 20476)}
    check(
        set(cand) == {n for n in anchor.order[1:] if anchor.children[n]},
        "G10 candidates",
    )
    check(
        (len(cand), sum(r["local"] == "1" for r in cand.values())) == (20473, 11963),
        "G10 count",
    )
    revised = {k: dict(v) for k, v in base.items()}
    delta = list(tsv(Path("study/voucher2/matching_delta.tsv")))
    check(
        len(delta) == 2
        and {r["policy"] for r in delta} == {"same_unit", "literal_runs"},
        "delta",
    )
    for r in delta:
        check(
            (r["peer"], r["left"], r["right"], r["peer_sample"])
            == ("nuclear", "4369", "9468", "s31858"),
            "pair",
        )
    for mode in (Z, R, O):
        check(
            4369 not in base[mode] and (9468, "s31858") not in base[mode].values(),
            "duplicate",
        )
        revised[mode][4369] = (9468, "s31858")
    for pairs in (base, revised):
        check(
            pairs[R].items() <= pairs[Z].items() <= pairs[O].items(), "nested alignment"
        )
    return anchor, cand, base, revised


def status(parts):
    a, b, c, d = parts
    if not (a and b and (c or d)):
        return "absent"
    if not c:
        return "changed_sister"
    return "direct" if d else "direct_empty_d"


def g22(anchor, cand, u, v, scope, initial, final, local):
    for n, record in cand.items():
        p = anchor.parents[n]
        a, b = (anchor.members[j] for j in anchor.children[n])
        c = anchor.members[p] ^ anchor.members[n]
        d = v & ~anchor.members[p]
        new = tuple(q & v for q in (a, b, c, d))
        old = tuple(q & u for q in new)
        x, y = status(old), status(new)
        r = role(new, "abcd")
        check(
            r and (x == y or (x, y) == ("absent", "direct")),
            "unexpected original-side change",
        )
        if scope == Z:
            prior = record["paired_kew4"]
            check(
                x == prior
                if x in ("absent", "changed_sister")
                else prior not in ("absent", "changed_sister"),
                n,
            )
        for t, parts, index in ((x, old, initial), (y, new, final)):
            if t == "direct":
                index[key4(parts, True)].append((n, parts))
        local.append((*scope, n, record["local"], x, y, r, *sizes(old), *sizes(new)))


def match(query, index, labels):
    # Return the actual order of the four earlier regions including reversals.
    found = sorted(index.get(key4(query, True), ()))
    for _, parts in found:
        check(sorted(parts) == sorted(query), "fingerprint collision")
    return (
        ",".join(n for n, _ in found),
        ",".join("".join(labels[parts.index(i)] for i in query) for _, parts in found),
    )


def prior_four(n, scope, parts, original):
    if scope not in (Z, R):
        return ""
    ids, orders = match(parts, original[scope], "abcd")
    for branch, order in zip(ids.split(","), orders.split(","), strict=True):
        if n == branch and set(order[:2]) == {"a", "b"}:
            return order
    return ""


def registrations():
    """Derive unique pairs from equality-coded registry fields, retaining whole components."""
    rec = list(tsv(Path("study/voucher2/incidence.tsv.gz")))
    check(len({r["record"] for r in rec}) == len(rec) == 30770, "record count")

    def edges(a, b):
        nodes = defaultdict(lambda: [set(), set()])
        for index, rhs in enumerate((a, b)):
            for entry, keys in rhs.items():
                for k in keys:
                    nodes[k][index].add(entry)
        touches = defaultdict(set)
        for left, right in nodes.values():
            for x in left:
                touches[x].update(right)
            for y in right:
                touches[y].update(left)
        return {
            (x, y)
            for x in a
            if len(touches[x]) == 1
            for y in touches[x]
            if len(touches[y]) == 1
        }

    def sets(field):
        d = defaultdict(dict)
        for r in rec:
            k = r["study"], int(r["tip"]), r["sample"]
            d[r["study"]][k] = frozenset(filter(None, r[field].split(",")))
        return d

    archival = sets("expanded")
    literal = sets("literal")
    check(sum(map(len, archival.values())) == len(rec), "duplicate terminals")
    s = "kew4"
    t = "nuclear"
    raw = {
        (x, y)
        for x, y in edges(literal[s], literal[t])
        if literal[s][x]
        and literal[s][x] == literal[t][y]
        and all(
            z == "run:SRR11109040" or (z[:1] == "r" and z[1:].isdecimal())
            for z in literal[s][x]
        )
    }

    def map_for(pairs):
        return {x[1]: (y[1], y[2]) for x, y in pairs}

    result = []
    for revised in (False, True):
        current = {}
        wide = {}
        if revised:
            restored = []
            for study, items in archival.items():
                for sample, keys in list(items.items()):
                    if "biosample:SAMN13895404" in keys:
                        restored.append(sample[2])
                        items[sample] = literal[study][sample]
            check(
                sorted(restored) == ["k4-s04368", "k4-s04369", "s31858"],
                "unexpected record collision",
            )
        for broad in (True, False):
            near = defaultdict(set)
            for i, p in enumerate(archival):
                for q in list(archival)[i + 1 :]:
                    for x, y in edges(archival[p], archival[q]):
                        if broad or archival[p][x] == archival[q][y]:
                            near[x].add(y)
                            near[y].add(x)
            check(
                all(near[x] | {x} == near[y] | {y} for x in near for y in near[x]),
                "competitors",
            )
            components = {
                frozenset(near[x] | {x}) for rhs in archival.values() for x in rhs
            }
            check(
                len(components) == (21950 if broad else 22006) - int(revised),
                "registry components",
            )
            if broad:
                wide = near
            else:
                check(all(z <= wide[x] for x, z in near.items()), "joint refinement")
            for p in ("nuclear", "chen", "onekp"):
                pairs = {(x, y) for x in archival[s] for y in near[x] if y[0] == p}
                if broad:
                    current[p, "overlap"] = map_for(pairs)
                else:
                    current[p, "same_unit"] = map_for(pairs)
                    if p == t:
                        current[R] = map_for(pairs & raw)
        result.append(current)
    return result


def oldmatrix(stage, old):
    scopes = {p: sum(map(bit, v)) for p, v in old.items()}
    tests = {r["test"]: (r["peer"], r["policy"]) for r in tab(stage, "comparisons")}
    values = {}
    for row in tab(stage, "matrix"):
        t = row["test"]
        check(t not in values, "repeated matrix index")
        side = tests[t]
        x, z, y = (mask(row[k]) for k in LABEL[:3])
        original = scopes[side] & ~(x | y | z)
        if row.get("mode") == "include":
            d = mask(row["d"])
        else:
            d = original & ~mask(row.get("exclude", row.get("d", "")))
        values[t] = side, (x, z, y, d)
    check(len(values) == len(tests), "historical matrix completeness")
    return values


def questions(A, tree, cand, scope, trees=None):
    u = tree.members[tree.root]
    split = set(tree.members.values())
    crosses = {}
    for n, r in cand.items():
        inside = A.members[n] & u
        use = r["local"] == "1"
        if not use and scope != O:
            continue
        overlaps = tree.crosses(inside)
        if scope == O:
            kind = (
                "unassessed"
                if inside.bit_count() < 2 or inside == u
                else "shared"
                if inside in split
                else "conflict"
                if overlaps
                else "compatible"
            )
            trees[n] = kind
        if not use:
            continue
        for outside, chain in overlaps.items():
            crosses[n, chain[0]] = chain, partition(inside, outside, u)
    return crosses


def branch_changes(scope, before, after):
    check(before.keys() == after.keys(), f"G23 changed tests {scope}")
    for k, (chain, old) in before.items():
        new = after[k]
        check(new[0] == chain, "projected chain")
        tag = effect(old, new[1])
        check(tag == ("d" if scope[0] == "nuclear" else ""), "unexpected G23 change")


def effect(old, new):
    check(
        all(not v & ~w and not (v ^ w) & ~EXTRA for v, w in zip(old, new, strict=True)),
        "unexpected larger change",
    )
    return role(tuple(i ^ j for i, j in zip(old, new, strict=True)))


def nearby(A, B, node, branches, u, v, full):
    # u = aligned universe, v = full universe of K4 for G24 only
    branch = branches[0]
    x, z, y, d = partition(A.members[node], B.members[branch], u)
    ia, aa = A.nearest(node, d)
    ib, bb = B.nearest(branch, d)
    if full:
        all_d = v & ~(A.members[node] | B.members[branch])
        akey, a = A.nearest(node, all_d)
        bkey, b = B.nearest(branch, all_d)
        a &= u
        b &= u
    else:
        akey, bkey, a, b = ia, ib, aa, bb
        for other in branches:
            check(
                B.members[other] == B.members[branch]
                and B.nearest(other, d) == (ib, bb),
                "chain",
            )
    check((not a or a == aa) and (not b or b == bb), "ancestor stability")
    return (akey, bkey, ia, ib), (x, z, y), (d, a, b, a & b, aa, bb)


def change_rows(
    scope, origin, node, branches, base, old, new, lookup, matrix, reused, seen
):
    ancestors, xyz, de = old
    ancestors2, xyz2, dp = new
    check(ancestors == ancestors2, "change of ancestor")
    oldkey = origin, node, branches[0], *scope
    hist = lookup.pop(oldkey)
    check(hist["projected"] == ",".join(branches) and hist["test"] == base, "context")
    check(tuple(hist[k] for k in FIELDS) == ancestors, "ancestor IDs")
    edits = []
    for name, d1, d2 in zip(ROLES, de, dp, strict=True):
        test = hist[name]
        old4 = (*xyz, d1)
        new4 = (*xyz2, d2)
        check(matrix[test] == (scope, old4), "history " + test)
        tag = effect(old4, new4)
        edits.append(tag)
        before, after = key4(old4), key4(new4)
        check(
            (scope, after) not in seen or seen[scope, after] == test,
            "queries unexpectedly merged",
        )
        seen[scope, after] = test
        row = (test, *scope, before, after, tag, int(all(old4)), int(all(new4)))
        if test in reused:
            check(reused[test][:-1] == row, "query split")
        else:
            check(projected_id(scope, old4) == test, "original G25 reference")
            ref = projected_id(scope, new4) if tag else test
            reused[test] = (*row, ref)
    return (
        origin,
        node,
        branches[0],
        *scope,
        base,
        *ancestors,
        *edits,
        int(bool(edits[1] or edits[2])),
        int(bool(de[1] and de[2])),
        int(bool(dp[1] and dp[2])),
        *(hist[k] for k in ROLES),
    )


def scope_audit():
    A, cand, base, revised = inputs()
    for expected, measured in zip((base, revised), registrations(), strict=True):
        check(
            {k: v for k, v in expected.items() if k != F} == measured,
            "registry mismatch",
        )
    old23 = {
        (r["peer"], r["policy"], r["node"], r["branch"], r["kind"]): r
        for r in tab(23, "comparisons")
    }
    old24 = {
        (r["node"], r["branch"], r["peer"], r["policy"]): r
        for r in tab(24, "projections")
    }
    old25 = {
        (r["origin"], r["node"], r["branch"], r["peer"], r["policy"]): r
        for r in tab(25, "contexts")
    }
    m23, m24, m25 = (oldmatrix(stage, base) for stage in (23, 24, 25))
    first22, rev22, history23, rev23 = (
        defaultdict(lambda: defaultdict(list)) for _ in range(4)
    )
    known_reuse = {r["test"]: r["prior"] for r in tab(24, "comparisons")}
    rec = defaultdict(list)
    used, seen = {}, {}
    for scope in (*MAIN, O, ("chen", "overlap"), ("onekp", "overlap")):
        rec["registration"].append(
            (
                *scope,
                len(base[scope]),
                len(revised[scope]),
                ",".join(
                    str(i) for i in sorted(revised[scope].keys() - base[scope].keys())
                ),
            )
        )
        old_tree = publication(scope, base[scope])
        new_tree = (
            publication(scope, revised[scope]) if scope[0] == "nuclear" else old_tree
        )
        u = old_tree.members[old_tree.root]
        v = new_tree.members[new_tree.root]
        if scope in (Z, R):
            direct = []
            g22(A, cand, u, v, scope, first22[scope], rev22[scope], direct)
            rec["g22"].extend(direct)
            for row in direct:
                if row[4] == row[5]:
                    continue
                n = row[2]
                p = A.parents[n]
                groups = (
                    *(A.members[c] for c in A.children[n]),
                    A.members[p] ^ A.members[n],
                )
                for label, area in zip("abc", groups, strict=True):
                    for i, (j, s) in revised[scope].items():
                        if bit(i) & area:
                            rec["restored"].append(
                                (*scope, n, label, i, j, s, int(i in base[scope]))
                            )
        tx, ty = {}, {}
        before = questions(A, old_tree, cand, scope, tx)
        after = questions(A, new_tree, cand, scope, ty)
        branch_changes(scope, before, after)
        if scope == O:
            for n, s1 in tx.items():
                check(s1 == cand[n]["tree_nuclear"], "old G22 publication")
                if s1 != ty[n]:
                    rec["tree"].append((n, cand[n]["local"], s1, ty[n]))
        for (n, b), (chain, regions) in before.items():
            row = old23.pop((*scope, n, b, "all"))
            test = row["test"]
            check(
                m23[test] == (scope, regions) and row["projected"] == ",".join(chain),
                "G23 old",
            )
            new = after[n, b][1]
            check(not missing(new), "new missing G23 D")
            original_order = prior_four(n, scope, regions, first22)
            revised_order = prior_four(n, scope, new, rev22)
            rec["g23"].append(
                (
                    test,
                    *scope,
                    n,
                    b,
                    row["projected"],
                    "all",
                    effect(regions, new),
                    *sizes(new),
                    key4(new),
                    original_order,
                    revised_order,
                )
            )
            fixed = old23.pop((*scope, n, b, "three"), None)
            if fixed:
                code = fixed["test"]
                _, (x, z, y, d) = m23[code]
                check(
                    fixed["projected"] == row["projected"]
                    and fixed["witness"] in chain
                    and all(
                        j.bit_count() == 1 and j & i for i, j in zip(new, (x, z, y))
                    )
                    and d == regions[3],
                    "fixed witness",
                )
                now = (x, z, y, new[3])
                rec["g23"].append(
                    (
                        code,
                        *scope,
                        n,
                        b,
                        fixed["projected"],
                        "three",
                        effect((x, z, y, d), now),
                        *sizes(now),
                        key4(now),
                        "",
                        "",
                    )
                )
            if scope in MAIN:
                history23[scope][key4(regions, True)].append((test, regions))
                rev23[scope][key4(new, True)].append((test, new))
                near1 = nearby(A, old_tree, n, chain, u, u, False)
                near2 = nearby(A, new_tree, n, chain, v, v, False)
                rec["g25"].append(
                    change_rows(
                        scope,
                        "g23",
                        n,
                        chain,
                        test,
                        near1,
                        near2,
                        old25,
                        m25,
                        used,
                        seen,
                    )
                )
    check(not old23, "lost G23 cases")
    K = publication(F, base[F])
    full = A.members[A.root]
    forced = questions(A, K, cand, F)
    check(
        set(forced) == {(r["node"], r["branch"]) for r in tab(24, "crossings")},
        "K4 crossings",
    )
    fullmaps = [
        (scope, sum(map(bit, base[scope])), sum(map(bit, revised[scope])))
        for scope in ALL
    ]
    already = {}
    for (n, b), (chain, original) in forced.items():
        check(chain == (b,), "unexpected full chain")
        for scope, u, v in fullmaps:
            old = tuple(i & u for i in original)
            new = tuple(i & v for i in original)
            diff = effect(old, new)
            r = old24.pop((n, b, *scope))
            check(missing(old) == r["missing"] == missing(new), "G24 projection state")
            check(tuple(int(r[k]) for k in LABEL) == sizes(old), "G24 sizes")
            ref = r["test"]
            links = ("",) * 8
            check(bool(ref) == (not missing(new)), "G24 test eligibility")
            if ref:
                check(m24[ref] == (scope, old), "G24 old matrix")
                check(not missing(new), "missing G24 region")
                if scope in (Z, R):
                    orig = match(old, history23[scope], "xzyd")
                    check(
                        sorted(orig[0].split(","))
                        == sorted(known_reuse[ref].split(",")),
                        "G24 prior links",
                    )
                    links = (
                        *match(old, first22[scope], "abcd"),
                        *match(new, rev22[scope], "abcd"),
                        *orig,
                        *match(new, rev23[scope], "xzyd"),
                    )
                prev = nearby(A, K, n, chain, u, full, True)
                now = nearby(A, K, n, chain, v, full, True)
                rec["g25"].append(
                    change_rows(
                        scope, "g24", n, chain, ref, prev, now, old25, m25, used, seen
                    )
                )
                check(
                    already.setdefault(ref, (scope, key4(new))) == (scope, key4(new)),
                    "G24 source split",
                )
            rec["g24"].append(
                (
                    n,
                    b,
                    *scope,
                    r["missing"],
                    ref,
                    diff,
                    *sizes(new),
                    key4(new),
                    *links,
                    key4(new, True),
                )
            )
    check(not old24 and not old25, "lost contexts")
    check(
        set(already) == set(m24) and len(set(already.values())) == len(m24),
        "G24 lost tests",
    )
    check(used.keys() == m25.keys(), "G25 unavailable tests")
    rec["queries"] = list(used.values())
    check(
        len({row[-1] for row in used.values()}) == len(used), "G25 identifier collision"
    )
    return rec


COLUMNS = {
    "registration": "peer policy old_count new_count added_left",
    "g22": "peer policy node local before after added_side a0 b0 c0 d0 a1 b1 c1 d1",
    "restored": "peer policy node side left right peer_sample prior_member",
    "tree": "node local before after",
    "g23": "prior_test peer policy node branch projected kind added_side x z y d scope_sha g22_order0 g22_order1",
    "g24": "node branch peer policy missing prior_test added_side x z y d scope_sha g22_nodes0 g22_order0 g22_nodes1 g22_order1 g23_tests0 g23_order0 g23_tests1 g23_order1 unordered_sha",
    "g25": "origin node branch peer policy prior_test ancestor_a ancestor_b fresh_ancestor_a fresh_ancestor_b base a b common fresh_a fresh_b changed_main both_nonempty_before both_nonempty_after prior_base prior_a prior_b prior_common prior_fresh_a prior_fresh_b",
    "queries": "prior_g25 peer policy old_sha new_sha added_side old_complete new_complete projected_g25",
}


def records(data, key):
    cols = COLUMNS[key].split()
    return [dict(zip(cols, r, strict=True)) for r in sorted(data[key])]


def tabulate(key, rows):
    out = io.StringIO()
    w = csv.DictWriter(
        out, fieldnames=COLUMNS[key].split(), delimiter="\t", lineterminator="\n"
    )
    w.writeheader()
    w.writerows(rows)
    return out.getvalue().encode("utf8")


def tally(table):
    """Report membership counts at each denominator. No locus-level decisions."""
    result = {}
    settings = [Z[1], R[1]]
    for policy in settings:
        original = [r for r in table["g22"] if r["policy"] == policy]
        direct = [r for r in original if r["after"] == "direct"]
        all23 = [
            r for r in table["g23"] if r["peer"] == "nuclear" and r["policy"] == policy
        ]
        main23 = [r for r in all23 if r["kind"] == "all"]
        full24 = [
            r
            for r in table["g24"]
            if r["peer"] == "nuclear" and r["policy"] == policy and r["prior_test"]
        ]
        subset25 = [
            r for r in table["g25"] if r["peer"] == "nuclear" and r["policy"] == policy
        ]
        main25 = [r for r in subset25 if r["changed_main"]]
        near = {r["prior_" + name] for r in main25 for name in ("a", "b") if r[name]}
        changed = [
            r for r in table["queries"] if r["policy"] == policy and r["added_side"]
        ]
        projected = {r["prior_test"]: r for r in full24}
        details = projected.values()
        check(all(r["g22_order0"] == r["g22_order1"] for r in main23), "G23 reuse")
        check(
            all(
                r[k + "0"] == r[k + "1"]
                for r in full24
                for k in ("g22_nodes", "g22_order", "g23_tests", "g23_order")
            ),
            "G24 reuse",
        )
        check(
            all(r["old_complete"] == r["new_complete"] for r in changed),
            "changed eligibility",
        )
        check(
            all(
                r["both_nonempty_before"] == r["both_nonempty_after"] for r in subset25
            ),
            "new neighbour",
        )
        ids22 = {k for k, r in projected.items() if r["g22_nodes1"]}
        ids23 = {k for k, r in projected.items() if r["g23_tests1"]}
        result[policy] = {
            "g22_before": Counter(r["before"] for r in original),
            "g22_after": Counter(r["after"] for r in original),
            "g22_direct_added": Counter(r["added_side"] for r in direct),
            "g22_direct_local": sum(r["local"] == "1" for r in direct),
            "g23_contexts": len(main23),
            "g23_projected_branches": sum(
                len(r["projected"].split(",")) for r in main23
            ),
            "g23_prior_g22": sum(bool(r["g22_order1"]) for r in main23),
            "g23_three": len(all23) - len(main23),
            "g24_contexts": len(full24),
            "g24_added": Counter(r["added_side"] for r in full24),
            "g24_queries": len(projected),
            "g24_regions": len({r["unordered_sha"] for r in details}),
            "g24_prior_g22": len(ids22),
            "g24_prior_g23": len(ids23),
            "g24_prior_both": len(ids22 & ids23),
            "g24_prior_g23_links": sum(
                len(projected[k]["g23_tests1"].split(",")) for k in ids23
            ),
            "g25_contexts": len(subset25),
            "g25_missing_neighbour": sum(
                not r["both_nonempty_after"] for r in subset25
            ),
            "g25_changed_main_contexts": len(main25),
            "g25_changed_main_by_node": Counter(r["node"] for r in main25),
            "g25_changed_main_queries": len(near),
            "g25_changed_main_complete": sum(
                r["new_complete"] for r in changed if r["prior_g25"] in near
            ),
            "g25_changed_queries": len(changed),
            "g25_changed_by_side": Counter(r["added_side"] for r in changed),
            "g25_changed_complete": sum(r["new_complete"] for r in changed),
        }
    return result


def run():
    parser = argparse.ArgumentParser(description=__doc__)
    choose = parser.add_mutually_exclusive_group()
    choose.add_argument("--out", type=Path, help="write ledgers to a new directory")
    choose.add_argument(
        "--verify", action="store_true", help="check the included ledgers (default)"
    )
    parser.add_argument("--node", help="also print records for one G10 candidate")
    args = parser.parse_args()
    data = scope_audit()
    check(data.keys() == COLUMNS.keys(), "output coverage")
    if args.node:
        check(any(r[2] == args.node for r in data["g22"]), "unknown candidate")
    if args.out:
        args.out.mkdir(parents=True, exist_ok=False)
    tables = {key: records(data, key) for key in COLUMNS}
    for key, columns in COLUMNS.items():
        rows = tables[key]
        payload = tabulate(key, rows)
        file = key + ".tsv.gz"
        if args.out:
            (args.out / file).write_bytes(gzip.compress(payload, mtime=0))
        else:
            check(
                gzip.decompress((HERE / "ledgers" / file).read_bytes()) == payload, file
            )
        print(file, len(rows), sha256(payload).hexdigest())
        if args.node and "node" in columns.split():
            visible = [r for r in rows if r["node"] == args.node]
            if visible:
                print(tabulate(key, visible).decode("utf8"), end="")

    counts = tally(tables)
    if args.out:
        (args.out / "summary.json").write_text(
            json.dumps(counts, sort_keys=True, indent=2) + "\n", encoding="utf8"
        )
    else:
        check(
            counts
            == json.loads((HERE / "ledgers/summary.json").read_text(encoding="utf8")),
            "count comparison",
        )


if __name__ == "__main__":
    run()
