"""Independent checks of G11 archived neighbourhoods, denominators and gates.
Run python3 -IB g11_checks.py --g11 /path/to/G11 from the project root.
"""

import argparse
import gzip
import json
import math
import re
import sys
from collections import Counter, defaultdict
from hashlib import sha256
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent.resolve()))
from membership import Topology, require, rows

ALL = (1 << 20475) - 1
B = 2560


def h(mask):
    return sha256(mask.to_bytes(B, "little")).hexdigest()


def arm_id(arms):
    return sha256(b"".join(m.to_bytes(B, "little") for m in arms)).hexdigest()


def parse(path, want=()):
    """Stack parser. Children ordered by minimum index within the full boundary."""
    text = path.read_text().strip()
    require(re.fullmatch(r"[x0-9(),]+;", text), "Newick symbols")
    stack = [[]]
    saved = {}
    selected = {}
    crown = 0
    for token in re.findall(r"\(|\)|x[0-9]+", text):
        if token == "(":
            stack.append([])
        elif token == ")":
            point = stack.pop()
            (a, la), (b, lb) = sorted(point, key=lambda v: v[0] & -v[0])
            require(not a & b, "overlapping descendants")
            mask = a | b
            stack[-1].append((mask, (a, b)))
            if mask == ALL:
                crown += 1
            if mask & ALL == mask:
                for x, c, y in ((a, la, b), (b, lb, a)):
                    if not c:
                        continue
                    arms = (*c, y)
                    key = h(x)
                    value = arm_id(arms)
                    require(key not in saved, "duplicate clade")
                    saved[key] = value
                    if key in want:
                        selected[key] = arms
        else:
            stack[-1].append((1 << (int(token[1:]) - 1), None))
    require(
        len(stack) == 1
        and len(stack[0]) == 1
        and stack[0][0][0] in {(1 << 20485) - 1, (1 << 20476) - 1}
        and crown == 1
        and len(saved) == 20473,
        "missing boundary or external records",
    )
    return saved, selected


def fit_path(g, kind):
    return g / "crown" / kind / {"full": "step2", "half0": "step4", "half1": "step2"}[kind]


def all_variants(g, kind):
    f = fit_path(g, kind)
    n = int(json.loads((f / "summary.json").read_text())["ties"])
    files = [f / "solution.nwk"] + [f / f"alternative-{i}.nwk" for i in range(1, n)]
    require(set(f.glob("*.nwk")) == set(files), "unexpected or missing tied optimum")
    return files


def each_counts(text):
    for field in text.split(";"):
        vals = tuple(int(v) for v in field.split(","))
        n = math.prod(vals[:4])
        require(sum(vals[4:]) == n, "invalid denominator")
        yield (n, *vals[4:])


def check_keys(path):
    return {r["node"]: r for r in rows(path)}


def mask_of(positions):
    return sum(1 << (int(s[4:]) - 1) for s in positions)


def to_armids(t, k):
    a, b = t.children[k]
    (c,) = set(t.children[t.parent[k]]) - {k}
    return tuple(mask_of(t.members[v]) for v in (a, b, c))


def inspect_starts(g, m):
    base = Topology(g / "scores/candidate.tsv.gz")
    masks = {k: mask_of(base.members[k]) for k in m}
    labels = {k: h(v) for k, v in masks.items()}
    require(all(m[k]["split"] == q for k, q in labels.items()), "node identity")
    full = {v: arm_id(to_armids(base, k)) for k, v in labels.items()}
    canonical, others = all_variants(g, "full")[0], all_variants(g, "full")[1:]
    require(full == parse(canonical)[0], "full fit mismatch")
    reference = ["guided", "average", "nj", "search", "internal"]
    alternate = [p.stem for p in others]
    summaries = defaultdict(dict)
    for r in rows(g / "scores/starts.tsv.gz"):
        start = r["start"]
        k = r["node"]
        a = summaries[start]
        require(k not in a, "duplicate branch-start pair")
        a[k] = (r["arms_sha256"], r["strict_after_any_one"], r["edge"])
    require(set(summaries) == set(reference + alternate), "unexpected start")
    for name in reference + alternate:
        if name in reference:
            p = g / "rooting" / name
            info = json.loads((p / "summary.json").read_text())
            require(info["root"] == [1], "new or tied selected roots")
            chosen = p / "reference.nwk"
            i = reference.index(name)
        else:
            chosen = others[alternate.index(name)]
            i = alternate.index(name)
        seen, _ = parse(chosen)
        check = summaries.pop(name)
        require(set(check) == set(m), "incomplete starts")
        for k, q in labels.items():
            arm, passed, present = check[k]
            flag = "-" if q not in seen else "P" if passed == "1" else "W"
            title = "endpoints" if name in reference else "ties"
            require(
                seen.get(q, "") == arm and (q in seen) == bool(present) and m[k][title][i] == flag,
                ("neighbourhood", name, k),
            )
    broken = defaultdict(set)
    for p in [canonical, *others]:
        f = g / "rooting" / p.stem
        groups = parse(p)[0] if p != canonical else full
        require(groups == parse(f / "reference.nwk")[0], "wrong orientation")
        meta = json.loads((f / "summary.json").read_text())
        options = set(meta["root"] + meta["normalized"] + meta["halves"][0] + meta["halves"][1])
        for r in rows(f / "individual.tsv"):
            for c in ("best", "normalized", "without"):
                options.update(map(int, r[c].split(",")))
        for r in rows(f / "omissions.tsv"):
            options.update(map(int, r["best_without"].split(",")))
        roots = {
            int(r["root"]): sum(1 << (int(i) - 1) for i in r["terminals"].split(","))
            for r in rows(f / "positions.tsv")
        }
        require(set(roots) == options, "untested root choice")
        for k, mask in masks.items():
            if labels[k] not in groups:
                broken[k].add(p.stem + "@absent")
                continue
            # A rooted group survives if the entire complement remains in
            # one of the two root partitions, or root is above the clade.
            for edge, side in roots.items():
                if any(
                    0 < arm.bit_count() < mask.bit_count() and not (arm & ~mask)
                    for arm in (side, ALL ^ side)
                ):
                    broken[k].add(p.stem + "@" + str(edge))
    for k, r in m.items():
        require(set(filter(None, r["broken"].split(","))) == broken.get(k, set()), ("root", k))
    print(
        "Full tree, five starts, two alternative fits and three root surveys match.",
        len(broken),
        "excluded.",
    )


def check_denoms(g):
    panel = {}
    with gzip.open("data/loci/topologies.tsv.gz", "rb") as f:
        next(f)
        for row in f:
            label, tree = row.strip().split(b"\t")
            n = tree.count(b",") + 1
            require(tree.count(b"(") == tree.count(b")") == n - 2, "not fully resolved")
            require(label.decode() not in panel, "duplicate locus")
            panel[label.decode()] = math.comb(n, 4)
    require(len(panel) == 353, "missing loci")
    table = {r["locus"]: r for r in rows("study/g11/heldout.tsv")}
    require(panel.keys() == table.keys(), "unexpected held-out labels")
    total = sum(panel.values())
    pooled = 0
    optimistic = 0
    absolute = 0
    for fold in (0, 1):
        loci = list(panel)[1 - fold :: 2]
        old = list(rows(f"data/crossfit/group{fold}-heldout.tsv"))
        new = list(rows(g / f"heldout/{fold}/heldout.tsv"))
        training = [v["locus"] for v in rows(fit_path(g, "half" + str(fold)) / "scores.tsv")]
        require(
            training == list(panel)[fold::2] and len(old) == len(new) == len(loci), "fold assignment"
        )
        delta = []
        for locus, a, b in zip(loci, old, new, strict=True):
            r = table[locus]
            require(
                locus == a["locus"] == b["locus"]
                and a["total"] == b["total"] == str(panel[locus]) == r["total"]
                and r["training_fold"] == str(fold)
                and r["g10"] == a["shared"]
                and r["g11"] == b["shared"],
                "held-out correspondence",
            )
            delta.append(int(r["g11"]) - int(r["g10"]))
        pooled += sum(delta)
        absolute += sum(map(abs, delta))
        offered = [int(v["heldout"]) for v in rows(g / f"heldout/{fold}/solutions.tsv")]
        optimistic += max(offered) - sum(int(r["shared"]) for r in old)
    print(
        "Held-out denominator",
        total,
        "delta",
        pooled,
        "upper delta among tied optima",
        optimistic,
        "absolute score changes",
        absolute,
    )


def check_halves(g, fold, m):
    p = g / f"heldout/{fold}"
    solutions = all_variants(g, "half" + str(fold))
    variants = Counter()
    neighbours = defaultdict(set)
    for tree, record in zip(solutions, rows(p / "solutions.tsv"), strict=True):
        require(sha256(tree.read_bytes()).hexdigest() == record["tree"], "wrong optimum")
        observed, _ = parse(tree)
        variants.update(observed.keys())
        for s, arm in observed.items():
            neighbours[s].add(arm)
    conditions = defaultdict(list)
    for r in rows(p / "edges.tsv.gz"):
        q = r["split_sha256"]
        a = r["arms_sha256"]
        require(
            int(r["found"]) == variants[q] and int(r["neighbourhoods"]) == len(neighbours[q]),
            "tie count",
        )
        ok = True
        for name in ("train", "test"):
            prefix = name + "_"
            aa, ab, bb = (int(r[prefix + "quartets_" + end]) for end in ("ab", "ac", "bc"))
            valid = (
                int(r[prefix + "decisive"]) >= 2
                and r[prefix + "strict_after_any_one"] == "1"
                and aa > max(ab, bb)
            )
            ok = ok and valid
        require(ok == bool(int(r["passes"])) and a in neighbours[q], ("tie neighbourhood", q))
        conditions[q].append((a, ok, bool(int(r["passes_all"]))))
    require(set(conditions) == set(variants), "unreported tied group")
    state = {}
    for q, cases in conditions.items():
        require(
            {a for a, ok, combined in cases} == neighbours[q] and len(cases) == len(neighbours[q]),
            "omitted incident sides",
        )
        state[q] = (
            "incomplete"
            if variants[q] != len(solutions)
            else "pass"
            if all(ok for _, ok, _ in cases)
            else "weak"
        )
        require(all(v == (state[q] == "pass") for _, _, v in cases), "inconsistent training result")
    for r in m.values():
        require(state.get(r["split"], "absent") == r["train" + str(fold)], "failed crosswalk")
    print(
        "Training fold",
        fold,
        len(solutions),
        "fits,",
        len(state),
        "memberships,",
        sum(map(len, neighbours.values())),
        "neighbourhoods,",
        dict(Counter(state.values())),
    )
    return state


def main(g):
    m = check_keys("study/g11/measurements.tsv.gz")
    inspect_starts(g, m)
    check_denoms(g)
    a, b = [check_halves(g, i, m) for i in range(2)]
    print(
        "Half intersection",
        len(a.keys() & b.keys()),
        "robust in both",
        sum(a[k] == b[k] == "pass" for k in a.keys() & b.keys()),
    )
    omit = check_keys(g / "omissions/branches.tsv.gz")
    actual = check_keys("study/g11/decisions.tsv.gz")
    counts = Counter()
    for k, r in m.items():
        rec = omit[k]
        fixed = (
            "-" not in r["ties"]
            and rec["loo"] == "F" * 353
            and rec["halves"] == "FF"
            and rec["tenths"] == "F" * 10
        )
        local = r["local"] == "1" and r["ties"] + r["endpoints"] == "P" * 7
        stable = not r["broken"]
        held = a.get(r["split"]) == b.get(r["split"]) == "pass"
        groups = [("z24", "z24retained", "z24cut", "z24raw"), ("chen", "chen50"), ("onekp", "onekpraw")]
        opposite = any({r[col] for col in group} in ({"ac"}, {"bc"}) for group in groups)
        crossed = any(r["tree_" + col] == "conflict" for col in ("nuclear", "chen", "onekp"))
        passed = True
        for c, valid in zip(
            ("fixed", "neighbourhood", "oriented", "held_out", "locus_review", "original_rule"),
            (fixed, local, stable, held, not opposite, not crossed),
            strict=True,
        ):
            passed = passed and valid
            require(passed == bool(int(actual[k][c])), ("decision", k, c))
            counts[c] += passed
    print("Cumulative", dict(counts))


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--g11", type=Path, required=True)
    main(p.parse_args().g11)
