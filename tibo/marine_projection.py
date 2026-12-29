"""G65. Display of plastid triples in two G62 polytomies. No topology inferred from states."""

import argparse
import gzip
import json
from collections import Counter, defaultdict
from functools import cache, lru_cache
from hashlib import sha256
from itertools import combinations, product
from pathlib import Path

from . import ROOT
from .placement_dp import combine, terminal, transmit, winners
from .placement_input import products
from .resolution_count import resolutions
from .systematics import DATA, dump, ensure, rows, tsv

HOME = ROOT / "study/g65"
A, B = "i10-n00092", "i10-n00114"
R = (1, 1)
SOURCES = ("p21", "li23")


def extract():
    for name, root, tree, samples in (
        (
            "p21",
            "p21-00431",
            DATA / "genetic/plastid.tsv.gz",
            DATA / "genetic/plastid_samples.tsv.gz",
        ),
        ("li23", "li23-n21-32", DATA / "li23/tree.tsv", DATA / "li23/materials.tsv"),
    ):
        tips = {r["sample"]: r for r in rows(samples)}
        seen = set()
        for r in rows(tree):
            if r["id"] != root and r["parent"] not in seen:
                continue
            seen.add(r["id"])
            m = tips.get(r["sample"], {})
            yield dict(
                source=name,
                node=r["id"],
                parent="" if r["id"] == root else r["parent"],
                sample=r["sample"],
                scientific_name=m.get("scientific_name", ""),
                code=m.get("code", m.get("accession", "")),
                table_row=m.get("table_row", m.get("s1_row", "")),
                **{
                    f: r.get(f, "")
                    for f in ("BP", "bs_unpart", "pp_unpart", "bs_part", "pp_part", "support_basis")
                },
            )
        ensure(len(seen) == (19 if name == "p21" else 23), "incomplete source")


def coding(chen):
    if chen is not None:
        from study.marine_inputs.inputs import coding as recode
        from study.marine_inputs.inputs import load

        body = tsv(recode(load(ROOT, chen), "g27")).encode()
    else:
        body = (DATA / "registrations/marine/forward-balanced/coding.tsv").read_bytes()
    digest = json.loads((ROOT / "study/marine_inputs/summary.json").read_bytes())["full"][
        "coding_sha256"
    ]["g27"]
    ensure(sha256(body).hexdigest() == digest, "G27 coding digest")
    import csv

    return {
        r["unit"]: int(r["state"])
        for r in csv.DictReader(body.decode().splitlines(), delimiter="\t")
        if r["field"] == "marine" and r["scope"] == "all"
    }


def frame(obs):
    (space,) = (s for (p, l, _), _, s, _ in products() if p == "g40" and l == "strict")
    ensure(
        len(obs) == 137 and sum(obs.values()) == 28 and obs.keys() <= space.check(), "native scope"
    )
    direct = {
        **space.anchors,
        **{u: space.options[b][0] for b, us in space.blocks.items() for u in us},
    }

    def owner(p, n):
        while p and p != n and space.parent[p] != n:
            p = space.parent[p]
        return p

    groups = {}
    for n in (A, B):
        for opts in space.options.values():
            ensure(
                len({owner(p, n) for p in opts}) == 1 and (len(opts) == 1 or n not in opts),
                "mobile child",
            )
        units = defaultdict(set)
        for u, p in direct.items():
            c = owner(p, n)
            if c:
                units[u if c == n else c].add(u)
        groups[n] = dict(sorted(units.items()))
    ensure(
        len(groups[A]) == 8
        and len(groups[B]) == 11
        and groups[A][B] == set().union(*groups[B].values()),
        "local arity",
    )
    states = {}
    for n, cs in groups.items():
        for c, us in cs.items():
            if c != B:
                (states[c],) = {obs[u] for u in us if u in obs}
    # The only positives outside A must be a single permanent clade.
    outside = "i10-n00208"
    ensure(
        all(len({bool(owner(p, outside)) for p in opts}) == 1 for opts in space.options.values()),
        "mobile exterior",
    )
    rest = {u for u, v in obs.items() if v and not owner(direct[u], A)}
    ensure(
        rest == {u for u, p in direct.items() if owner(p, outside)} and len(rest) == 6, "exterior"
    )
    names = defaultdict(set)
    with gzip.open(ROOT / "site/data/catalog.json.gz", "rt") as f:
        for r in json.load(f)["rows"]:
            if r[2] in direct:
                names[r[2]].add(r[4])
    return groups, states, names


def project(groups, names, tree):
    for src in SOURCES:
        parent = {r["node"]: r["parent"] for r in tree if r["source"] == src}
        paths = {}
        for r in tree:
            if r["source"] != src or not r["sample"]:
                continue
            p = r["node"]
            path = []
            while p:
                ensure(p not in path, "cycle")
                path.append(p)
                p = parent[p]
            paths[r["sample"]] = path
        for n, cs in groups.items():
            matches = {
                s: sorted((c, u) for c, us in cs.items() for u in us if name in names[u])
                for s, name in (
                    (r["sample"], r["scientific_name"])
                    for r in tree
                    if r["source"] == src and r["sample"]
                )
            }
            for samples in combinations(matches, 3):
                for mapped in product(*(matches[s] for s in samples)):
                    if len({c for c, u in mapped}) != 3:
                        continue
                    close = []
                    for i, j, k in ((0, 1, 2), (0, 2, 1), (1, 2, 0)):
                        x, y, z = (samples[t] for t in (i, j, k))
                        m = next(a for a in paths[x] if a in paths[y])
                        if m not in paths[z]:
                            close.append((i, j, k, m))
                    ((i, j, k, m),) = close
                    d = {"source": src, "node": n, "support_node": m}
                    for t, slot in zip((i, j, k), "xyz"):
                        d["sample_" + slot] = samples[t]
                        d["child_" + slot], d["unit_" + slot] = mapped[t]
                    yield d


@lru_cache(maxsize=128)
def count(tips, triples):
    """Return stem message histogram. Each split must preserve every still-active triple."""
    labels = {name: 1 << i for i, (name, _) in enumerate(tips)}
    rules = [(labels[x] | labels[y], labels[z]) for x, y, z in triples]

    @cache
    def visit(mask):
        if mask.bit_count() == 1:
            return Counter(dict(tips[mask.bit_length() - 1][1]))
        active = [pair for pair, out in rules if mask & out and mask & pair == pair]
        hist = Counter()
        left = (mask - 1) & mask
        while left > mask ^ left:
            if all(left & pair in (0, pair) for pair in active):
                for x, n in visit(left).items():
                    for y, m in visit(mask ^ left).items():
                        hist[transmit(combine(x, y), R)] += n * m
            left = (left - 1) & mask
        return hist

    result = visit((1 << len(tips)) - 1)
    visit.cache_clear()
    return result


def distribution(groups, states, rules):
    sub = {}
    for node in (B, A):
        tips = tuple(
            (c, tuple(sub.items()) if c == B else ((terminal([states[c]], R), 1),))
            for c in groups[node]
        )
        sub = count(tips, tuple(sorted(rules[node])))
    hist = Counter()
    for msg, n in sub.items():
        score, vec = winners(msg, "0", R)
        hist[score + 1, "|".join(f"0,{g + 1},{l}" for _, g, l in vec)] += n
    return hist


def options(triples):
    yield "free", []
    for name in (*SOURCES, "joint"):
        rows_ = [d for d in triples if name == "joint" or d["source"] == name]
        yield name, rows_
        for n in (A, B):
            yield name + "_" + n, [d for d in rows_ if d["node"] == n]
        reps = defaultdict(set)
        for d in rows_:
            for a in "xyz":
                reps[d["sample_" + a]].add(d["unit_" + a])
        amb = {s: sorted(us) for s, us in sorted(reps.items()) if len(us) > 1}
        for choice in product(*amb.values()):
            bind = dict(zip(amb, choice))
            yield (
                name + "." + ",".join(s + "=" + u for s, u in bind.items()),
                [
                    d
                    for d in rows_
                    if all(
                        bind.get(d["sample_" + a], d["unit_" + a]) == d["unit_" + a] for a in "xyz"
                    )
                ],
            )


def run(chen, original=False):
    tree = list(rows(HOME / "plastid.tsv"))
    if original:
        ensure(tsv(extract()) == tsv(tree), "different source excerpt")
    groups, states, names = frame(coding(chen))
    triples = list(project(groups, names, tree))
    old = {
        (int(r["score"]), r["optima"]): r
        for r in rows(ROOT / "study/g62/results/spectrum.tsv.gz")
        if (r["panel"], r["layer"], r["representative"], r["treatment"], r["root"], r["cost"])
        == ("g40", "strict", "", "native", "0", "1:1")
    }
    total = resolutions(8) * resolutions(11)
    multipliers = {k: sum(int(r[k]) for r in old.values()) // total for k in ("pairs", "trees")}
    summary = []
    spectrum = []
    for case, selection in options(triples):
        rules = defaultdict(set)
        for d in selection:
            x, y, z = (d["child_" + a] for a in "xyz")
            rules[d["node"]].add((*sorted((x, y)), z))
        hist = distribution(groups, states, rules)
        if case == "free":
            ensure(
                sum(hist.values()) == total
                and len(old) == 18
                and hist.keys() == old.keys()
                and all(
                    int(r[f]) == m * hist[key]
                    for f, m in multipliers.items()
                    for key, r in old.items()
                ),
                "G62 mismatch",
            )
        ensure(hist.keys() <= old.keys(), "new class")
        gains = [int(v.split(",")[1]) for score, opt in hist for v in opt.split("|")]
        scores = [score for score, opt in hist]
        summary.append(
            {
                "case": case,
                "rules92": len(rules[A]),
                "rules114": len(rules[B]),
                "local_pairs": sum(hist.values()),
                "classes": len(hist),
                "min_score": min(scores, default=""),
                "max_score": max(scores, default=""),
                "min_gain": min(gains, default=""),
                "max_gain": max(gains, default=""),
            }
        )
        for score, opt in sorted(old):
            n = hist[score, opt]
            spectrum.append(
                dict(
                    case=case,
                    score=score,
                    optima=opt,
                    local_pairs=n,
                    **{f: m * n for f, m in multipliers.items()},
                )
            )
    return {"triples.tsv": tsv(triples), "summary.tsv": tsv(summary), "spectrum.tsv": tsv(spectrum)}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--chen", type=Path)
    parser.add_argument("--out", type=Path)
    parser.add_argument("--original", action="store_true")
    args = parser.parse_args()
    files = run(args.chen, args.original)
    files["manifest.json"] = dump({k: sha256(v.encode()).hexdigest() for k, v in files.items()})
    if args.out:
        args.out.mkdir(parents=True, exist_ok=False)
        for name, data in files.items():
            (args.out / name).write_bytes(data.encode())
    else:
        for name, data in files.items():
            ensure((HOME / "results" / name).read_bytes() == data.encode(), name)
    print(files["summary.tsv"].splitlines()[:3])
