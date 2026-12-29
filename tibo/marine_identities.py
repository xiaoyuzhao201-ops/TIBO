"""G68. Mapping losses and minimal upper triples for the G65 marine result."""

import argparse
import gzip
import json
from collections import Counter, defaultdict
from functools import cache
from hashlib import sha256
from pathlib import Path

from . import ROOT
from .marine_projection import HOME as G65
from .marine_projection import (
    SOURCES,
    A,
    B,
    R,
    coding,
    count,
    distribution,
    frame,
    project,
)
from .placement_dp import combine, terminal, transmit, winners
from .systematics import DATA, dump, ensure, rows, tsv

HOME = ROOT / "study/g68"


def checklist(keys):
    fields = (
        "row",
        "plant_name_id",
        "taxon_name",
        "taxon_authors",
        "taxon_status",
        "accepted_plant_name_id",
    )
    for r in rows(DATA / "taxonomy/wcvp_names.tsv.gz"):
        if r["taxon_rank"] == "Species" and r["taxon_name"] in keys:
            yield {k: r[k] for k in fields}


def matches(tree, groups, names, original):
    scope = set().union(*groups[A].values())
    names = {u: names[u] for u in sorted(scope)}
    source = [r for r in tree if r["sample"]]
    labels = set().union(*names.values()) | {r["scientific_name"] for r in source}
    wc = list(rows(HOME / "names.tsv"))
    if original:
        ensure(tsv(checklist(labels)) == tsv(wc), "different WCVP records")
    ids = defaultdict(set)
    for r in wc:
        if r["taxon_status"] in ("Accepted", "Synonym") and r["accepted_plant_name_id"]:
            ids[r["taxon_name"]].add(r["accepted_plant_name_id"])
    with gzip.open(ROOT / "site/data/catalog.json.gz", "rt") as f:
        catalog = [r for r in json.load(f)["rows"] if r[2] in scope]
    ensure(len(scope) == 34 and len(labels) == 30 and len(ids) == 29, "label scope")
    for r in source:
        key = r["scientific_name"]
        direct = [u for u, v in names.items() if key in v]
        via = [
            u for u, v in names.items() if len(ids[key]) == 1 and any(ids[x] == ids[key] for x in v)
        ]
        # Literal source fields only. A OneKP project code is not an accession.
        code = r["code"]
        same = [x[0] for x in catalog if code and x[10] == code]
        onekp = [x[0] for x in catalog if x[1] == "1kp-" + code]
        yield {
            "sample": r["sample"],
            "name": key,
            "code": code,
            "accepted": ",".join(sorted(ids[key])),
            "direct": ",".join(direct),
            "via_name_id": ",".join(via),
            "same_source": ",".join(same),
            "onekp_code": ",".join(onekp),
        }


def restrict(triples):
    rules = defaultdict(set)
    for r in triples:
        a, b, c = (r["child_" + i] for i in "xyz")
        rules[r["node"]].add((*sorted((a, b)), c))
    return rules


def scenarios(tree, groups, names, links):
    strong = {d["sample"] for d in links if d["same_source"]}
    ensure(not strong, "inspect accession matches")
    common = set.intersection(
        *({r["scientific_name"] for r in tree if r["source"] == s and r["sample"]} for s in SOURCES)
    )
    for s in SOURCES:
        tips = {r["sample"]: r["scientific_name"] for r in tree if r["source"] == s and r["sample"]}
        choices = list(project(groups, names, [r for r in tree if r["source"] == s]))
        yield s, "full", choices
        yield s, "same_source", []
        for sample in sorted(tips):
            yield (
                s,
                "drop." + sample,
                [r for r in choices if sample not in {r["sample_" + i] for i in "xyz"}],
            )
        yield (
            s,
            "common",
            [r for r in choices if all(tips[r["sample_" + i]] in common for i in "xyz")],
        )
    hypothetical = [
        dict(r, scientific_name="Ruppia maritima") if r["sample"] == "li23-s25" else r
        for r in tree
        if r["source"] == "li23"
    ]
    yield "li23", "counterfactual_Ruppia", list(project(groups, names, hypothetical))


def masks(groups, states, upper):
    """Count exact sets of displayed triples alongside score messages. Inclusive sums follow."""
    labels = {c: 1 << i for i, c in enumerate(groups[A])}
    rules = [(labels[x] | labels[y], labels[z]) for x, y, z in upper]
    low = count(tuple((c, ((terminal([states[c]], R), 1),)) for c in groups[B]), ())

    @cache
    def build(mask):
        if mask.bit_count() == 1:
            c = list(labels)[mask.bit_length() - 1]
            options = low if c == B else {terminal([states[c]], R): 1}
            return Counter({(0, v): n for v, n in options.items()})
        hist = Counter()
        left = (mask - 1) & mask
        while left > (mask ^ left):
            right = mask ^ left
            shown = sum(
                1 << i
                for i, (pair, z) in enumerate(rules)
                if (pair & left == pair and z & right) or (pair & right == pair and z & left)
            )
            for (a, x), n in build(left).items():
                for (b, y), m in build(right).items():
                    hist[a | b | shown, transmit(combine(x, y), R)] += n * m
            left = (left - 1) & mask
        return hist

    by_mask = defaultdict(Counter)
    for (seen, msg), n in build((1 << len(labels)) - 1).items():
        cost, vec = winners(msg, "0", R)
        by_mask[seen][cost + 1, "|".join(f"0,{g + 1},{l}" for _, g, l in vec)] += n
    build.cache_clear()
    return by_mask


def decode(mask):
    return ",".join(f"t{i + 1:02}" for i in range(mask.bit_length()) if mask & (1 << i))


def minimal(groups, states, upper):
    exact = masks(groups, states, upper)
    keys = sorted(set().union(*(h.keys() for h in exact.values())))
    n = 1 << len(upper)
    reachable = [0] * n
    counts = [0] * n
    for m, h in exact.items():
        reachable[m] = sum(1 << keys.index(k) for k in h)
        counts[m] = sum(h.values())
    for i in range(len(upper)):
        bit = 1 << i
        for m in range(n):
            if not m & bit:
                reachable[m] |= reachable[m | bit]
                counts[m] += counts[m | bit]
    ensure(
        len(keys) == 18
        and min(counts) > 0
        and counts[0] == 88476813550125
        and counts[-1] == 280878773175,
        "inconsistent subset counts",
    )
    flags = {
        "score_above_3": sum(1 << i for i, k in enumerate(keys) if k[0] == 3),
        "always_admits_two": sum(1 << i for i, k in enumerate(keys) if "0,2," not in k[1]),
        "same_seven": reachable[0] ^ reachable[-1],
    }
    minimal_rows = []
    totals = []
    for test, bad in flags.items():
        sizes = Counter()
        minima = Counter()
        for mask, v in enumerate(reachable):
            if not v & bad:
                sizes[mask.bit_count()] += 1
                if all(
                    reachable[mask ^ (1 << i)] & bad for i in range(len(upper)) if mask & (1 << i)
                ):
                    minima[mask.bit_count()] += 1
                    minimal_rows.append(
                        {
                            "test": test,
                            "rules": decode(mask),
                            "size": mask.bit_count(),
                            "local_pairs": counts[mask],
                            "classes": v.bit_count(),
                        }
                    )
        totals.append(
            {
                "test": test,
                "subsets": n,
                "sufficient": sum(sizes.values()),
                "minimal": sum(minima.values()),
                "smallest": min(minima),
                "largest_minimal": max(minima),
            }
        )
    return totals, minimal_rows


def run(chen, original):
    tree = list(rows(G65 / "plastid.tsv"))
    groups, states, names = frame(coding(chen))
    links = list(matches(tree, groups, names, original))
    ensure(all(x["direct"] == x["via_name_id"] for x in links), "changed identity mapping")
    summaries = []
    upper = None
    common = None
    for src, case, selection in scenarios(tree, groups, names, links):
        rules = restrict(selection)
        if case == "common":
            if common is not None:
                ensure(common == rules, "common topology mismatch")
            common = rules
        if src == "p21" and case == "full":
            upper = sorted(rules[A])
        hist = distribution(groups, states, rules)
        status = "incompatible" if not hist else ("testable" if selection else "untestable")
        summaries.append(
            {
                "source": src,
                "case": case,
                "status": status,
                "rules92": len(rules[A]),
                "rules114": len(rules[B]),
                "local_pairs": sum(hist.values()),
                "classes": len(hist),
                "score3": sum(v for (s, o), v in hist.items() if s == 3),
                "excludes_two": sum(v for (s, o), v in hist.items() if "0,2," not in o),
            }
        )
    mapping = [{"id": f"t{i:02}", "x": x, "y": y, "z": z} for i, (x, y, z) in enumerate(upper, 1)]
    totals, mins = minimal(groups, states, upper)
    # Recompute each proposed sufficient subset by enforcing exactly its constraints.
    for row in mins:
        selected = {upper[int(v[1:]) - 1] for v in row["rules"].split(",")}
        hist = distribution(groups, states, {A: selected, B: set()})
        ensure(
            sum(hist.values()) == row["local_pairs"] and len(hist) == row["classes"],
            "minimal mismatch",
        )
    return {
        name + ".tsv": tsv(data)
        for name, data in [
            ("links", links),
            ("scenarios", summaries),
            ("rules", mapping),
            ("properties", totals),
            ("minimal", mins),
        ]
    }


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
    print(files["properties.tsv"])
