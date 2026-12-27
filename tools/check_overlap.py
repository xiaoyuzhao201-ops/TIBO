"""Independent check on frozen tree/sampling tables. Standard library, no TIBO imports."""
from collections import Counter, defaultdict
from pathlib import Path
import csv
import gzip
import json
import re


DATA = Path(__file__).resolve().parents[1] / "data"
STUDIES = ("nuclear", "plastid")
# Reviewed exclusions are a policy input. Do not exclude all literal family differences.
EXCLUDE = {"s02499", "s24823", "p21-s1567", "p21-s3496"}


def read(name):
    with gzip.open(DATA / (name + ".tsv.gz"), "rt", encoding="utf8", newline="") as f:
        yield from csv.DictReader(f, delimiter="\t")


def check(ok, msg):
    if not ok:
        raise ValueError(msg)


def study(key):
    samples, parent, tips = {}, {}, {}
    for r in read("genetic/" + key + "_samples"):
        s = r["sample"]
        check(s and s not in samples, "bad sample ID")
        samples[s] = r
    for r in read("genetic/" + key):
        v, s = r["id"], r["sample"]
        check(v and v not in parent, "bad node ID")
        parent[v] = r["parent"]
        if s:
            check(s not in tips, "sample reused")
            tips[s] = v
    degree = Counter(parent.values())
    check(degree[""] == 1 and degree.keys() <= parent.keys() | {""}, "bad root or parent")
    check(tips.keys() == samples.keys() and set(tips.values()) == parent.keys() - degree.keys(),
          "tree and sample table disagree")
    # Peel off all leaves to catch disconnected cycles, including in unsampled branches.
    queue = list(tips.values())
    for v in queue:
        p = parent[v]
        degree[p] -= 1
        if p and not degree[p]:
            queue.append(p)
    check(len(queue) == len(parent), "cycle")
    return samples, parent, tips


def keyed(samples, exclusions):
    names = defaultdict(list)
    for s, row in samples.items():
        name = row["scientific_name"]
        if s not in exclusions and re.fullmatch(r"[A-Z][a-z-]+ [a-z][a-z-]+", name):
            if name.split()[1] not in "sp spp spec unknown indet cf aff nov hybrid undetermined".split():
                names[name].append(s)
    return {name: ids[0] for name, ids in names.items() if len(ids) == 1}


def project(tree, ids, bits):
    # Walk each selected tip to its root; no ordering or descendant sets required.
    samples, parent, tips = tree
    masks, groups = Counter(), Counter()
    for name, bit in bits.items():
        s = ids[name]
        v = tips[s]
        while v:
            masks[v] |= bit
            v = parent[v]
        if samples[s]["order"] == "Alismatales":
            group = {"Araceae": "A", "Tofieldiaceae": "T"}.get(samples[s]["family"], "C")
            groups[group] |= bit
    clusters = Counter(m for m in masks.values() if 1 < m.bit_count() < len(bits))
    return clusters, groups


def resolve(clusters, groups, full):
    a, t, c = (groups[k] for k in "ATC")
    if not (a and t and c):
        return "insufficient"
    if not all(m in clusters or m == full or m.bit_count() == 1 for m in (a, t, c, a | t | c)):
        return "partition_conflict"
    return next((h for m, h in [(a | c, "H0"), (a | t, "H1"), (t | c, "H2")]
                 if m in clusters), "unresolved")


def compare(trees, ids, shared, *, differences=False):
    bits = {s: 1 << i for i, s in enumerate(sorted(shared))}
    (left, g), (right, h) = [project(t, m, bits) for t, m in zip(trees, ids)]
    check(g == h, "Alismatales source partitions differ")
    full = (1 << len(bits)) - 1
    report = dict(n=len(bits), clusters=[len(left), len(right)], common=len(left.keys() & right.keys()),
                  chains=[sum(n > 1 for n in c.values()) for c in (left, right)],
                  ATC=[g[k].bit_count() for k in "ATC"],
                  resolution=[resolve(c, g, full) for c in (left, right)])
    if differences:
        for study_name, masks in zip(STUDIES, (left.keys() - right.keys(), right.keys() - left.keys())):
            report[study_name + "_only"] = sorted(
                ([s for s, bit in bits.items() if bit & m] for m in masks), key=lambda x: (len(x), x))
    return report


def audit():
    trees = [study(k) for k in STUDIES]
    ids = [keyed(t[0], EXCLUDE) for t in trees]
    printed = ids[0].keys() & ids[1].keys()
    by_name, by_id = defaultdict(list), {}
    for row in read("taxonomy/wcvp_names"):
        key = row["plant_name_id"]
        check(key and key not in by_id, "duplicate WCVP ID")
        by_name[row["taxon_name"]].append(row)
        by_id[key] = row

    conflicts = {}
    for samples, _, _ in trees:
        for s in EXCLUDE & samples.keys():
            r = samples[s]
            record, = by_name[r["scientific_name"]]
            target = by_id[record["accepted_plant_name_id"]]
            check(r["family"] != target["family"], "review exclusion " + s)
            conflicts[s] = [r["scientific_name"], r["family"], target["family"]]
    check(conflicts.keys() == EXCLUDE, "missing reviewed sample")

    accepted = {name for name, rows in by_name.items() if len(rows) == 1
                and rows[0]["taxon_rank"] == "Species" and rows[0]["taxon_status"] == "Accepted"
                and rows[0]["plant_name_id"] == rows[0]["accepted_plant_name_id"]}
    strict = printed & accepted
    raw = [keyed(t[0], set()) for t in trees]
    original = {s for s in strict if s in raw[0] and s in raw[1]}
    focal = {s for s in strict if trees[0][0][ids[0][s]]["order"] == "Alismatales"}
    result = dict(exclusions=conflicts, printed=compare(trees, ids, printed),
                  strict=compare(trees, ids, strict), unique_first=compare(trees, ids, original),
                  restored=sorted(strict - original), focal=compare(trees, ids, focal, differences=True))
    changes = {}
    for s in sorted(focal):
        reduced = compare(trees, ids, focal - {s})
        if reduced["resolution"] != result["focal"]["resolution"]:
            changes[s] = reduced["resolution"]
    result["focal_leave_one_out_changes"] = changes
    return result


if __name__ == "__main__":
    result = audit()
    print(json.dumps(result, sort_keys=True, indent=2))
    strict = result["strict"]
    check((strict["n"], strict["common"], sum(strict["ATC"]), strict["resolution"]) ==
          (1081, 826, 27, ["H0", "H2"]), "frozen overlap benchmark changed")
