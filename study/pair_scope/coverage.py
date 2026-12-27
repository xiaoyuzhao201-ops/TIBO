"""Blind run occupancy in Kew 3.0. No split, support, branch length or topology calculation."""

import argparse
import csv
import gzip
import io
import json
import re
from collections import Counter, defaultdict
from hashlib import sha256
from itertools import product
from pathlib import Path
from statistics import median

BASE = Path(__file__).resolve().parent
K, E = "SRR18139173", "ERR4180185"
MANIFESTS = {
    "gene_manifest.txt": "f3421e632f9ca61a8e4bbedda6903cced1b49277a103c85df40893f1bf331064",
    "sequence_manifest.txt": "7078b66b742cd8ed732fe46fe81927e484896ea76ae1030d4b85ef919d98e1af",
    "specimen_manifest.txt": "d51c21c316a2d5905b0a1897b1d4b76bccd96bf14aef8a8f6260e7aa59ecb4fc",
    "k4": "972b0fa4c4bd1ee3206167565ec697a3e765971a53014bd4208e2b249eaa7eb5",
}
U = Path("study/g27/g23/inputs")
NODES = (92, 80, 78, 68, 67, 66, 65)
ZONES = (
    (31, 35),
    (36, 36),
    (37, 38),
    (39, 42),
    (37, 42),
    (44, 53),
    (54, 67),
    (44, 67),
    (68, 115),
    (116, 121),
    (122, 331),
    (31, 331),
)
RUN = rb"[EDS]RR[0-9]+"
TOKEN = re.compile(rb"(?<![a-zA-Z0-9])(" + RUN + rb")(?![a-zA-Z0-9])")
SUFFIX = re.compile(rb"(?<![a-zA-Z0-9])(" + RUN + rb")(?=[:),;])")


def check(ok, reason):
    if not ok:
        raise ValueError(reason)


def read(path):
    with gzip.open(path, "rt", encoding="utf8") if path.suffix == ".gz" else path.open(encoding="utf8") as f:
        yield from csv.DictReader(f, delimiter="\t")


def table(columns, rows):
    s = io.StringIO()
    w = csv.writer(s, delimiter="\t", lineterminator="\n")
    w.writerow(columns.split())
    w.writerows(rows)
    return s.getvalue().encode("ascii")


def uniq(rows, key):
    d = {}
    for r in rows:
        test = r[key]
        check(test not in d, ("duplicate", test))
        d[test] = r
    return d


def node(n):
    return f"i10-n{n:05d}"


def ref_data():
    # All neighbourhood choices come only from the old G10 scaffold.
    tree = uniq(read(U / "scaffold.tsv.gz"), "node")
    child = defaultdict(list)
    for i, r in tree.items():
        child[r["parent"]].append(i)
    desc = {}
    for i in reversed(tree):
        desc[i] = {int(tree[i]["left"])} if tree[i]["left"] else set().union(*(desc[c] for c in child[i]))
    u = node(93)
    for n in NODES:
        u = tree[u]["parent"]
        check(u == node(n), ("path", u))
    for n, lo, hi in (
        (93, 43, 43),
        (94, 44, 67),
        (95, 44, 53),
        (114, 54, 67),
        (81, 37, 42),
        (79, 36, 36),
        (69, 31, 35),
        (141, 68, 115),
        (236, 122, 331),
        (655, 116, 121),
    ):
        check(desc[node(n)] == set(range(lo, hi + 1)), n)
    for n, kids in (
        (92, (93, 94)),
        (94, (95, 114)),
        (80, (81, 92)),
        (78, (79, 80)),
        (68, (69, 78)),
        (67, (68, 141)),
        (66, (67, 236)),
        (65, (66, 655)),
    ):
        check(set(child[node(n)]) == set(map(node, kids)), n)
    path = {}
    for layer in ("working", "strict"):
        kept = {
            r["source"]: r["id"]
            for r in read(Path("study/g27/g25/results") / (layer + ".tsv.gz"))
            if not r["sample"]
        }
        path[layer] = [node(n) for n in (94, *NODES) if node(n) in kept]
        check(all(tree[k]["id"] == kept[k] for k in path[layer]), layer)
    initial = uniq(read(U / "candidates.tsv.gz"), "node")
    check(all(initial[node(n)]["local"] == str(int(n == 92)) for n in (92, 94)), "local gate")
    local = {int(r["left"]): r for r in tree.values() if r["left"] and int(r["left"]) in desc[node(65)]}
    locators = uniq(read(Path("study/marine_inputs/locators.tsv")), "record")
    registration = uniq(read(Path("study/registry/inputs/records.tsv.gz")), "record")
    revised = {r["anchor"]: r["unit"] for r in read(Path("study/g28/results/units.tsv.gz")) if r["anchor"]}
    matches = {(int(r["left"]), r["peer"], r["policy"]): r["peer_sample"] for r in read(U / "matching.tsv.gz")}
    result = {}
    for i, r in local.items():
        key = r["id"]
        check(registration[key]["sample"] == r["sample"] and registration[key]["study"] == "kew4", "register")
        result[i] = (
            r["sample"],
            key,
            revised[key],
            int(locators[key]["row"]),
            matches.get((i, "nuclear", "literal_runs"), ""),
            matches.get((i, "chen", "same_unit"), ""),
        )
    check(set(result) == set(range(31, 332)), "local leaves")
    return path, result


def blind(path):
    # Return a bag of accession tokens only. Never retain their order.
    raw = path.read_bytes()
    s = Counter(m[1] for m in TOKEN.finditer(raw))
    check(
        s == Counter(m[1] for m in SUFFIX.finditer(raw)) and all(v == 1 for v in s.values()),
        ("ambiguous run-token format", path.name),
    )
    return {x.decode("ascii") for x in s}


def load_sources(root, version4, ref):
    for label, digest in MANIFESTS.items():
        source = version4 if label == "k4" else root / label
        check(sha256(source.read_bytes()).hexdigest() == digest, ("manifest changed", label))
    ids = uniq(read(root / "gene_manifest.txt"), "Gene_ID")
    check(len(ids) == 353 and all(r["In_tree"] == "Y" for r in ids.values()), "locus coverage")
    seq = uniq(read(root / "sequence_manifest.txt"), "Sequence_ID")
    row3 = {k: i for i, k in enumerate(seq, 2)}
    check(len(seq) == 10709 and seq[K]["Sequence_type"] == seq[E]["Sequence_type"] == "Read", "manifest")
    check(len(list(read(root / "specimen_manifest.txt"))) == len(seq), "specimen line count only")
    manifest4 = dict(enumerate(read(version4), 2))
    count = Counter(r["Sequence_ID"] for r in manifest4.values())
    check(not count[E] and count[K] == 1, "Kew 4.0 focal keys")
    exact = {}
    for i, (_, _, _, line, _, _) in sorted(ref.items()):
        label = manifest4[line]
        run = label["Sequence_ID"]
        if (
            count[run] == 1
            and re.fullmatch("[EDS]RR[0-9]+", run)
            and run in seq
            and seq[run]["Sequence_type"] == label["Sequence_type"] == "Read"
        ):
            exact[i] = run
    check(exact[43] == K, "focal row")
    files = {p.stem: p for p in (root / "tree/gene").glob("*.tree")}
    check(files.keys() == ids.keys(), "locus identifiers")
    selected_keys = {E, K, *exact.values()}
    present = {int(g): blind(f) & selected_keys for g, f in files.items()}
    selected = [g for g in sorted(present) if {K, E} <= present[g]]
    arrival = table("gene srr err", ((g, int(K in present[g]), int(E in present[g])) for g in sorted(present)))
    rows = []
    for i, run in exact.items():
        loci = [g for g in selected if run in present[g]]
        rows.append(
            (
                i,
                *ref[i],
                run,
                row3[run],
                int(seq[run]["Project_name"] == "PAFTOL"),
                len(loci),
                ",".join(map(str, loci)),
            )
        )
    return {
        "arrival.tsv": arrival,
        "runs.tsv": table(
            "left sample record unit line4 nuclear_literal chen_same run line3 paftol3 n genes", rows
        ),
    }


def analyse(path, ref):
    occ = uniq(read(BASE / "arrival.tsv"), "gene")
    check(len(occ) == 353 and all(r[k] in ("0", "1") for r in occ.values() for k in ("srr", "err")), "states")
    pair = {int(g) for g, r in occ.items() if r["srr"] == r["err"] == "1"}
    rows = uniq(read(BASE / "runs.tsv"), "run")
    allowed = {}
    for run, r in rows.items():
        i = int(r["left"])
        check(
            i not in allowed
            and ref[i]
            == (r["sample"], r["record"], r["unit"], int(r["line4"]), r["nuclear_literal"], r["chen_same"]),
            i,
        )
        hits = r["genes"].split(",") if r["genes"] else []
        allowed[i] = set(map(int, hits))
        check(allowed[i] <= pair and len(allowed[i]) == int(r["n"]) == len(hits), run)
    check(int(rows[K]["left"]) == 43 and allowed[43] == pair and E not in rows, "focal slot")
    groups = {}
    for lo, hi in ZONES:
        ix = [i for i in range(lo, hi + 1) if i in allowed]
        freq = [sum(g in allowed[i] for i in ix) for g in pair]
        groups[f"{lo}-{hi}"] = [len(ix), sum(n > 0 for n in freq), min(freq), median(freq), max(freq)]
    cases = {}
    for n, pools in ((92, ((44, 67), (37, 42), (36, 36))), (94, ((44, 53), (54, 67), (37, 42)))):
        choices = [[i for i in range(lo, hi + 1) if i in allowed] for lo, hi in pools]
        hits = {x: set.intersection(*(allowed[i] for i in x)) for x in product(*choices)}
        highest = max(map(len, hits.values()))
        tied = [x for x, y in hits.items() if len(y) == highest]
        cases[node(n)] = {
            "references": pools,
            "sets": len(hits),
            "covered": len(set.union(*hits.values())),
            "best": highest,
            "ties": tied,
            "common": len(set.intersection(*(hits[x] for x in tied))),
            "triples": sum(map(len, hits.values())),
        }
    near = [r for r in rows.values() if int(r["left"]) <= 67]
    # Both focal runs and two references, on the same 66 rows.
    co_present = {}
    for question, (a, b, c, d) in (("B_C", (44, 67, 37, 42)), ("B1_B2", (44, 53, 54, 67))):
        pairs = [v & w for i, v in allowed.items() if a <= i <= b for j, w in allowed.items() if c <= j <= d]
        co_present[question] = {
            "pairs": len(pairs),
            "covered": len(set.union(*pairs)),
            "total": sum(map(len, pairs)),
        }
    return {
        "g27_retained": path,
        "focal": [K, E],
        "presence": dict(Counter(r["srr"] + r["err"] for r in occ.values())),
        "coverage": groups,
        "fixed": cases,
        "both_focal": co_present,
        "all_3_C_fixed_36_55": len(set.intersection(*(allowed[i] for i in (36, 37, 38, 41, 55)))),
        "near": {
            "exact": len(near),
            "nuclear_literal": sum(bool(r["nuclear_literal"]) for r in near),
            "chen_same": sum(bool(r["chen_same"]) for r in near),
        },
        "sha256": {n: sha256((BASE / n).read_bytes()).hexdigest() for n in ("arrival.tsv", "runs.tsv")},
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--v3", type=Path, help="Kew 3.0 directory with manifests and tree/gene/")
    parser.add_argument("--v4", type=Path, help="Kew 4.0 sequence manifest")
    args = parser.parse_args()
    check(bool(args.v3) == bool(args.v4), "supply --v3 and --v4 together")
    path, ref = ref_data()
    if args.v3:
        for key, raw in load_sources(args.v3, args.v4, ref).items():
            check((BASE / key).read_bytes() == raw, key)
    report = json.dumps(analyse(path, ref), indent=2, sort_keys=True) + "\n"
    check((BASE / "summary.json").read_text() == report, "derived counts")
    print(
        "Verified occupancy and prior branches.",
        "Original source comparison." if args.v3 else "Public subset only.",
    )


if __name__ == "__main__":
    main()
