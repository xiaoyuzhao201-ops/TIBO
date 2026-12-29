"""Membership and label-incidence audit. Python 3.10+, standard library."""

import argparse
import csv
import gzip
import hashlib
import io
import json
import math
import re
import statistics
from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
V = ("1.1", "2.1", "3.0", "4.0")
FOCAL = (18509, 18510, 18511, 18512, 18513, 16882)
ALSO = ("ERR5010320", "ERR4180212", "SRR7451105")
SCOPES = ("1", "2", "3", "4", "34", "134", "234", "1234")
csv.field_size_limit(4000000)


def rows(path):
    with (
        gzip.open(path, "rt", encoding="utf-8")
        if str(path).endswith(".gz")
        else path.open(encoding="utf-8-sig")
    ) as f:
        yield from csv.DictReader(f, delimiter="\t")


def save(path, header, entries, out):
    f = io.StringIO()
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(header.split())
    for row in entries:
        assert len(row) == len(header.split()), header
        w.writerow(row)
    b = f.getvalue().encode()
    if out:
        out.mkdir(parents=True, exist_ok=True)
        with (out / path).open("xb") as target:
            target.write(b)
    elif (HERE / path).read_bytes() != b:
        raise ValueError("different: " + path)
    print(path, len(f.getvalue().splitlines()) - 1)


def ints(s):
    return set(map(int, s.split(","))) if s and s != "." else set()


def tips(s):
    if s == ".":
        return set()
    # The published numeric files contain no branch lengths or internal labels.
    assert re.fullmatch(r"[(),0-9]+;", s) and not re.search(r"\)\d", s)
    a = list(map(int, re.findall(r"\d+", s)))
    u = set(a)
    assert len(u) == len(a)
    return u


def study_data(st):
    member = defaultdict(set)
    for r in reversed(list(rows(st / "g27/g23/inputs/scaffold.tsv.gz"))):
        if r["left"]:
            member[r["node"]].add(int(r["left"]))
        member[r["parent"]].update(member[r["node"]])
    body = member["i10-n36061"]
    assert body == set(range(18514, 18916)) and member["i10-n36051"] == body | set(FOCAL[:-1])
    assert member["i10-n36053"] == {18509, 18510} and member["i10-n36056"] == {
        18511,
        18512,
        18513,
    }
    pairs = {int(r["left"]): r for r in rows(st / "kew3_pair/pairs.tsv.gz")}
    audit = {
        int(r["left"]): r
        for r in rows(st / "kew3_pair/audit.tsv.gz")
        if r["release"] == "4" and r["left"]
    }
    assert len(pairs) == 7239 and len(body & pairs.keys()) == 138
    assert all(
        pairs[i]["runs"] == audit[i]["identifier"] and pairs[i]["k4_row"] == audit[i]["row"]
        for i in FOCAL
    )
    return body, pairs, audit


def questions(st, body, pairs):
    U = set(pairs)
    m = {r["test"]: r for r in rows(st / "g33/inputs/matrix.tsv.gz")}
    for r in rows(st / "g33/inputs/cases.tsv.gz"):
        if r["node"] != "i10-n36051":
            continue
        assert r["a"] == r["b"] == r["common"]
        for side, field in [("base", "d"), ("common", "c")]:
            t = m[r[side]]
            x, z, y, d = [ints(t[k]) for k in "xzyd"]
            if t["mode"] == "exclude":
                d = U - x - z - y - d
            else:
                assert t["mode"] == "include"
            assert x == body & U | set(FOCAL[:3]) and z == {18512, 18513} and 16882 in y
            assert (x | z | y | d) <= U and len(x | z | y | d) == sum(map(len, (x, z, y, d)))
            assert [len(x), len(z), len(y), len(d)] == list(
                map(int, [r[k] for k in ["x", "z", "y", field]])
            )
            yield r["published"], side, t["test"], (x, z, y, d)


def labels(st, pairs, tracked):
    ledger = {(r["version"], int(r["gene"])): r for r in rows(st / "g36/inputs/ledger.tsv.gz")}
    sets = {v: {} for v in V}
    pool = {i: i for i in pairs}
    for r in rows(st / "g36/inputs/trees.tsv.gz"):
        v, g = r["version"], int(r["gene"])
        a = tips(r["tree"])
        l = ledger[v, g]
        assert len(a) == int(l["used"]) and a <= pairs.keys()
        assert (
            hashlib.sha256(",".join(map(str, sorted(a))).encode()).hexdigest() == l["left_sha256"]
        )
        sets[v][g] = tuple(pool[i] for i in a)
    genes = sorted(sets["4.0"])
    assert len(genes) == 353 and all(sorted(sets[v]) == genes for v in V)
    a3 = {
        int(r["row"]): r["identifier"]
        for r in rows(st / "kew3_pair/audit.tsv.gz")
        if r["release"] == "3"
    }
    map3 = {int(r["k3_row"]): i for i, r in pairs.items()}
    old = defaultdict(set)
    for r in rows(st / "kew3/numeric/topologies.tsv.gz"):
        a = tips(r["tree"])
        if r["locus"] == "species":
            assert a - a3.keys() == {10710} and a3.keys() - a == {2640} and 2640 not in map3
            continue
        g = int(r["locus"])
        assert {map3[k] for k in a if k in map3} == set(sets["3.0"][g])
        for i, k in a3.items():
            if k in ALSO and i in a:
                old["3.0", k].add(g)
    for r in rows(st / "g36/presence/refused.tsv.gz"):
        if r["runs"] in ALSO:
            assert r["reason"] == "not_paired" and r["copies"] == "1"
            old[r["version"], r["runs"]].update(ints(r["genes"]))
    vis = defaultdict(set)
    for v in V:
        for g, a in sets[v].items():
            for i in tracked.intersection(a):
                vis[v, i].add(g)
    for r in rows(st / "g36/presence/absence.tsv.gz"):
        v, i = r["version"], int(r["left"])
        if i in tracked:
            assert pairs[i]["runs"] == r["run"] and len(vis[v, i]) == int(r["kept"])
    for v in V:
        for i in FOCAL:
            old[v, pairs[i]["runs"]] = vis[v, i]
    return sets, ledger, genes, vis, old


def main(st, out, local=False):
    if not __debug__:
        raise RuntimeError("This audit requires assertions. Run Python without -O.")
    body, pairs, audit = study_data(st)
    sets, ledger, genes, vis, old = labels(st, pairs, body | set(FOCAL))
    start = min(body)
    full = {
        int(r["gene"]): {i for i in body if int(r["hex"], 16) >> (i - start) & 1}
        for r in rows(HERE / "full402.tsv")
    }
    assert sorted(full) == genes and all(
        full[g] & pairs.keys() == body.intersection(sets["4.0"][g]) for g in genes
    )
    ext = {int(r["left"]): r for r in rows(HERE / "links.tsv")}
    assert ext.keys() == body | set(FOCAL)
    # Verify identifiers against the public catalogue and the pre-existing G27
    # full-run mapping. Excel row numbers are checked from the archive in
    # archive.py, or against the two historical extracts with --local.
    with gzip.open(st.parent / "site/data/catalog.json.gz", "rt", encoding="utf-8") as f:
        records = json.load(f)["rows"]
    catalogue = {r[1]: r for r in records}
    assert len(records) == len(catalogue) == 30770
    matching = {
        int(r["left"]): r["peer_sample"]
        for r in rows(st / "g27/g25/inputs/matching.tsv.gz")
        if r["peer"] == "nuclear" and r["policy"] == "literal_runs"
    }
    assert len(matching) == len(set(matching.values())) == 7273
    if local:
        k4 = {r["sample"]: r for r in rows(st.parent / "data/kew4/kew4_samples.tsv.gz")}
        z24 = {r["sample"]: r for r in rows(st.parent / "data/genetic/nuclear_samples.tsv.gz")}
    reg = {r["sample"]: r for r in rows(st / "registry/inputs/records.tsv.gz")}
    tags = defaultdict(set)
    used = []
    for i in sorted(ext):
        r = audit[i]
        e = ext[i]
        name = f"k4-s{i:05}"
        item = catalogue[name]
        assert item[0] == reg[name]["record"] and item[3] == "kew4"
        assert r["identifier"] == item[10] == e["identifier"]
        assert matching.get(i, ".") == e["z24"]
        if local:
            assert (item[10], item[5]) == (k4[name]["accession"], k4[name]["family"])
        if e["z24"] != ".":
            z = e["z24"]
            assert catalogue[z][0] == reg[z]["record"] and catalogue[z][3] == "nuclear"
            assert catalogue[z][10] == r["identifier"] and int(e["z24_row"]) > 1
            if local:
                assert (z24[z]["accession"], z24[z]["row"]) == (r["identifier"], e["z24_row"])
            if i in FOCAL:
                assert (
                    reg[z]["expanded"] == reg[name]["expanded"]
                    and reg[name]["record"] == pairs[i]["record"]
                )
        if i not in body:
            continue
        tags[item[5]].add(i)
        totals = [len(vis[v, i]) for v in V]
        used.append(
            [
                i,
                r["row"],
                item[5],
                r["type"],
                r["status"],
                sum(i in s for s in full.values()),
                *totals,
                len(vis[V[2], i] & vis[V[3], i]),
                len(vis[V[0], i] & vis[V[2], i] & vis[V[3], i]),
                len(vis[V[1], i] & vis[V[2], i] & vis[V[3], i]),
            ]
        )
    save(
        "members.tsv",
        "left row4 source_family type match34 full4 g1 g2 g3 g4 g34 g134 g234",
        used,
        out,
    )
    # The run and specimen indexes are independent. Never join them by row.
    parent = {}
    for path in ("older_kew/identity/audit.tsv.gz", "kew3_pair/audit.tsv.gz"):
        for r in rows(st / path):
            v = r.get("version") or V[int(r["release"]) - 1]
            key = (v, r["identifier"])
            if key in old:
                assert r["terminal"] == "unique" and key not in parent
                parent[key] = r
    seq = {(r["version"], r["run"]): r for r in rows(HERE / "run_index.tsv")}
    assert parent.keys() == seq.keys()
    bridge = []
    for i in FOCAL:
        r = pairs[i]
        e = ext[i]
        a = reg[r["sample"]]
        b = reg[e["z24"]]
        assert a["expanded"] == b["expanded"]
        bridge.append(
            [
                i,
                r["runs"],
                r["sample"],
                r["record"],
                e["z24"],
                b["record"],
                a["expanded"],
                *(seq.get((v, r["runs"]), {}).get("row", ".") for v in V),
            ]
        )
    save(
        "bridge.tsv",
        "left run sample tbm z24 tbm_z24 shared_expanded row1 row2 row3 row4",
        bridge,
        out,
    )
    f = []
    for v in V:
        for k in [pairs[i]["runs"] for i in FOCAL] + list(ALSO):
            a = old[v, k]
            ref = {"ERR5010320": 18510, "ERR4180212": 18511, "SRR7451105": 16882}.get(k)
            r = parent.get((v, k))
            assert r or not a
            if r:
                assert r["row"] == seq[v, k]["row"]
            f.append(
                [
                    v,
                    k,
                    r["row"] if r else ".",
                    r["terminal"] if r else ".",
                    len(a),
                    ref or ".",
                    len(a & vis[v, ref]) if ref else ".",
                ]
            )
    save(
        "exposure.tsv",
        "version run row mother_tip loci reference_left shared_loci",
        f,
        out,
    )

    def coverage(scope, labels):
        for family, subset in sorted(tags.items()):
            cs = [len(a & subset) for a in labels.values()]
            yield [
                scope,
                family,
                len(subset & set.union(*labels.values())),
                sum(cs),
                sum(i > 0 for i in cs),
            ]

    tagged = list(coverage("full4", full))
    data = []
    summary = []
    profiles = []
    q = list(questions(st, body, pairs))
    assert len(q) == 6
    for scope in SCOPES:
        versions = [V[int(c) - 1] for c in scope]
        by_gene = {
            g: set(sets[versions[0]][g]).intersection(*(sets[v][g] for v in versions[1:]))
            for g in genes
        }
        tagged.extend(coverage(scope, by_gene))
        cs = [len(s & body) for s in by_gene.values()]
        summary.append(
            [
                scope,
                sum(all(ledger[v, g]["missing_file"] == "0" for v in versions) for g in genes),
                len(body & set.union(*by_gene.values())),
                sum(cs),
                min(cs),
                statistics.median(cs),
                max(cs),
                *(sum(i in s for s in by_gene.values()) for i in FOCAL),
            ]
        )
        for g, s in by_gene.items():
            data.append(
                [
                    scope,
                    g,
                    ",".join(v for v in versions if ledger[v, g]["missing_file"] == "1") or ".",
                    len(full[g]),
                    len(s & body),
                    *(int(i in s) for i in FOCAL),
                ]
            )
        for opponent, panel, test, blocks in q:
            kept = [s for s in by_gene.values() if all(s & b for b in blocks)]
            profiles.append(
                [
                    opponent,
                    panel,
                    test,
                    scope,
                    len(kept),
                    sum(math.prod(len(s & b) for b in blocks) for s in kept),
                    len(set.union(set(), *kept) & body),
                    sum(len(s & body) for s in kept),
                    sum(not s & body for s in kept),
                    *(sum(i in s for s in kept) for i in FOCAL),
                    sum({18512, 18513} <= s for s in kept),
                ]
            )
        del by_gene, kept
    save("tags.tsv", "scope source_family distinct occurrences visible_loci", tagged, out)
    keys = " ".join("L" + str(i) for i in FOCAL)
    save(
        "scope.tsv",
        "scope files distinct402 occurrences402 min median max " + keys,
        summary,
        out,
    )
    save("loci.tsv", "scope gene missing_files full4_402 shared402 " + keys, data, out)
    save(
        "contexts.tsv",
        "opponent panel test scope complete quartet_count distinct402 occurrences402 without402 "
        + keys
        + " both_Z",
        profiles,
        out,
    )


if __name__ == "__main__":
    a = argparse.ArgumentParser(description=__doc__)
    a.add_argument("--study", type=Path, default=HERE.parent)
    a.add_argument("--out", type=Path)
    a.add_argument(
        "--local", action="store_true", help="also compare both private release extracts"
    )
    args = a.parse_args()
    main(args.study, args.out, args.local)
