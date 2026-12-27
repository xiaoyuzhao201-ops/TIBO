"""Read-only, standard-library audit of the eight G24 cases. See README.md."""

import argparse
import csv
import gzip
import hashlib
import io
import json
import re
import xml.etree.ElementTree as ET
import zipfile
from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
POLICY = {"full": "all", "unit": "same_unit", "runs": "literal_runs"}
GAPS = {"i10-n00057": "k4-n09512", "i10-n06073": "k4-n06713"}
ENA = [
    "run_accession",
    "study_accession",
    "sample_accession",
    "secondary_sample_accession",
    "scientific_name",
]


def rows(path):
    with (gzip.open if path.suffix == ".gz" else open)(
        path, "rt", encoding="utf-8", newline=""
    ) as stream:
        yield from csv.DictReader(stream, delimiter="\t")


def formatted(records):
    buf = io.StringIO()
    w = csv.DictWriter(
        buf,
        fieldnames=list(dict.fromkeys(key for row in records for key in row)),
        delimiter="\t",
        lineterminator="\n",
    )
    w.writeheader()
    w.writerows(records)
    return buf.getvalue().encode()


def descendants(pairs):
    members = {}
    for parent, node, sid in reversed(pairs):
        leaves = members.setdefault(node, set())
        if sid:
            assert not leaves
            leaves.add(sid)
        if parent:
            members.setdefault(parent, set()).update(leaves)
    return {k: frozenset(v) for k, v in members.items()}


def load(repo):
    def study(name):
        return rows(repo / "study" / (name + ".tsv.gz"))

    def site(stem):
        with gzip.open(repo / "site/data" / (stem + ".json.gz"), "rt", encoding="utf-8") as f:
            return json.load(f)["rows"]

    def tree(data):
        return descendants([(data[p][1] if p >= 0 else "", n, s) for p, n, s, *_ in data])

    cas = {
        r["node"]: r
        for r in study("g24/results/decisions")
        if r["strict"] == "1" and r["kew"] == "crossed"
    }
    scaffold = descendants(
        [(r["parent"], r["node"], r["sample"]) for r in study("g23/inputs/scaffold")]
    )
    A = {n: scaffold[n] for n in cas}
    k = site("kew4")
    K, Z = tree(k), tree(site("nuclear"))
    catalog = {r[1]: r for r in site("catalog")}
    matches = {m: {} for m in POLICY}
    for r in study("g24/inputs/matching"):
        key = next(k for k, p in POLICY.items() if p == r["policy"])
        sid = "k4-s" + r["left"].zfill(5)
        assert sid not in matches[key]
        matches[key][sid] = r["peer_sample"]
    F = frozenset(matches["full"])
    assert F == K["k4-n00001"] == scaffold["i10-n00001"]
    assert matches["runs"].items() <= matches["unit"].items()
    for key, m in matches.items():
        assert len(set(m.values())) == len(m)
        for l, r in m.items():
            assert catalog[l][2] == catalog[r][2]
            if key == "runs":
                assert catalog[l][10] == catalog[r][10] and re.fullmatch(
                    "[SED]RR[0-9]+", catalog[r][10]
                )
    checks = {(r["node"], r["branch"]): r for r in study("g24/results/checks") if r["node"] in A}
    crosses = {}
    for n, a in A.items():
        for b, y in K.items():
            if len(y) > 1 and not a.isdisjoint(y) and not y <= a and not a <= y:
                crosses[n, b] = (a & y, a - y, y - a, F - (a | y))
    assert len(A) == 8 and len(checks) == 20 and checks.keys() == crosses.keys()
    highlights = {n: a for n, a in A.items() if len(a) < 4}
    for n, b in GAPS.items():
        highlights[n] = frozenset().union(*(s for s in crosses[n, b][:3] if len(s) <= 3))
    focus = {s: n for n in A for s in sorted(highlights[n])}
    assert len(focus) == 20
    return {
        "A": A,
        "K": K,
        "Z": Z,
        "cas": cas,
        "checks": checks,
        "crosses": crosses,
        "matches": matches,
        "catalog": catalog,
        "study": study,
        "k": k,
        "focus": focus,
        "F": F,
    }


def mrca(d, target):
    assert len(target) >= 2
    return min((key for key in d if target <= d[key]), key=lambda key: len(d[key]))


def projected(data, inputs):
    A, K, Z, matches, cas, checks, study, k, crosses, catalog, focus = (
        data[f]
        for f in [
            "A",
            "K",
            "Z",
            "matches",
            "cas",
            "checks",
            "study",
            "k",
            "crosses",
            "catalog",
            "focus",
        ]
    )
    summaries, branches, details, samples = [], [], [], []
    backbone = set(inputs["backbone.txt"].decode().splitlines())
    assert backbone <= set(catalog)
    stats = {n: (q, pp) for p, n, s, q, pp in k}
    for n, a in A.items():
        b = mrca(K, a)
        row = {
            "node": n,
            "A": len(a),
            "K_mrca": b,
            "K_mrca_tips": len(K[b]),
            "halves": cas[n]["halves"],
            "g11": cas[n]["g11"],
            "g11_pass": cas[n]["g11_pass"],
        }
        for kind in ("unit", "runs"):
            m = matches[kind]
            tips = {m[s] for s in a & m.keys()}
            z = mrca(Z, tips)
            row.update(
                {
                    kind + "_A": len(tips),
                    kind + "_backbone": len(tips & backbone),
                    kind + "_mrca": z,
                    kind + "_mrca_tips": len(Z[z]),
                    kind + "_extra_matched": len((Z[z] - tips) & set(m.values())),
                }
            )
        summaries.append(row)
    ids = {c[m] for c in checks.values() for m in POLICY}
    trials = {r["test"]: r for r in study("g24/inputs/matrix") if r["test"] in ids}
    votes = {
        (r["test"], r["side"]): r
        for r in study("g24/results/evidence")
        if r["test"] in ids and r["profile"] == "main"
    }
    projections = {
        (r["node"], r["branch"], r["policy"]): r
        for r in study("g24/inputs/projections")
        if r["node"] in A and r["peer"] in {"kew4", "nuclear"}
    }
    kids = defaultdict(list)
    for p, n, *_ in k:
        if p >= 0:
            kids[k[p][1]].append(n)
    par = {kid: n for n in kids for kid in kids[n]}
    for (n, b), c in checks.items():
        x, z, y, d = crosses[n, b]
        (sib,) = [s for s in kids[par[b]] if s != b]
        local = ({K[v] for v in kids[b]} == {x, y}) and (K[sib] in (z, d))
        q, pp = stats[b]
        for kind, policy in POLICY.items():
            m = matches[kind]
            tid = c[kind]
            t = trials[tid]
            p = projections[n, b, policy]
            assert p["test"] == tid
            row = {
                "node": n,
                "branch": b,
                "mode": kind,
                "test": tid,
                "adjacent_in_angiosperms": int(local),
                "q1": q,
                "localPP": pp,
            }
            for side, group in zip("xzyd", (x, z, y, d)):
                kept = group & m.keys()
                assert int(p[side]) == len(kept) > 0
                if side != "d":
                    assert {int(s[4:]) for s in kept} == set(map(int, t[side].split(",")))
                row[side] = len(kept)
                if kind != "full":
                    row["backbone_" + side] = sum(m[s] in backbone for s in kept)
                if kind == "full" and GAPS.get(n) == b and len(group) <= 500:
                    for s in sorted(group):
                        u = matches["unit"].get(s, "")
                        details.append(
                            {
                                "node": n,
                                "branch": b,
                                "side": side,
                                "K": s,
                                "K_name": catalog[s][4],
                                "K_id": catalog[s][10],
                                "Z": u,
                                "Z_id": catalog[u][10] if u else "",
                                "same_runs": int(s in matches["runs"]),
                                "backbone": int(u in backbone) if u else "",
                            }
                        )
            for panel in ("left", "right"):
                if panel == "right" and kind == "full":
                    continue
                v = votes[tid, panel]
                assert v["vote"] == "xz"
                for key in ("usable", "xz", "min_xz", "half0", "half1"):
                    row[panel + "_" + key] = v[key]
            branches.append(row)
    for s, n in focus.items():
        u = matches["unit"].get(s, "")
        samples.append(
            {
                "node": n,
                "side": next((a for a, g in zip("xzyd", crosses[n, GAPS[n]]) if s in g), "A")
                if n in GAPS
                else "A",
                "K": s,
                "K_name": catalog[s][4],
                "K_run": catalog[s][10],
                "unit": catalog[s][2],
                "Z": u,
                "Z_name": catalog[u][4] if u else "",
                "same_runs": int(s in matches["runs"]),
                "backbone": int(u in backbone) if u else "",
            }
        )
    return {
        name + ".tsv": formatted(table)
        for name, table in [
            ("groups", summaries),
            ("crosses", branches),
            ("gaps", details),
            ("focus", samples),
        ]
    }


def parse(tree):
    """Unquoted leaf labels. Quoted annotations, optional branch lengths."""
    labels = re.findall(r"[(),;]|'[^']*'|[^(),;:'\s]+|:[^(),;\s]*", tree)
    i = 0
    nodes, tips = {}, []

    def read():
        nonlocal i
        tip = labels[i] != "("
        if tip:
            name = labels[i]
            i += 1
            members = frozenset([len(tips)])
            tips.append(name)
        else:
            i += 1
            children = [read()]
            while labels[i] == ",":
                i += 1
                children.append(read())
            assert labels[i] == ")"
            i += 1
            members = frozenset().union(*children)
            annotation = ""
            if labels[i][0] not in "),;:":
                annotation = labels[i].strip("'")
                i += 1
            nodes[members] = annotation
        if labels[i].startswith(":"):
            i += 1
        return members

    nd = read()
    assert len(nd) == len(tips) and labels[i:] == [";"]
    return nodes, tips


def extract(data, pristine, extra):
    """Use only the listed author trees, manifests, table and ENA registration fields."""
    hashes = []

    def read(path, member=""):
        if member:
            with zipfile.ZipFile(path) as z:
                blob = z.read(member)
        else:
            blob = path.read_bytes()
        hashes.append({"file": path.name, "member": member, "sha256": hashlib.sha256(blob).hexdigest()})
        return blob

    def manifest(path):
        return [
            dict(line=i, **r)
            for i, r in enumerate(
                csv.DictReader(io.StringIO(read(path).decode()), delimiter="\t"), start=2
            )
        ]

    def only(values):
        (val,) = values
        return val

    def as_clades(raw, ids):
        return {frozenset(ids[i] for i in c): label for c, label in raw.items()}

    catalog, matches, K, Z, focus, A, checks = (
        data[f] for f in ["catalog", "matches", "K", "Z", "focus", "A", "checks"]
    )
    kj = pristine / "kew"
    runs = manifest(kj / "sequence_manifest.txt")
    vouchers = manifest(kj / "specimen_manifest.txt")
    revised = manifest(extra / "revised_specimen_nomenclature.4.0.txt")
    tree = lambda short: parse(read(kj / f"treeoflife.{short}4.0.tree").decode())
    raw, tips = tree("all_support_values.")
    assert len(set(tips)) == len(tips) == 20485
    ids = {
        label: ("out" + str(i) if i <= 10 else f"k4-s{i - 10:05d}") for i, label in enumerate(tips, 1)
    }
    for label, s in ids.items():
        if s in catalog and catalog[s][10]:
            assert label.endswith("_" + catalog[s][10].replace(", ", "_"))
    support = as_clades(raw, [ids[v] for v in tips])
    assert all(v in support for v in K.values() if len(v) > 1)
    additional = []
    for tag in ("", "wastral."):
        other, order = tree(tag)
        assert len(set(order)) == len(order) and set(order) == set(ids)
        scores = as_clades(other, [ids[v] for v in order])
        assert scores.keys() == support.keys()
        additional.append(scores)
    stats = {n: (q, pp) for p, n, s, q, pp in data["k"]}
    score_table = []
    for n, b in checks:
        c = K[b]
        a = dict(field.split("=") for field in support[c].strip("[]").split(";"))
        assert stats[b] == (float(a["q1"]), float(a["localPP"]))
        score_table.append(
            dict(
                node=n,
                branch=b,
                astral_iv=additional[0][c],
                wastral=additional[1][c],
                **{k: a[k] for k in ("q1", "q2", "q3", "localPP")},
            )
        )

    xlsx = read(pristine / "Figures_tables_files.zip", "Figures_tables_files/Supplementary_Tables.xlsx")
    with zipfile.ZipFile(io.BytesIO(xlsx)) as book:
        strings = ["".join(s.itertext()) for s in ET.fromstring(book.read("xl/sharedStrings.xml"))]
        sheet = ET.fromstring(book.read("xl/worksheets/sheet1.xml"))
    table = {}
    for row in sheet.findall(".//{*}row"):
        r = {"line": row.get("r")}
        if int(r["line"]) <= 3:
            continue
        for cell in row:
            key = cell.get("r").rstrip("0123456789")
            value = cell.findtext("{*}v")
            if key in {"A", "B", "J", "Q", "U", "AB", "AE"} and value:
                r[key] = strings[int(value)] if cell.get("t") == "s" else value
        if "A" in r:
            assert r["A"] not in table
            table[r["A"]] = r
    sid = {r["AE"]: s for s, r in table.items()}
    assert len(sid) == len(table)

    def ztree(name):
        return parse(read(pristine / "Trees.zip", "Trees/" + name + ".tre").decode())

    bnodes, btips = ztree("1_backbone_tree")
    backbone = {sid[t] for t in btips}
    assert len(backbone) == len(btips) and backbone == {s for s, r in table.items() if r["AB"] == "1"}
    labelled, ztips = ztree("2_global_tree")
    original, otips = ztree("2_global_tree_original_label")
    assert set(otips) == set(table) == {sid[t] for t in ztips}
    clades = as_clades(labelled, [sid[t] for t in ztips])
    full = as_clades(original, otips)
    # The numeric tree has a different root. Check unrooted splits against it.
    z_all = frozenset(table)
    assert all(v in clades and (v in full or z_all - v in full) for v in Z.values() if len(v) > 1)
    selected = sorted(backbone & set(catalog))
    print(f"Z24 backbone {len(backbone)} tips, {len(selected)} in catalog, global {len(otips)}")
    sample_table, links = [], {}
    for s, n in focus.items():
        name, run = catalog[s][4], catalog[s][10]
        klabel = tips[int(s[4:]) + 9]
        assert klabel.endswith("_" + name.replace(" ", "_") + "_" + run)
        meta = only(r for r in runs if r["Sequence_ID"] == run)
        assert meta["Species_name"] == name
        voucher = only(r for r in vouchers if r["Species_name"] == name)
        changes = [
            r["Old_species_name"]
            for r in revised
            if r["Sequence_ID"] == run and r["New_species_name"] == name
        ]
        u = matches["unit"].get(s, "")
        z = table.get(u, {})
        if u:
            assert z["J"] == catalog[u][4] and z["U"] == run
        e = only(csv.DictReader(io.StringIO(read(extra / (run + ".tsv")).decode()), delimiter="\t"))
        assert e["run_accession"] == run
        kp = [
            r[1]
            for r in catalog.values()
            if r[3] == "onekp" and r[10] == e["secondary_sample_accession"]
        ]
        if kp:
            links[run] = only(kp).removeprefix("1kp-")
            assert e["sample_title"].endswith(" " + links[run])
        sample_table.append(
            dict(
                node=n,
                K=s,
                K_label=klabel,
                K_line=meta["line"],
                K_source=meta["Project_name"],
                K_voucher_line=voucher["line"],
                K_collection=voucher["Collection_ID"],
                K_specimen=voucher["Specimen_ID"],
                K_previous="|".join(changes),
                Z=u,
                Z_line=z.get("line", ""),
                Z_source=z.get("B", ""),
                Z_name=z.get("J", ""),
                Z_herbarium=z.get("Q", ""),
                Z_backbone=z.get("AB", ""),
                OneKP=links.get(run, ""),
                ENA_voucher_present=int(bool(e["specimen_voucher"])),
                **{k: e[k] for k in ENA},
            )
        )

    # Count all descendants in the original trees for prespecified pairs.
    pairs, common, histories = [], [], []

    def pairs_in(source, nodes, names):
        for a, b in [
            (4756, 2),
            (4756, 4758),
            (11525, 11584),
            (15148, 15820),
            (15148, 15821),
            (15820, 15821),
            (9674, 9680),
        ]:
            s, t = f"k4-s{a:05d}", f"k4-s{b:05d}"
            if s in names and t in names:
                cover = min(len(c) for c in nodes if {names[s], names[t]} <= c)
            else:
                cover = ""
            pairs.append(
                {
                    "source": source,
                    "K1": s,
                    "K2": t,
                    "tip1": names.get(s, ""),
                    "tip2": names.get(t, ""),
                    "mrca_tips": cover,
                }
            )

    pairs_in("Z24_global", clades, matches["unit"])
    bb = as_clades(bnodes, [sid[t] for t in btips])
    pairs_in("Z24_backbone", bb, {k: u for k, u in matches["unit"].items() if u in backbone})
    for version in ("2.1", "3.0", "4.0"):
        if version == "4.0":
            nodes, labels, mr = raw, tips, runs
        else:
            nodes, labels = parse(read(extra / f"treeoflife.{version}.tree").decode())
            mr = manifest(extra / f"sequence_manifest.{version}.txt")
        unique = defaultdict(list)
        for i, label in enumerate(labels):
            unique[label.split("_")[-1]].append(i)
        if version != "4.0":
            # One-to-one, single run on both sides. No multi-run suffix matches.
            assert not any(re.search(r"[SED]RR\d+_[SED]RR\d+$", l) for l in labels)
            run_to_k = defaultdict(list)
            for s in data["F"]:
                key = catalog[s][10]
                if re.fullmatch("[SED]RR[0-9]+", key):
                    run_to_k[key].append(s)
            shared = {
                ss[0]: unique[r][0]
                for r, ss in run_to_k.items()
                if len(ss) == 1 and len(unique[r]) == 1
            }
            for n, a in A.items():
                use = dict(shared)
                for s in sorted(a & focus.keys()) if len(a) <= 3 else ():
                    alias = links.get(catalog[s][10])
                    if alias and s not in use:
                        use[s] = only(unique[alias])
                target = a & use.keys()
                if len(target) < 2:
                    continue
                near_k = K[mrca(K, target)]
                old_target = {use[x] for x in target}
                near_old = min((c for c in nodes if old_target <= c), key=len)
                common.append(
                    {
                        "node": n,
                        "release": version,
                        "total_direct": len(shared),
                        "in_A_direct": len(a & shared.keys()),
                        "in_A_OneKP": len(use) - len(shared),
                        "old_extra": len((near_old - old_target) & set(use.values())),
                        "K4_extra": len((near_k - target) & use.keys()),
                    }
                )
            # For this pair only, Kew 4.0 adds a run for T. austinensis.
            names = {s: labels[i] for s, i in shared.items()}
            for run, code in links.items():
                s = only(run_to_k[run])
                names[s] = labels[only(unique[code])]
            assert "ERR4179984" in catalog["k4-s00002"][10].split(", ")
            names["k4-s00002"] = labels[only(unique["ERR4179984"])]
        else:
            names = {s: label for label, s in ids.items()}
        pair_labels = set(names.values())
        # Duplicate non-focal 2.1 tip labels must still count as distinct leaves.
        pair_keys = [l if l in pair_labels else "other" + str(i) for i, l in enumerate(labels)]
        assert len(set(pair_keys)) == len(labels)
        pairs_in("Kew_" + version, as_clades(nodes, pair_keys), names)
        for n, a in A.items():
            if len(a) > 3:
                continue
            hit, codes = set(), []
            for s in sorted(a):
                run = catalog[s][10]
                options = {run, links.get(run, run)}
                indices = [i for i, label in enumerate(labels) if label.rsplit("_", 1)[-1] in options]
                if indices:
                    i = only(indices)
                    hit.add(i)
                    code = labels[i].rsplit("_", 1)[-1]
                    rec = only(r for r in mr if r["Sequence_ID"] == code)
                    assert labels[i].endswith("_" + rec["Species_name"].replace(" ", "_") + "_" + code)
                    codes.append(code)
                else:
                    codes.append("-")
            cover = min(len(c) for c in nodes if hit <= c) if len(hit) == len(a) else ""
            histories.append(
                {
                    "node": n,
                    "release": version,
                    "total_tips": len(labels),
                    "member_ids": ",".join(sorted(a)),
                    "source_keys": ",".join(codes),
                    "found": len(hit),
                    "mrca_tips": cover,
                }
            )
    return {
        "backbone.txt": ("\n".join(selected) + "\n").encode(),
        "history.tsv": formatted(histories),
        "registration.tsv": formatted(sample_table),
        "supports.tsv": formatted(score_table),
        "pairs.tsv": formatted(pairs),
        "shared.tsv": formatted(common),
        "originals.tsv": formatted(hashes),
    }


def check_sources(data, inputs):
    def records(name):
        return list(csv.DictReader(io.StringIO(inputs[name + ".tsv"].decode()), delimiter="\t"))

    catalog = data["catalog"]
    backbone = set(inputs["backbone.txt"].decode().splitlines())
    assert len(backbone) == 1324
    assert backbone <= max(data["Z"].values(), key=len)
    scores = records("supports")
    stats = {n: (q, pp) for p, n, s, q, pp in data["k"]}
    assert [(r["node"], r["branch"]) for r in scores] == list(data["checks"])
    for row in scores:
        assert stats[row["branch"]] == (float(row["q1"]), float(row["localPP"]))
    samples = records("registration")
    assert [r["K"] for r in samples] == list(data["focus"])
    for r in samples:
        s, z = r["K"], r["Z"]
        assert data["focus"][s] == r["node"] and data["matches"]["unit"].get(s, "") == z
        assert catalog[s][10] == r["run_accession"]
        if z:
            assert catalog[z][4] == r["Z_name"] and int(r["Z_backbone"]) == int(z in backbone)
        if r["OneKP"]:
            assert catalog["1kp-" + r["OneKP"]][10] == r["secondary_sample_accession"]
    for row in records("history"):
        a = data["A"][row["node"]]
        assert row["member_ids"].split(",") == sorted(a)
        if row["release"] == "4.0":
            assert len(data["K"][mrca(data["K"], a)]) == int(row["mrca_tips"])
    for r in records("pairs"):
        if r["source"] in ("Z24_global", "Kew_4.0"):
            source = "K" if r["source"] == "Kew_4.0" else "Z"
            tree = data[source]
            pair = {data["matches"]["full" if source == "K" else "unit"][r[f"K{i}"]] for i in (1, 2)}
            assert int(r["mrca_tips"]) == len(tree[mrca(tree, pair)])


def main():
    if not __debug__:
        raise SystemExit("Do not disable assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo", type=Path, default=Path.cwd())
    parser.add_argument("--pristine", type=Path)
    parser.add_argument("--extra", type=Path)
    parser.add_argument("--out", type=Path, help="new directory only")
    args = parser.parse_args()
    if bool(args.pristine) != bool(args.extra):
        parser.error("Supply --pristine and --extra together")
    data = load(args.repo)
    if args.pristine:
        inputs = extract(data, args.pristine, args.extra)
    else:
        names = (
            "backbone.txt history.tsv registration.tsv supports.tsv pairs.tsv shared.tsv originals.tsv"
        )
        inputs = {n: (HERE / "sources" / n).read_bytes() for n in names.split()}
    check_sources(data, inputs)
    results = projected(data, inputs)
    if args.out:
        args.out.mkdir()
    for folder, tables in [("sources", inputs), ("results", results)]:
        if args.out:
            (args.out / folder).mkdir()
        for name, blob in tables.items():
            if args.out:
                (args.out / folder / name).write_bytes(blob)
            else:
                assert (HERE / folder / name).read_bytes() == blob, f"{folder}/{name}"
    action = "wrote" if args.out else "verified"
    basis = "author files + repository" if args.pristine else "frozen extracts + repository"
    print(f"{action}: 8 groups, 20 rival branches, 60 comparisons, 20 sample links ({basis})")


if __name__ == "__main__":
    main()
