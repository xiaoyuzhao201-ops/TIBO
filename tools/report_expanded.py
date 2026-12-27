"""Trace interrupted APG V labels on the expanded release without reading a build."""
import argparse
from collections import Counter
import csv
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from tibo.systematics import DATA, check_file, ensure, tsv
from tibo.systematics.classify import Classification
from tibo.systematics.compare import overlap
from tibo.systematics.reuse import link_runs


def check_sources(folder, samples, raw):
    # Optional local originals: two metadata lists and three annotated Newick trees only.
    manifest = json.loads((DATA / "kew4" / "manifest.json").read_text())
    for r in manifest["source_files"]:
        path = folder / r["url"].split("/")[-1]
        ensure(check_file(path) == r["sha256"], str(path))
    from tools.extract_kew4 import extract
    nodes, tips = extract(folder)
    ensure(len(nodes) == len(raw.pre) and len(tips) == len(samples), "release size")
    for n in nodes:
        ensure(all(raw.records[n["id"]][k] == v for k, v in n.items()), n["id"])
    for tip in tips:
        ensure(samples[tip["sample"]]["label"] == tip["label"], tip["sample"])
    with (folder / "sequence_manifest.txt").open(encoding="utf-8-sig") as f:
        records = list(csv.DictReader(f, delimiter="\t"))
    with (folder / "specimen_manifest.txt").open(encoding="utf-8-sig") as f:
        vouchers = {(r["Species_name"], r["Voucher_information"], r["Specimen_ID"])
                    for r in csv.DictReader(f, delimiter="\t")}
    for s, v in samples.items():
        src = records[int(v["manifest_row"]) - 2]
        ensure(src["Species_name"] == v["manifest_name"] and src["Sequence_ID"] == v["accession"], s)
        if v["voucher"] not in ("", "-"):
            ensure((v["manifest_name"], v["voucher"], v["specimen_id"]) in vouchers, s)


def audit(c):
    tree, raw = c.tibo, c.trees["kew4"]
    meta = c.samples["kew4"]
    index = {(r["study"], r["field"], r["label"]): r for r in c.audit}
    decisions = {r["node"]: r for r in c.decisions}
    projections = {(r["node"], r["other_study"]): r for r in c.alignments}
    probes = {}
    for key in c.probes:
        other = c.samples[key.removeprefix("run_")]
        a, b = link_runs(meta, other) if key.startswith("run_") else overlap(meta, other, "strict")
        inverse = {v: k for k, v in b.items()}
        probes[key] = {s: inverse[v] for s, v in a.items()}
    runs = {r["left"]: r for r in c.run_links if r["pair"] == "kew4-nuclear" and r["both_exclusive"]}

    def ref(s):
        v = meta[s]
        pair = runs.get(s)
        link = (pair["right"] + "@" + pair["runs"]) if pair else "-"
        return "|".join([s, v["scientific_name"], v["ref_family"], str(v["manifest_row"]), v["accession"], link])

    for (study, field, label), row in index.items():
        if study != "tibo" or field not in ("ref_order", "ref_family") or row["status"] != "interrupted":
            continue
        g = {s for s, v in meta.items() if v[field] == label}
        m = tree.mrca(g)
        ensure(m == row["mrca"] and tree.n(m) == row["total"], label)
        count = Counter(k for s in g for k in tree.path(tree.leaf[s]))
        blocks = sorted((k for k in count if count[k] == tree.n(k)
                         and count[tree.parent[k]] < tree.n(tree.parent[k])), key=tree.bounds.get)
        ensure(len(blocks) == row["blocks"], label)
        orig = index["kew4", field, label]
        peers = [index[p, field, label] for p in c.studies[1:]]
        for k in row["definite_crossing"].split(","):
            inside = set(tree.descendants(k))
            ensure(tree.parent[k] == m and inside == set(raw.descendants(k)), k)
            abc = (inside & g, {s for s in inside - g if meta[s][field]}, g - inside)
            ensure(all(abc) and decisions[k]["retained"], k)
            num = raw.records[k]
            out = dict(release=c.release, field=field, label=label, n=len(g),
                       raw_mrca=orig["mrca"], raw_crossings=orig["definite_crossing"],
                       mrca=m, total=tree.n(m), unknown_extra=row["unknown_extra"],
                       mrca_q1=raw.records[m]["q1"], mrca_pp1=raw.records[m]["pp1"],
                       blocks=";".join(f"{b}:{count[b]}" for b in blocks),
                       crossing=k, cluster_id=c.identifiers[k], decision=decisions[k]["decision"],
                       **{f:num[f] for f in ("q1", "q2", "q3", "pp1", "wastral", "astral_iv", "f1", "f2", "f3")})
            for tag, subset in zip("ABD", abc):
                selected = sorted(subset, key=tree.position.get)
                out[tag] = len(subset)
                out[tag+"_examples"] = ";".join(ref(s) for s in (selected if len(subset) <= 5 else selected[:1]))
            out["other_scope"] = ";".join(f"{v['study']}:{v['status']}:{v['n']}" for v in peers)
            for key, refs in probes.items():
                matched = [z & refs.keys() for z in abc]
                other = c.samples[key.removeprefix("run_")]
                same = [sum((other[refs[s]][field] == label if j != 1 else
                             bool(other[refs[s]][field]) and other[refs[s]][field] != label) for s in z)
                        for j, z in enumerate(matched)]
                out[key] = ":".join((decisions[k][key], ",".join(str(len(z)) for z in matched),
                                     ",".join(map(str, same))))
            for key in ("nuclear", "run_nuclear"):
                peer = projections.get((k, key), {})
                out[key+"_peer"] = peer.get("other_nodes", "")
                out[key+"_path"] = peer.get("nuclear_path", "")
            yield out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--originals", type=Path, help="Offline folder with the five Kew release files")
    args = parser.parse_args()
    model = Classification("kew4")
    if args.originals:
        check_sources(args.originals, model.samples["kew4"], model.trees["kew4"])
    sys.stdout.write(tsv(audit(model)))
