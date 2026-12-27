"""Downstream label audit. Never use names to select, reject or move an edge."""
import argparse
from collections import Counter, defaultdict
from pathlib import Path
import sys

BASE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(BASE))
from tibo.systematics import rows, tsv, ensure
from tibo.systematics.tree import Index

DATA = BASE / "data"
INFER = DATA / "inference"
OUT = BASE / "docs/research"
FIELDS = ("ref_order", "ref_family")
PEERS = ("nuclear", "chen", "onekp")


def read_tree(path, raw, decisions, meta):
    kept = {k for k, r in decisions.items() if r["retained"] == "1"}
    tree = Index(raw.contraction(kept))
    ids = {k: r["id"] for k, r in decisions.items()}
    ids[""] = ""
    ensure([(ids[k], ids[tree.parent[k]], meta.get(tree.records[k]["sample"], {}).get("id", ""), k)
            for k in tree.pre] == [(r["id"], r["parent"], r["sample"], r["source_node"])
                                   for r in rows(path / "tibo.tsv")], str(path))
    return tree


def classify(t, group, unknown):
    counts = Counter(k for s in group for k in t.path(t.leaf[s]))
    pure = {k for k, v in counts.items() if v == t.n(k)}
    blocks = {k for k in pure if t.parent[k] not in pure}
    m = max((k for k in counts if counts[k] == len(group)), key=t.depth.get)
    total = t.n(m)
    missing = len(unknown.intersection(t.descendants(m)))
    mixed = [k for k in t.children[m] if 0 < counts[k] < t.n(k)]
    cross = [k for k in mixed if any(s not in group and s not in unknown for s in t.descendants(k))]
    status = ("singleton" if len(group) == 1 else "clade" if total == len(group) else
              "interrupted" if cross else "incomplete" if missing else "unresolved")
    result = dict(status=status, n=len(group), mrca=m, total=total, extra=total-len(group),
                  blocks=len(blocks), unknown_extra=missing, crossing=",".join(mixed),
                  definite_crossing=",".join(cross))
    # Diagnostic only: minimise |target symmetric difference descendants|.
    distances = {k: len(group)+t.n(k)-2*v for k, v in counts.items()}
    best = min(distances.values())
    closest = sorted(k for k in counts if distances[k] == best)
    return result, closest, blocks


def main(root, check):
    fit, old = root / "inferred", root / "locus"
    meta = {r["sample"]: r for r in rows(root / "sources/kew4-samples.tsv")}
    labels = defaultdict(set)
    for s, record in meta.items():
        for f in FIELDS:
            labels[f, record[f]].add(s)
    ref = {(r["study"], r["field"], r["label"]): r for p in (old, fit)
           for r in rows(p / "groups.tsv") if r["field"] in FIELDS}
    zh = defaultdict(list)
    for r in rows(DATA / "zh_names.tsv"):
        zh[r["latin"]].append(r["zh"])
    a = Index(rows(DATA / "kew4/kew4.tsv.gz"))
    b = Index(rows(INFER / "scores/candidate.tsv.gz"))
    ensure(a.leaf.keys() == b.leaf.keys() == meta.keys() and len(meta) == 20475, "sample mismatch")
    da, db = [{r["node"]: r for r in rows(p / "branches.tsv")} for p in (old, fit)]
    g9, g10 = read_tree(old, a, da, meta), read_tree(fit, b, db, meta)
    ensure([tuple(r.values()) for r in rows(INFER / "hierarchy.tsv.gz")] ==
           [(r["id"], r["parent"], r["sample"], r["source_node"]) for r in rows(fit / "tibo.tsv")],
           "frozen G10 hierarchy")
    starts = defaultdict(dict)
    for r in rows(INFER / "scores/starts.tsv.gz"):
        if r["edge"]:
            starts[r["node"]][r["start"]] = r["strict_after_any_one"]
    keep = {b.root, *b.leaf.values()}
    loci = [r["locus"] for r in rows(INFER / "fitted.tsv")]
    ensure(["omit."+k for k in loci] == [r["test"] for r in rows(INFER / "omissions/searches.tsv")
           if r["test"].startswith("omit.") and r["test"][5:].isdigit()], "omission order")
    parent_scores = {}
    for r, omit in zip(rows(INFER / "scores/evidence.tsv.gz"),
                       rows(INFER / "omissions/branches.tsv.gz"), strict=True):
        k = r["node"]
        d = db[k]
        ensure(omit["node"] == k and r["q_ab"] == d["q1"] == b.records[k]["q1"]
               and r["decisive"] == d["decisive"] and omit["loo"].count("F") == int(d["forced"]),
               "score mismatch " + k)
        valid = (r["strict_after_any_one"] == "1" and len(starts[k]) == 3
                 and all(v == "1" for v in starts[k].values()) and d["forced"] == "353")
        ensure(valid == (d["local_gate"] == "candidate") and
               (valid and all(d[p] != "conflict" for p in PEERS)) == (k in g10.parent), k)
        if valid:
            keep.add(k)
        if any(not b.children[child] for child in b.children[k]):
            parent_scores[k] = dict(
                parent_decisive_loci=",".join(locus for locus, state in zip(loci, r["states"], strict=True)
                                               if state != ".") if int(d["decisive"]) <= 3 else "",
                parent_not_forced=",".join(locus+"="+state for locus, state in zip(loci, omit["loo"], strict=True)
                                            if state != "F"))
    local = Index(b.contraction(keep))
    links = {p: {} for p in PEERS}
    for r in rows(fit / "material-links.tsv"):
        links[r["study"]][r["sample"]] = r["peer"]
    stages = dict(kew4=a, locus=g9, candidate=b, local=local, inferred=g10)
    names, edges, witnesses, samples = [], [], [], []
    for f in FIELDS:
        keys = sorted(label for study, field, label in ref if field == f and study == "inferred")
        ensure(len(keys) == (66 if f == "ref_order" else 407), f)
        for label in keys:
            g, unknown = labels[f, label], labels[f, ""]
            key = dict(field=f, label=label, zh="|".join(dict.fromkeys(zh[label])), n=len(g))
            out = dict(key)
            metrics, near, blocks = {}, {}, {}
            for stage, tree in stages.items():
                info, near[stage], blocks[stage] = classify(tree, g, unknown)
                metrics[stage] = info
                if stage != "local":
                    source = ref[stage, f, label]
                    ensure(all(str(v) == source[k] for k, v in info.items()), str((source, info)))
                out.update({stage+"_"+k: v for k, v in info.items() if k != "n"})
            changed = out["locus_status"] != out["inferred_status"]
            out["changed"] = int(changed)
            for stage, dec in (("locus", da), ("candidate", db), ("inferred", db)):
                m = metrics[stage]["mrca"]
                out[stage+"_id"] = dec[m]["id"]
                out[stage+"_decision"] = dec[m]["decision"]
            out["same_mrca_set"] = int(out["locus_id"] == out["inferred_id"])
            out["same_blocks"] = int({da[k]["id"] for k in blocks["locus"]} ==
                                     {db[k]["id"] for k in blocks["inferred"]})
            names.append(out)
            if not changed and out["inferred_status"] != "interrupted":
                continue
            focus = defaultdict(set)
            for stage in ("locus", "candidate", "inferred"):
                tree, m = stages[stage], metrics[stage]
                for k in filter(None, m["definite_crossing"].split(",")):
                    h = set(tree.descendants(k))
                    parts = (g & h, h - g - unknown, g - h)
                    evidence = dict(key, stage=stage, node=k)
                    for tag, part in zip("ABD", parts):
                        evidence[tag] = len(part)
                        evidence[tag+"_sample"] = min(part)
                        evidence[tag+"_name"] = meta[min(part)]["scientific_name"]
                        for p in PEERS:
                            evidence[tag+"_"+p] = len(part & links[p].keys())
                    witnesses.append(evidence)
                for k in near[stage]:
                    h = set(tree.descendants(k))
                    if len(h ^ g) <= 6:
                        for s in h ^ g:
                            focus[s].add(stage + ("_extra" if s in h else "_outside") + "@" + k)
            for s in sorted(focus):
                r = meta[s]
                k = b.parent[b.leaf[s]]
                samples.append(dict(key, sample=s, scientific_name=r["scientific_name"],
                                    accession=r["accession"], voucher=r["voucher"], specimen=r["specimen_id"],
                                    ref_family=r["ref_family"], differences=",".join(sorted(focus[s])),
                                    **{p: links[p].get(s, "") for p in PEERS}, candidate_parent=k,
                                    parent_size=b.n(k), parent_decision=db[k]["decision"],
                                    parent_q=db[k]["q1"], parent_decisive=db[k]["decisive"],
                                    retained_parent=g10.parent[g10.leaf[s]], **parent_scores[k]))
            for stage, dec in (("locus", da), ("candidate", db), ("inferred", db)):
                tree, m = stages[stage], metrics[stage]
                roles = defaultdict(list)
                roles[m["mrca"]].append("M")
                for k in filter(None, m["definite_crossing"].split(",")):
                    roles[k].append("crossing")
                for k in near[stage]:
                    roles[k].append("closest")
                for k in sorted(roles):
                    d = dec[k]
                    h = set(tree.descendants(k))
                    edges.append(dict(key, stage=stage, role=",".join(roles[k]), node=k, id=d["id"],
                                      inside=len(h & g), extra=len(h - g), outside=len(g - h),
                                      **{z: d.get(z, "") for z in ("decision", "q1", "decisive", "gcf",
                                         "min_without_one", "forced", "conditional", "absent", *PEERS)},
                                      other_starts=",".join(starts.get(k, {})),
                                      **{p+"_n": len(h & links[p].keys()) for p in PEERS}))
    cross_index = defaultdict(list)
    for r in rows(fit / "crossings.tsv"):
        cross_index[r["node"]].append(r)
    peer_checks = []
    for r in names:
        if r["local_status"] == r["inferred_status"]:
            continue
        for k in (r["local_definite_crossing"] or r["local_mrca"]).split(","):
            ensure(k in cross_index and k not in g10.parent, k)
            for case in cross_index[k]:
                peer_checks.append(dict(field=r["field"], label=r["label"], g9=r["locus_status"],
                                        local=r["local_status"], g10=r["inferred_status"], **case))
    context = [r for r in names if not (r["same_mrca_set"] and r["same_blocks"])]
    for tag, table in (("peers", peer_checks), ("names", names), ("scope", context), ("changes", [r for r in names if r["changed"]]),
                       ("edges", edges), ("crossings", witnesses), ("samples", samples)):
        path = OUT / ("77-" + tag + ".tsv")
        body = tsv(table)
        if check:
            ensure(path.read_text(encoding="utf-8") == body, str(path))
        else:
            path.write_text(body, encoding="utf-8")
        print(path.name, len(table))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", type=Path, default=BASE / "build/angiosperms")
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    main(args.root, args.check)
