"""Audit the three interrupted PAFTOL orders and residual TIBO families after a build."""
from collections import Counter, defaultdict
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from tibo.systematics import DEFAULT, GEN, ensure, rows, tsv
from tibo.systematics.tree import Index


def audit(base=DEFAULT):
    groups = list(rows(base / "groups.tsv"))
    selected = [(r["field"], r["label"]) for r in groups
                if (r["study"] == "nuclear" and r["field"] == "ref_order" and r["crossing"])
                or (r["study"] == "tibo" and r["field"] == "ref_family" and r["status"] == "interrupted")]
    branches = {r["node"]: r for r in rows(base / "branches.tsv")}
    overlap = defaultdict(set)
    for r in rows(base / "name-links.tsv"):
        if r["pair"].startswith("nuclear-"):
            overlap[r["pair"].split("-")[1]].add(r["left"])
    report = []
    for study in ("nuclear", "tibo", "plastid", "chen", "onekp"):
        source = "nuclear" if study == "tibo" else study
        meta = {r["sample"]: r for r in rows(base / f"sources/{source}-samples.tsv")}
        raw = Index(rows(GEN / f"{source}.tsv.gz"))
        tree = raw
        if study == "tibo":
            tree = Index(raw.contraction({k for k, v in branches.items() if v["retained"] == "1"}))
            exported = {r["source_node"]: r["parent"] for r in rows(base / "tibo.tsv")}
            ensure(exported == {k: branches[p]["id"] if p else "" for k, p in tree.parent.items()},
                   "TIBO parent mismatch")
        ensure(meta.keys() == tree.leaf.keys(), f"sample IDs: {study}")

        def support(k):
            if not k or not raw.children[k] or not raw.parent[k]:
                return ""
            return ",".join(f"{f}={raw.records[k][f]}" for f in ("q1", "pp1", "BP", "LPP", "lpp_percent")
                            if raw.records[k].get(f))

        for r in groups:
            field, label = r["field"], r["label"]
            if r["study"] != study or (field, label) not in selected:
                continue
            g = {s for s, v in meta.items() if v[field] == label}
            m, c = r["mrca"], r["crossing"]
            check = tree.test_group(g)
            ensure(all(str(check[f]) == r[f] for f in ("n", "mrca", "total", "extra", "blocks")), label)
            if m:
                order = tree.descendants(m)
                counts = Counter(k for s in g for k in tree.path(tree.leaf[s]))
                roots = [k for k in tree.pre if counts[k] == tree.n(k) and
                         (not tree.parent[k] or counts[tree.parent[k]] != tree.n(tree.parent[k]))]
                mixed = [k for k in tree.children[m] if 0 < counts[k] < tree.n(k)]
                ensure(len(roots) == int(r["blocks"]) and ",".join(mixed) == c, label)
            else:
                roots, mixed, order = [], [], []
            ensure(len(mixed) <= 1, f"{label}: revise report to include multiple conflicting children")
            # Count missing assignments separately. No reassignment or tree edits.
            unknown = {s for s in order if not meta[s][field]}
            definite = [k for k in mixed if set(tree.descendants(k)) - g - unknown]
            ensure(len(unknown) == int(r["unknown_extra"]) and
                   ",".join(definite) == r["definite_crossing"] and
                   bool(definite) == (r["status"] == "interrupted"), label)
            known_extra = int(r["extra"]) - len(unknown)
            conditional = r["status"]
            if unknown:
                conditional = "clade" if not known_extra else "unresolved"
                if definite:
                    conditional = "interrupted"
            blocks = []
            for k in roots:
                members = tree.descendants(k)
                example = ",".join(members if len(members) <= 8 else members[:1])
                blocks.append(f"{k}:{len(members)}:{example}")
            record = dict(r, mrca_support=support(m), pure_blocks=";".join(blocks),
                          assigned_only_status=conditional,
                          crossing_support=support(c), crossing_n="", crossing_extra="",
                          witness_in="", witness_extra="", witness_out="", decision="", projections="",
                          flags=",".join(s for s in order if s in g and
                                         (meta[s].get("review_flag") or meta[s].get("possible_issues"))))
            if c:
                inside = set(tree.descendants(c))
                ensure(inside & g and inside - g and g - inside, label)

                def witness(subset):
                    s = min(subset, key=tree.position.get)
                    v = meta[s]
                    return f"{s}:{v['scientific_name']}:{v[field] or '?'}"

                record.update(crossing_n=len(inside & g), crossing_extra=len(inside - g),
                              witness_in=witness(inside & g), witness_extra=witness(inside - g),
                              witness_out=witness(g - inside))
                if source == "nuclear":
                    b = branches[c]
                    ensure(int(b["sample_count"]) == len(inside), c)
                    ensure(all(b[f] == raw.records[c][f] or float(b[f]) == float(raw.records[c][f])
                               for f in ("q1", "pp1")), c)
                    record.update(decision=b["decision"], projections=";".join(
                        f"{k}:{b[k]}:{len(inside & g & names)},{len((inside-g) & names)},{len((g-inside) & names)}"
                        for k, names in sorted(overlap.items())))
            report.append(record)
    ensure(len(report) == 5 * len(selected), "missing study")
    return sorted(report, key=lambda r: selected.index((r["field"], r["label"])))


if __name__ == "__main__":
    sys.stdout.write(tsv(audit()))
