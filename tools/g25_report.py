"""Trace cohort membership and selection effects in the G25 nearest-exterior study."""

import argparse
import sys
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from tibo.benchmark import registrations, sources
from tibo.exterior import G23, G24, G25, combined, sided
from tibo.systematics import dump, ensure, rows, tsv


def original(key, archive=G25):
    return rows(archive / "results" / (key + ".tsv.gz"))


def root_changes(layer):
    old = list(original(layer, G24))
    new = list(original(layer))
    root = old[0]["id"]
    ensure(root == new[0]["id"] and not old[0]["parent"] and not new[0]["parent"], "root")
    live = {r["id"] for r in new}
    fan = Counter(r["parent"] for r in old)
    observed = {r["id"] for r in new if r["parent"] == root}
    first = {root}
    gone, kept = {}, set()
    for row in old[1:]:
        if row["parent"] not in first:
            continue
        if row["id"] in live:
            kept.add(row["id"])
        else:
            first.add(row["id"])
            gone[row["source"]] = fan[row["id"]]
    ensure(
        kept == observed and len(kept) == fan[root] + sum(k - 1 for k in gone.values()),
        "lost descendants",
    )
    return {"g24": fan[root], "g25": len(kept), "collapsed_on_root_paths": gone}


def limits(conf, observations, side):
    keys = {
        (i[k], panel)
        for i, _ in conf
        if i["policy"] == side
        for panel in sided(i["peer"])
        for k in "ab"
    }
    panels = [observations[k] for k in keys]
    least = min((int(p["usable"]) for p in panels), default="")
    scores = [p["min_xz"] for p in panels if p["min_xz"]]
    return len(keys), least, min(scores, key=float) if len(scores) == len(keys) and keys else ""


def records():
    _, anchor, index, _ = sources()
    _, masks = registrations()
    g23 = {r["node"]: r for r in original("decisions", G23)}
    g24 = {r["node"]: r for r in original("decisions", G24)}
    previous = {r["node"]: r for r in rows(G25.parent / "audits/focus.tsv")}
    ensure(
        set(previous) == {k for k, r in g23.items() if r["crossed"] == r["challenged"] == "1"},
        "G23 cohort",
    )
    seq = defaultdict(list)
    for i, v in zip(rows(G25 / "inputs/contexts.tsv.gz"), original("contexts"), strict=True):
        ensure(all(i[k] == v[k] for k in ("node", "branch", "origin", "test")), "context alignment")
        seq[i["node"]].append((i, v))
    obs = {(r["test"], r["side"]): r for r in original("evidence")}
    for r in original("disputed"):
        k = r["node"]
        group = anchor.masks[index[k]]
        contexts = seq.pop(k)
        ensure(len(contexts) == int(r["contexts"]), "missing contexts")
        old = g23[k]
        old24 = g24[k]
        in24 = old24["kew"] == "crossed" and old24["strict"] == "1"
        signal = [(v[d], v["base_on_" + d]) for _, v in contexts for d in "ab"]
        row = {
            "node": k,
            "id": r["id"],
            "members": group.bit_count(),
            "z24_units": (group & masks["nuclear", "same_unit"]).bit_count(),
            "z24_runs": (group & masks["nuclear", "literal_runs"]).bit_count(),
            "g23_cohort": int(k in previous),
            "g24_cohort": int(in24),
            "g23_halves": previous.get(k, {}).get("halves", ""),
            "g24_halves": old24["halves"] if in24 else "",
            "g23_working": old["working"],
            "g23_strict": old["challenged"],
            **{
                s: r[s]
                for s in (
                    "kew_cross",
                    "other_cross",
                    "g24_working",
                    "g24_strict",
                    "g11",
                    "g11_pass",
                    "contexts",
                    "distinct",
                    "changed",
                    "contrast",
                    "main",
                    "fresh",
                    "joint",
                    "halves",
                    "working",
                    "strict",
                )
            },
            "matched": combined(
                [base if near != "unavailable" else "unavailable" for near, base in signal]
            ),
            "counter_new_d": int(any(near == "counter" and base != "counter" for near, base in signal)),
            "counter_mask": int(any(near == base == "counter" for near, base in signal)),
            "supports_to_counter": int(("counter", "supports") in signal),
            "lost_majority_at_fixed_loci": int(
                any(near == "unresolved" and base == "supports" for near, base in signal)
            ),
        }
        for name, policy in (("full", "all"), ("unit", "same_unit"), ("runs", "literal_runs")):
            n, least, score = limits(contexts, obs, policy)
            row[name + "_panels"] = n
            row[name + "_min_loci"] = least
            row[name + "_min_xz"] = score
        yield row
    ensure(not seq, "unlinked comparison")


def changes(data):
    def ids(old):
        return sorted(r["node"] for r in old)

    def counts(seq):
        return dict(sorted(Counter(seq).items()))

    out = {}
    for layer in ("working", "strict"):
        drop = [r for r in data if r["g24_" + layer] == "1" and r[layer] == "0"]
        ensure(not any(r["g24_" + layer] == "0" and r[layer] == "1" for r in data), "gained clade")
        out[layer] = {
            "dropped": ids(drop),
            "matched": counts(r["matched"] for r in drop),
            "joint": counts(r["joint"] for r in drop),
            **{
                f: ids(r for r in drop if r[f])
                for f in (
                    "counter_new_d",
                    "counter_mask",
                    "supports_to_counter",
                    "lost_majority_at_fixed_loci",
                )
            },
            "root": root_changes(layer),
        }
    for name in ("g23", "g24"):
        group = [r for r in data if r[name + "_cohort"]]
        report = {"scope": len(group), "strict": ids(r for r in group if r["strict"] == "1")}
        for both in (False, True):
            choices = [r for r in group if not both or r["g11_pass"] == "1"]
            early = {r["node"] for r in choices if r[name + "_halves"] == "1"}
            late = {r["node"] for r in choices if r["strict"] == r["halves"] == "1"}
            report["with_g11" if both else "halves"] = {
                "original": len(early),
                "now": len(late),
                "shared": sorted(early & late),
                "left": sorted(early - late),
                "joined": sorted(late - early),
            }
        out[name] = report
    co = list(original("contexts"))
    out["shape"] = counts(r["shape"] for r in co)
    out["changed"] = counts(r["contrast"] for r in data)
    out["strict_by_coverage"] = counts(
        "all" if r["members"] == r["z24_runs"] else "subset" for r in data if r["strict"] == "1"
    )
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", type=Path, help="write into a new output directory")
    args = parser.parse_args()
    data = list(records())
    report = changes(data)
    outputs = {"branches.tsv": tsv(data), "changes.json": dump(report)}
    if args.write:
        args.write.mkdir(parents=True, exist_ok=False)
    for key, content in outputs.items():
        if args.write:
            (args.write / key).write_text(content, encoding="utf-8")
        else:
            ensure((G25 / key).read_text(encoding="utf-8") == content, "report differs: " + key)
    print(
        len(data),
        "G25 branches,",
        len(report["working"]["dropped"]),
        "working and",
        len(report["strict"]["dropped"]),
        "strict exclusions",
    )


if __name__ == "__main__":
    main()
