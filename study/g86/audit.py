"""Verify G86 via G62 first splits, independent record filters, and literal one-leaf insertions."""

import sys
from collections import Counter
from hashlib import sha256
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT))
from study.g40.constraints.history import check, read
from study.g62.independent import pareto
from study.g62.independent.slices import restrict
from study.g83.audit import independently
from study.marine_inputs.inputs import load


def verify(chen, folder):
    records = load(ROOT, chen)
    target = next(r["g27"] for r in records if r["record"] == "tbm000134")
    shape = next(v for (p, l, rep), v in pareto.data() if p == "g40" and l == "strict" and not rep)
    domains = {
        t: {
            r["block"]: frozenset(r["owners"].split(","))
            for r in read(HERE.parent / "g77/results/domains.tsv")
            if r["profile"] == t
        }
        for t in ("d4", "d5")
    }
    reference = {"d4": Counter(), "d5": Counter()}
    for r in read(HERE.parent / "g77/results/spectrum.tsv"):
        if r["root"] == "0" and r["measure"] == "trees" and r["profile"] in domains:
            reference[r["profile"]][int(r["score"]), r["optima"]] = int(r["count"])
    old, current = reference.values()
    original_new = current.keys() - old.keys()
    query = 6, "0,2,4|0,3,3|0,5,1"
    obs = {r["g27"]: int(r["marine"]) for r in records if r["marine"]}
    candidates = {r["unit"]: r for r in read(folder / "candidates.tsv")}
    expected = {(r["policy"], r["action"], r["unit"]): r for r in read(folder / "changes.tsv")}
    for label in ["no_same_name", "direct"]:
        base = {
            r["g27"]: int(r["marine"])
            for r in records
            if r["marine"]
            and (r["material_direct"] == "1" if label == "direct" else r["match"] != "same_name")
        }
        base[target] = 1
        for u in sorted(obs.keys() - base.keys()):
            entries = sorted(
                (r for r in records if r["g27"] == u and r["marine"]), key=lambda r: r["record"]
            )
            for col, field in [("records", "record"), ("methods", "match"), ("donors", "donor")]:
                check(
                    candidates[u][col].split(",") == [r[field] or "-" for r in entries], "candidate"
                )
            needed = False
            for action in ["restore", "reverse", "mask_native"]:
                if action == "mask_native":
                    if not needed:
                        continue
                    states = obs.copy()
                    del states[u]
                else:
                    states = base.copy()
                    states[u] = obs[u] ^ int(action == "reverse")
                row = expected.pop((label, action, u))
                groups = {}
                for k, d in domains.items():
                    scores = independently(shape, d, states)
                    groups[k] = scores
                    digest = sha256()
                    for (s, v), n in sorted(scores.items()):
                        digest.update(f"{s}\t{v}\t{n}\n".encode())
                    check(
                        row["sha_" + k] == digest.hexdigest()
                        and len(scores) == int(row[k])
                        and scores[query] == int(row["target_" + k]),
                        "weights",
                    )
                a, b = groups.values()
                added = b.keys() - a.keys()
                needed |= query in added
                check(
                    (
                        len(added),
                        len(added & original_new),
                        query in added,
                        added == original_new,
                        a.keys() == old.keys() and b.keys() == current.keys(),
                        a == old and b == current,
                    )
                    == tuple(
                        int(row[k])
                        for k in (
                            "added",
                            "common",
                            "hit",
                            "exact_extra",
                            "exact_sets",
                            "exact_counts",
                        )
                    ),
                    "support",
                )
        print(label, "verified", flush=True)
    check(not expected, "unverified cases")


if __name__ == "__main__":
    with restrict(1, 1, True):
        verify(Path(sys.argv[1]), Path(sys.argv[2]) if len(sys.argv) > 2 else HERE / "results")
