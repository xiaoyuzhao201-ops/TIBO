"""G27. Query the same candidate before/after a narrowly documented change.

The short verifier needs only the public repository. Supply the current G27
and three previous G23/G24/G25 transcript directories for full integer checks.
"""

import argparse
import json
from pathlib import Path

from .benchmark import deliver
from .scope_changes import study
from .scoped import BEFORE, HOME, STAGES, VERSION, stage_inputs, stage_results, tab
from .systematics import check_file, dump, ensure, rows
from .systematics.tree import Index


def verify(root=HOME, previous=None, current=None):
    ensure(bool(previous) == bool(current), "supply both editions of the integer tables")
    if previous:
        expected = json.loads((HOME / "transcripts.json").read_text())
        for stage in STAGES:
            for name, paths in (("old", previous), ("new", current)):
                ensure(
                    check_file(paths[stage] / "trials.json") == expected[stage][name],
                    f"transcripts do not match the published version ({stage}, {name})",
                )
    for stage in STAGES:
        stage_inputs(root, stage, verify=True)
        stage_results(root, stage, current, verify=True)
    facts = study(root, previous, current, stored=root / "delta")
    deliver(root / "delta", facts, True)
    print(facts["summary.json"], end="")
    print(
        VERSION,
        "full comparison of G23–G25 cells" if current else "summaries and material scopes",
        "verified. See initial/verify.py for the separate G22 replay.",
    )


def hits(folder, table, target):
    return [r for r in tab(folder, table) if target in (r["node"], r.get("id"))]


def unique(folder, table, target):
    found = hits(folder, table, target)
    ensure(len(found) == 1, "supply an internal G10 node or anchor group ID")
    return found[0]


def locate(target, root=HOME, *, details=False):
    after = unique(root / "g23/inputs", "candidates", target)
    node = after["node"]
    before = unique(BEFORE["g23"] / "inputs", "candidates", node)
    diff = unique(root / "delta", "candidates", node)
    result = {
        "version": VERSION,
        "node": node,
        "id": after["id"],
        "changed": diff["changed"].split(",") if diff["changed"] else [],
        "candidates": int(after["samples"]),
        "local": after["local"] == "1",
        "initial": {k: {"before": v, "after": after[k]} for k, v in before.items() if v != after[k]},
    }
    if details or int(after["samples"]) <= 10:
        scaffold = list(tab(root / "g23/inputs", "scaffold"))
        tree = Index({"id": r["node"], "parent": r["parent"], "sample": r["sample"]} for r in scaffold)
        samples = set(tree.descendants(node))
        ensure(len(samples) == int(after["samples"]), "incomplete group")
        members = {
            r["sample"]: r["record"]
            for r in tab(HOME.parent / "registry/inputs", "records")
            if r["sample"] in samples
        }
        ensure(members.keys() == samples, "missing record")
        result["members"] = []
        alignments = []
        for study_dir in (BEFORE["g23"], root / "g23"):
            alignments.append(
                {
                    int(r["left"]): r["peer_sample"]
                    for r in tab(study_dir / "inputs", "matching")
                    if (r["peer"], r["policy"]) == ("nuclear", "same_unit")
                }
            )
        for k in sorted(samples):
            a, b = (u.get(int(k[4:])) for u in alignments)
            result["members"].append({"kew": k, "record": members[k], "z24_before": a, "z24_after": b})
    selection = {}
    for stage in STAGES:
        strict = "challenged" if stage == "g23" else "strict"
        flags = ("working", strict)
        prior = unique(BEFORE[stage] / "results", "decisions", node)
        now = unique(root / stage / "results", "decisions", node)
        ensure(prior["id"] == after["id"] == now["id"], "wrong target")
        gates = {k: {"before": prior[k] == "1", "after": now[k] == "1"} for k in flags}
        if details:
            gates.update(before=prior, after=now)
        selection[stage] = gates
    result["selection"] = selection
    result["nearby"] = hits(root / "delta", "contexts", node)
    result["measured_initial"] = [
        {k: v for k, v in r.items() if k != "gained_indices" or details}
        for r in rows(root / "initial/changes.tsv")
        if r["node"] == node
    ]
    return result


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    mode = ap.add_mutually_exclusive_group(required=True)
    mode.add_argument("--verify", action="store_true")
    mode.add_argument("--summary", action="store_true")
    mode.add_argument("query", nargs="?")
    ap.add_argument("--details", action="store_true")
    ap.add_argument("--cells", type=Path, help="G27 directory containing g23, g24 and g25 transcripts")
    ap.add_argument("--previous", type=Path, nargs=3, metavar=("G23", "G24", "G25"))
    a = ap.parse_args()
    if bool(a.cells) != bool(a.previous) or (a.cells and not a.verify):
        ap.error("supply --verify with both --cells and --previous")
    if a.summary:
        print(
            dump(
                {
                    "registration": json.loads((HOME / "extent/results/summary.json").read_text()),
                    "changes": json.loads((HOME / "delta/summary.json").read_text()),
                    "final": json.loads((HOME / "g25/results/summary.json").read_text()),
                }
            ),
            end="",
        )
    elif a.verify:
        if a.cells:
            verify(HOME, dict(zip(STAGES, a.previous, strict=True)), {k: a.cells / k for k in STAGES})
        else:
            verify()
    else:
        try:
            result = locate(a.query, details=a.details)
        except ValueError as error:
            ap.error(str(error))
        print(dump(result), end="")


if __name__ == "__main__":
    main()
