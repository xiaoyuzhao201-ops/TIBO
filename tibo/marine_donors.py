"""G92. Reproject G69 source-specific removals and isolate the Posidonia donor block."""

import argparse
from collections import Counter
from dataclasses import replace
from hashlib import sha256
from pathlib import Path

from . import ROOT
from .boundary_input import Design
from .boundary_logic import Framework
from .boundary_scores import flags, read_profiles
from .histories import slices
from .joint_withdrawal import SOURCES, inputs
from .marine_recovery import (
    TARGET,
    UNIT,
    compact,
    load,
    recodings,
    reload_domains,
    restored,
    signature,
)
from .reference_spaces import localize, specialize
from .role_witness import pairs
from .systematics import dump, ensure, rows, tsv

HOME = ROOT / "study/g92"
NODE = "i10-n00092"
ALT = "i10-n00101"
BLOCK = "b71926ba5ab2ff614e9e9"
ANCHORS = ("tbu5e59939b3b621540a4e7", "tbuaf1d89e41bcf4de3f6fe")


def projections(base):
    cases = [c for c in pairs() if c[0] == "strict" and c[1] == NODE]
    ensure(len(cases) == 2, "G69 cases")
    expected = {
        (r["z24"], r["chen"], int(r["step"])): r
        for r in inputs(69, "states.tsv.gz", "witness")
        if r["node"] == NODE and r["layer"] == "strict"
    }
    design = Design()
    frame = Framework(design, "strict")
    inside = localize(frame, base)
    old = slices()["g28_working"]
    active = {
        (p, n, u, q)
        for n, p, q, u, _, _, _, v, _, e, _, o in read_profiles()
        if flags(q, v, e, o) & 3 and (n, design.block[u]) in frame.id
    }
    wanted = {(p, a): {} for _, _, _, choice, _ in cases for p, a in choice.items() if a}
    for r in inputs(54, "changes.tsv.gz", "scores"):
        column = r["panel"], r["anchor"]
        if column in wanted:
            key = tuple(r[k] for k in ("panel", "node", "unit", "question"))
            wanted[column][key] = bool(flags(r["question"], r["vote"], r["half0"], r["half1"]) & 3)
    for _, _, mask, choice, _ in cases:
        ensure(mask == 5, "source axes")
        z, c = (design.anchor[choice[k]] for k in ("z24-loci", "chen-loci"))
        for step in (0, 1, 4, 5):
            edits = {
                k: v
                for p, a in choice.items()
                if a and step & SOURCES[p]
                for k, v in wanted[p, a].items()
            }
            good = (active - edits.keys()) | {k for k, v in edits.items() if v}
            terms = {
                (frame.id[n, design.block[u]], "in" if q == "I" else "out")
                for p, n, u, q in good
                if (n, design.block[u]) in frame.id
            }
            state = frame.closure.solve(terms)
            lo, hi, ways = frame.bounds(NODE, state)
            r = expected.pop((z, c, step))
            ensure(
                state.feasible
                and len(terms) == int(r["requests"])
                and ways == int(r["ways"])
                and [design.group(design.core(NODE) | s) for s in (lo, hi)]
                == [r["low"], r["high"]],
                "G69 mismatch",
            )
            parts = [s for _, s in specialize(frame, state, inside, old)]
            ensure(len(parts) == 1, "split space")
            s = parts[0]
            ensure(
                (s.blocks, s.anchors, s.parent) == (base.blocks, base.anchors, base.parent),
                "changed backbone",
            )
            yield {"z24": z, "chen": c, "step": step, "ways": ways, "requests": len(terms)}, s
    ensure(not expected, "missed states")


def experiments(chen):
    _, a, b = groups = list(recodings(load(ROOT, chen)))
    yield "native", "1", "11", groups[0][2]
    for label, _, base in (a, b):
        ensure(not set(ANCHORS + (UNIT,)) & base.keys(), "previously coded")
        yield label, "?", "00", base
        for mask in ("00", "10", "01", "11"):
            yield (
                label,
                "1",
                mask,
                {**base, UNIT: 1, **{u: 1 for j, u in enumerate(ANCHORS) if mask[j] == "1"}},
            )


def compute(chen):
    experiments_cached = list(experiments(chen))
    domains = dict(reload_domains())
    links = []
    spectra = []
    panels = []
    spaces = {}
    for tag in ("d4", "d5"):
        for owners in ((NODE,), (ALT,), (NODE, ALT), ("i10-n00080",), ("i10-n00080", NODE)):
            base = domains[tag]
            s = replace(base, options={**base.options, BLOCK: owners})
            s.check()
            key = tag + "-" + ".".join(v[-3:] for v in owners)
            spaces[key] = s
            panels.append(
                {
                    "domain": key,
                    "background": tag,
                    "owners": ",".join(owners),
                    "g77": int(s.geometry() == base.geometry()),
                }
            )
    for r, s in projections(domains["d4"]):
        matches = [k for k, v in spaces.items() if v.geometry() == s.geometry()]
        ensure(len(matches) == 1, "G69 geometry")
        links.append(dict(**r, domain=matches[0]))
    g77 = {"d4": set(), "d5": set()}
    for row in rows(ROOT / "study/g77/results/spectrum.tsv"):
        if row["measure"] == "trees" and row["root"] == "0" and row["profile"] in g77:
            g77[row["profile"]].add((int(row["score"]), row["optima"]))
    added = g77["d5"] - g77["d4"]
    baseline = {}
    for key, s in spaces.items():
        for policy, terminal, mask, obs in experiments_cached:
            counts = restored(s, obs, "trees")["0"]
            h = Counter({(score, compact(v)): n for (score, v), n in counts.items() if n})
            original = baseline.setdefault((policy, terminal, mask), h.keys())
            extra = h.keys() - original
            spectra.append(
                {
                    "domain": key,
                    "added": len(extra),
                    "lost": len(original - h.keys()),
                    "overlap": len(extra & added),
                    "policy": policy,
                    "terminal": terminal,
                    "restore": mask,
                    "classes": len(h),
                    "target": h[TARGET],
                    "total": sum(h.values()),
                    "sha256": signature(h),
                }
            )
        print(key, [(r["classes"], int(r["target"] != 0)) for r in spectra[-11:]], flush=True)
    out = {"domains.tsv": tsv(panels), "cases.tsv": tsv(links), "results.tsv": tsv(spectra)}
    out["manifest.json"] = dump({k: sha256(v.encode()).hexdigest() for k, v in out.items()})
    return out


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--chen", required=True, type=Path)
    p.add_argument("--out", type=Path)
    args = p.parse_args()
    if args.out:
        args.out.mkdir()
    for name, text in compute(args.chen).items():
        if args.out:
            (args.out / name).write_text(text)
        else:
            ensure(text == (HOME / "results" / name).read_text(), name)
