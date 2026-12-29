"""Independent G92 source replay from per-panel changes and first split enumeration."""

import sys
from hashlib import sha256
from pathlib import Path

HERE = Path(__file__).resolve().parent
STUDY = HERE.parent
sys.path.insert(0, str(STUDY.parent))
from study.g40.constraints.audit import baseline
from study.g40.constraints.history import Universe, check, read
from study.g41.constraints.audit import FOCUS
from study.g42.independent.positions import project as template
from study.g57.independent.geometry import chains_of
from study.g62.independent import pareto
from study.g62.independent.slices import restrict
from study.g66.independent.check import PANEL, effects, project
from study.g83.audit import independently
from study.marine_inputs.inputs import load


def replay(domains):
    u = Universe(STUDY)
    _, claims, edits = effects(u)
    whole = baseline(u, "strict")[0]
    frame = whole.frame
    model = template(whole, "g40", "strict", STUDY / "g40/scores/blocks.tsv.gz")
    chain = chains_of(model)
    variables = set(frame.variables())
    raw = {
        (k, b, "in" if i == 1 else "out"): project(w)
        for (k, b), row in claims.items()
        if (k, b) in variables
        for i, w in row.items()
        if i in (1, 2)
    }
    roles = {
        (r["panel"], r["kew"]): r["anchor"]
        for r in read(STUDY / "g69/results/roles.tsv.gz")
        if r["layer"] == "strict" and r["kew"] in ("tbm014950", "tbm014955")
    }
    for r in read(HERE / "results/cases.tsv"):
        selections = {
            j: roles[p, r[p.split("-")[0]]]
            for j, p in enumerate(PANEL)
            if int(r["step"]) & (1 << j)
        }
        changed = {k: list(v) for k, v in raw.items()}
        for (n, b), a, i, old, new in edits:
            if (n, b) not in variables or a not in selections.values():
                continue
            term = n, b, "in" if i == 1 else "out"
            vector = changed.setdefault(term, [False] * 3)
            for j, x in selections.items():
                if x == a:
                    vector[j] = new[j]
        req = {k for k, v in changed.items() if any(v)}
        check(len(req) == int(r["requests"]), "demands")
        state = frame.solve(req | {(FOCUS, b, "out") for b in frame.choices[FOCUS]})
        check(not state.conflicts, "infeasible state")
        for n in model.nodes:
            free = state.upper[n] - state.lower[n]
            check(
                sum(not free.isdisjoint(band) for _, band in frame.targets[n].bands) <= 1,
                "coupling",
            )
        for b in model.blocks:
            lo = {n for n in model.nodes if b in state.lower[n]}
            hi = {n for n in model.nodes if b in state.upper[n]}
            check(
                {n for n in model.nodes if lo <= chain[n] <= hi} == domains[r["domain"]][b],
                "domain " + r["domain"],
            )
    print("G69 source projections verified", flush=True)


def verify(chen):
    data = load(STUDY.parent, chen)
    base = {
        d: {
            r["block"]: frozenset(r["owners"].split(","))
            for r in read(STUDY / "g77/results/domains.tsv")
            if r["profile"] == d
        }
        for d in ("d4", "d5")
    }
    block = next(
        r["block"] for r in read(STUDY / "g69/witness/effects.tsv.gz") if r["node"] == "i10-n00092"
    )
    domains = {
        r["domain"]: {**base[r["background"]], block: frozenset(r["owners"].split(","))}
        for r in read(HERE / "results/domains.tsv")
    }
    replay(domains)
    shape = next(v for (p, l, rep), v in pareto.data() if p == "g40" and l == "strict" and not rep)
    keys = ["tbm000134", "tbm014956", "tbm014957"]
    focal = [next(r["g27"] for r in data if r["record"] == k) for k in keys]
    ref = {
        d: {
            (int(r["score"]), r["optima"])
            for r in read(STUDY / "g83/results/spectrum.tsv")
            if r["policy"] == "native" and r["profile"] == d
        }
        for d in base
    }
    original = {}
    n = 0
    for r in read(HERE / "results/results.tsv"):
        policy = r["policy"]
        states = {
            v["g27"]: int(v["marine"])
            for v in data
            if v["marine"]
            and (
                policy == "native"
                or (policy == "direct" and v["material_direct"] == "1")
                or (policy == "no_same_name" and v["match"] != "same_name")
            )
        }
        for u, bit in zip(focal, r["terminal"] + r["restore"], strict=True):
            if bit == "1":
                states[u] = 1
        h = independently(shape, domains[r["domain"]], states)
        digest = sha256()
        for (s, k), v in sorted(h.items()):
            digest.update(f"{s}\t{k}\t{v}\n".encode())
        check(digest.hexdigest() == r["sha256"], "counts")
        k = policy, r["terminal"], r["restore"]
        if r["domain"] == "d4-092":
            original[k] = set(h)
        extra = h.keys() - original[k]
        check(
            (
                len(h),
                sum(h.values()),
                h[6, "0,2,4|0,3,3|0,5,1"],
                len(extra),
                len(original[k] - h.keys()),
                len(extra & (ref["d5"] - ref["d4"])),
            )
            == tuple(int(r[q]) for q in ("classes", "total", "target", "added", "lost", "overlap")),
            "summaries",
        )
        n += 1
    check(n == 110, "missing panels")
    print("110 distributions and summaries verified")


if __name__ == "__main__":
    with restrict(1, 1, True):
        verify(Path(sys.argv[1]))
