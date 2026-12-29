"""G72. Gather material-level decisions before changing any block demand."""

import argparse
from collections import Counter, defaultdict
from pathlib import Path

from .benchmark import deliver
from .boundary_input import LAYERS, SOURCES, Design
from .boundary_logic import requirements
from .boundary_scores import SCORES as INITIAL
from .boundary_scores import flags, read_profiles
from .clade_paths import HOME, KEYS, SCORES, VERSION, design
from .early_decisions import source
from .joint_withdrawal import SOURCES as FLAGS
from .joint_withdrawal import inputs
from .systematics import dump, ensure, rows, tsv

EFFECTS = HOME / "effects"


def grade(record):
    v = tuple(int(record[k]) if k in ("n", "n0", "n1") else record[k] for k in KEYS[5:])
    ensure(v[0] == v[2] + v[4], "inconsistent marker count")
    for k in (0, 2, 4):
        valid = (
            ("missing",)
            if v[k] == 0
            else ("single",)
            if v[k] == 1
            else ("A", "B", "C", "mixed")
        )
        ensure(v[k] >= 0 and v[k + 1] in valid, "invalid marker vote")
    return v


def decision(question, v):
    return int(bool(flags(question, v[1], v[3], v[5]) & 3))


def replacements(d, plans, source_dir):
    """One matching tip reuses a panel-local G54 row, never a merged G54 block."""
    small = {
        (p, d.unit[d.tips[SOURCES[p][0]][tips[0]]]): k
        for p, actions in plans.items()
        for tips, k in actions.items()
        if len(tips) == 1
    }
    multi = {
        (p, k)
        for p, actions in plans.items()
        for tips, k in actions.items()
        if len(tips) >= 2
    }
    for r in inputs(54, "changes.tsv.gz", "scores"):
        key = r["panel"], r["anchor"]
        if key in small:
            yield r, small[key], "single"
    for r in rows(source(source_dir, "changes.tsv.gz")):
        k = int(r["action"])
        ensure(
            list(r) == KEYS and (r["panel"], k) in multi, "bad compound intervention"
        )
        yield r, k, "joint"


def reconstruct(d, plans, folder):
    initial = {}
    counts = Counter()
    baseline = defaultdict(int)
    for n, p, q, u, _, _, *values in read_profiles():
        key = p, n, u, q
        ensure(key not in initial, "duplicate G40 material")
        initial[key] = tuple(values)
        if decision(q, values):
            b = d.block[u]
            counts[p, n, b, q] += 1
            baseline[n, b, q] |= FLAGS[p]

    changes = Counter()
    ledger = Counter()
    seen = set()
    for r, action, method in replacements(d, plans, folder):
        p, n, u, q = key = tuple(r[k] for k in ("panel", "node", "unit", "question"))
        label = key, action
        ensure(label not in seen, "duplicate material change")
        seen.add(label)
        old = initial[key]
        new = grade(r)
        ensure(
            old != new and all(a <= b for a, b in zip(new[::2], old[::2], strict=True)),
            "spurious replacement",
        )
        a, b = decision(q, old), decision(q, new)
        ledger[p, method, a, b] += 1
        if a != b:
            changes[p, action, n, d.block[u], q] += b - a
    alters = defaultdict(list)
    support = []
    for (p, action, n, b, q), delta in sorted(changes.items()):
        before = counts[p, n, b, q]
        after = before + delta
        ensure(after >= 0, "negative number of witnesses")
        if bool(before) != bool(after):
            alters[p, action].append((n, b, q))
        if delta:
            support.append(
                {
                    "panel": p,
                    "action": action,
                    "node": n,
                    "block": b,
                    "question": q,
                    "before": before,
                    "after": after,
                }
            )
    summary = [
        {"panel": p, "method": m, "before": a, "after": b, "profiles": v}
        for (p, m, a, b), v in sorted(ledger.items())
    ]
    return baseline, alters, support, summary


def combine(item, base, alters):
    """Take the source union only AFTER all changes to the same requirement."""
    masks = defaultdict(int)
    for panel, bit in FLAGS.items():
        for key in alters.get((panel, item[panel]), ()):
            ensure(not masks[key] & bit, "multiple changes in one panel")
            masks[key] |= bit
    for key, mask in sorted(masks.items()):
        old = base.get(key, 0)
        yield (*key, old, old ^ mask)


def compute(folder=SCORES):
    d = Design()
    clades, actions, plans = design(d)
    for name, expected in (("clades", clades), ("actions", actions)):
        current = rows(source(folder, name + ".tsv.gz"))
        ensure(
            all(
                a == {k: str(v) for k, v in b.items()}
                for a, b in zip(current, expected, strict=True)
            ),
            "changed intervention design",
        )
    base, alters, support, ledger = reconstruct(d, plans, folder)
    initial = requirements(source(INITIAL, "blocks.tsv.gz"))
    for layer in LAYERS:
        for (n, b), v in initial[layer].items():
            ensure(
                v[:2] == tuple(int(bool(base.get((n, b, q), 0))) for q in ("I", "O")),
                "G40 block mismatch",
            )
    effects = []
    for item in clades:
        for n, b, q, a, c in combine(item, base, alters):
            ensure(any((n, b) in initial[layer] for layer in LAYERS), "unknown block")
            effects.append(
                {
                    "clade": item["clade"],
                    "node": n,
                    "block": b,
                    "question": q,
                    "before": a,
                    "after": c,
                    "altered": int(bool(a) != bool(c)),
                }
            )
    return {
        "support": support,
        "blocks": effects,
        "ledger.tsv": tsv(ledger),
        "summary.json": dump(
            {
                "version": VERSION,
                "support": len(support),
                "blocks": len(effects),
                "demands": sum(r["altered"] for r in effects),
            }
        ),
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--scores", type=Path, default=SCORES)
    p.add_argument("--out", type=Path)
    a = p.parse_args()
    print(deliver(a.out or EFFECTS, compute(a.scores), a.out is None))
