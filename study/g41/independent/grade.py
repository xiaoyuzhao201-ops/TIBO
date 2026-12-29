"""G41 one-for-one substitutions. Each original peer is removed before reapplying its replacement."""

import argparse
import json
import runpy
from pathlib import Path
from types import SimpleNamespace

HERE = Path(__file__).resolve().parent
source = SimpleNamespace(**runpy.run_path(str(HERE / "audit.py")))
a = source.base
g = SimpleNamespace(**runpy.run_path(str(source.G40 / "grade.py")))


def active(path):
    for r in a.rows(path):
        if r["vote"] in ("B", "C"):
            yield tuple(r[k] for k in g.PROFILE.split())


def baseline(study, chosen, blocks):
    """One requirement mask per peer, prior to their union."""
    result = {p: {} for p in a.PANELS}
    for row in active(study / "g40/independent/profiles.tsv.gz"):
        node, panel, q, unit = row[:4]
        flags = g.flags(q, row[7], row[9], row[11])
        for layer, units in chosen[node].items():
            if unit in units:
                key = layer, node, blocks[unit]
                result[panel][key] = result[panel].get(key, 0) | flags
    # A unit carrying evidence in two studies must only set that bit once.
    reconstructed = g.initial(chosen, blocks)
    for flags in result.values():
        for key, bits in flags.items():
            reconstructed[key] |= bits
    for r in a.rows(study / "g40/independent/blocks.tsv.gz"):
        key = r["layer"], r["node"], r["block"]
        value = sum(int(r[name]) << i for i, name in enumerate(g.BLOCK.split()[3:]))
        a.require(reconstructed.pop(key) == value, "G40 block reconstruction")
    a.require(not reconstructed, "incomplete G40 blocks")
    return result


def run(study, cells, ledger, out):
    blocks, _, extras, _ = a.registration(study)
    chosen, _ = a.roles(study, blocks)
    prior = baseline(study, chosen, blocks)
    out.mkdir(parents=True, exist_ok=False)
    stats = {}
    masks = {}
    with a.writer(out / "profiles.tsv.gz", g.PROFILE) as put:
        current = None
        states = {}
        for row in g.profiles(study, cells, source.PANELS, ledger, chosen, extras, stats):
            panel = row[1]
            if panel != current:
                if current:
                    masks[current] = g.write_blocks(states, out / (current + ".blocks.tsv.gz"))
                current = panel
                states = g.initial(chosen, blocks)
                keep = [p for p, peer in a.PANELS.items() if peer != source.PANELS[panel]]
                a.require(len(keep) == 2, "replacement must keep exactly two peers")
                for other in keep:
                    for key, value in prior[other].items():
                        states[key] |= value
            put(row)
            g.add(states, row, chosen, blocks)
        masks[current] = g.write_blocks(states, out / (current + ".blocks.tsv.gz"))
    a.require(
        list(masks) == list(source.PANELS)
        and all(sum(k.values()) == 152733 for k in masks.values()),
        "blocked scope",
    )
    a.require(sum(r["profiles"] for r in stats.values()) == 864034, "profile scope")
    stats["masks"] = masks
    (out / "scores.json").write_text(
        json.dumps(stats, indent=2, sort_keys=True) + "\n", encoding="ascii"
    )


def compare(out, primary):
    print("profiles", g.compare(out / "profiles.tsv.gz", primary / "profiles.tsv.gz", g.PROFILE, 4))
    for panel in source.PANELS:
        f = panel + ".blocks.tsv.gz"
        print(f, g.compare(out / f, primary / f, g.BLOCK, 3))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--study", type=Path, default=Path("study"))
    parser.add_argument("--cells", type=Path)
    parser.add_argument("--out", type=Path)
    parser.add_argument("--ledger", type=Path, default=HERE / "ledger.tsv.gz")
    parser.add_argument("--compare", type=Path)
    args = parser.parse_args()
    if bool(args.cells) != bool(args.out) or not (args.cells or args.compare):
        parser.error("pass --cells and --out together, or --compare")
    if args.cells:
        run(args.study, args.cells, args.ledger, args.out)
    if args.compare:
        compare(args.out or HERE, args.compare)


if __name__ == "__main__":
    main()
