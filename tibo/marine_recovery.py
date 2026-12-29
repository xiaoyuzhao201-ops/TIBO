"""G86. Single-unit recovery and reversal of G83 class differences."""

import argparse
from collections import Counter
from hashlib import sha256
from pathlib import Path

from .marine_no_borrowing import (
    ROOT,
    UNIT,
    compact,
    ensure,
    load,
    recodings,
    reload_domains,
    restored,
    rows,
    tsv,
)
from .systematics import dump

TARGET = (6, "0,2,4|0,3,3|0,5,1")
HOME = ROOT / "study/g86"


def signature(h):
    return sha256("".join(f"{s}\t{k}\t{h[s, k]}\n" for s, k in sorted(h)).encode()).hexdigest()


def survey(chen):
    data = load(ROOT, chen)
    (_, _, native), *alternatives = recodings(data)
    originals = {"d4": Counter(), "d5": Counter()}
    for r in rows(ROOT / "study/g83/results/spectrum.tsv"):
        if r["policy"] == "native":
            originals[r["profile"]][int(r["score"]), r["optima"]] = int(r["count"])
    prior, released = originals.values()
    new = released.keys() - prior.keys()
    ensure(len(new) == 23 and TARGET in new, "target missing")
    domains = dict(reload_domains())
    records = []
    changes = []
    checked = set()

    def trial(label, unit, action, obs):
        pair = []
        for tag, ref in originals.items():
            counts = restored(domains[tag], obs, "trees")["0"]
            h = Counter({(s, compact(v)): n for (s, v), n in counts.items() if n})
            ensure(sum(h.values()) == sum(ref.values()), "tree count")
            pair.append(h)
        a, b = pair
        extra = b.keys() - a.keys()
        ensure(a.keys() <= b.keys(), "nested domains")
        result = {
            "policy": label,
            "unit": unit,
            "action": action,
            "d4": len(a),
            "d5": len(b),
            "added": len(extra),
            "common": len(extra & new),
            "target_d4": a[TARGET],
            "target_d5": b[TARGET],
            "hit": int(TARGET in extra),
            "exact_extra": int(extra == new),
            "exact_sets": int(a.keys() == prior.keys() and b.keys() == released.keys()),
            "exact_counts": int(a == prior and b == released),
            "sha_d4": signature(a),
            "sha_d5": signature(b),
        }
        changes.append(result)
        return result["hit"]

    for label, _, states in alternatives:
        candidates = sorted(native.keys() - states.keys() - {UNIT})
        hits = set()
        for u in candidates:
            material = sorted(
                (r for r in data if r["g27"] == u and r["marine"]), key=lambda r: r["record"]
            )
            if u not in checked:
                checked.add(u)
                records.append(
                    {
                        "unit": u,
                        "records": ",".join(r["record"] for r in material),
                        "methods": ",".join(r["match"] for r in material),
                        "donors": ",".join(r["donor"] or "-" for r in material),
                    }
                )
            for action, v in [("restore", native[u]), ("reverse", 1 - native[u])]:
                if trial(label, u, action, {**states, UNIT: 1, u: v}):
                    hits.add(u)
        print(label, len(candidates), len(hits), flush=True)
        for u in sorted(hits):
            trial(label, u, "mask_native", {k: v for k, v in native.items() if k != u})
    result = {"changes.tsv": tsv(changes), "candidates.tsv": tsv(records)}
    result["manifest.json"] = dump({k: sha256(v.encode()).hexdigest() for k, v in result.items()})
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--chen", required=True, type=Path)
    p.add_argument("--out", type=Path)
    args = p.parse_args()
    if args.out:
        args.out.mkdir()
    for name, text in survey(args.chen).items():
        if args.out:
            (args.out / name).write_text(text)
        else:
            ensure(text == (HOME / "results" / name).read_text(), name)
