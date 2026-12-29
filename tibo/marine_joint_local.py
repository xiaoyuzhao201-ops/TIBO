"""G77. Isolate a placement change from all other reprojected alternatives."""

import argparse
from dataclasses import replace
from hashlib import sha256
from pathlib import Path

from .joint_withdrawal import inputs
from .marine_joint import HOME, coding, histograms, products
from .systematics import dump, ensure, rows, tsv

BLOCK = "b4fda7ac4cfa051839859"
UNIT = "tbu826cec639b765995bbb1"


def reload_domains():
    templates = {l: s for (p, l, _), _, s, _ in products() if p == "g40"}
    options = {}
    for r in rows(HOME / "results/domains.tsv"):
        t = options.setdefault(r["profile"], {})
        ensure(r["block"] not in t, "repeated domain")
        t[r["block"]] = tuple(r["owners"].split(","))
    for tag, o in options.items():
        s = replace(templates["strict" if tag in ("d4", "d5") else "working"], options=o)
        s.check()
        yield tag, s


def calculate(chen):
    native = coding(chen)
    domains = dict(reload_domains())
    records = []
    rows_ = []
    controls = domains["d5"].options[BLOCK]
    ensure(domains["d4"].blocks[BLOCK] == (UNIT,) and native[UNIT] == 1, "altered unit")
    original = {}
    for treatment, obs in [
        ("native", native),
        ("hide_one", {u: v for u, v in native.items() if u != UNIT}),
    ]:
        for tag in ("d4", "d5"):
            space = domains[tag]
            for locations in ((controls[1],), (controls[0],), (controls[2],), controls):
                s = replace(space, options={**space.options, BLOCK: locations})
                s.check()
                stats = histograms(s, obs)
                for measure in ("placements", "pairs", "trees"):
                    hist = stats[measure, "0"]
                    old = original.setdefault((treatment, measure), hist)
                    key = {
                        "treatment": treatment,
                        "other_blocks": tag,
                        "owners": ",".join(locations),
                        "measure": measure,
                    }
                    rows_.append(
                        dict(
                            **key,
                            classes=len(hist),
                            new=len(hist.keys() - old.keys()),
                            lost=len(old.keys() - hist.keys()),
                            min_score=min(k[0] for k in hist),
                            max_score=max(k[0] for k in hist),
                        )
                    )
                    for (score, optima), n in sorted(hist.items()):
                        records.append(dict(**key, score=score, optima=optima, count=n))
    votes = [
        r
        for r in inputs(40, "profiles.tsv.gz", "scores")
        if r["unit"] == UNIT and r["node"] in ("i10-n00114", "i10-n00124")
    ]
    ensure(len(votes) == 4 and {r["record"] for r in votes} == {"tbm000134"}, "different evidence")
    return {"summary.tsv": tsv(rows_), "spectrum.tsv": tsv(records), "votes.tsv": tsv(votes)}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--chen", type=Path)
    p.add_argument("--out", type=Path)
    args = p.parse_args()
    files = calculate(args.chen)
    files["manifest.json"] = dump({k: sha256(v.encode()).hexdigest() for k, v in files.items()})
    if args.out:
        args.out.mkdir(parents=True, exist_ok=False)
        for name, data in files.items():
            (args.out / name).write_bytes(data.encode())
    else:
        for name, data in files.items():
            ensure((HOME / "local" / name).read_bytes() == data.encode(), name)
    print(files["manifest.json"])
