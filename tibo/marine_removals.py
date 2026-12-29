"""G74. Cost intervals under loss of plastid correspondences."""

import argparse
import gzip
from fractions import Fraction
from hashlib import sha256
from pathlib import Path

from . import ROOT
from .marine_identities import HOME as G68
from .marine_identities import matches, restrict, scenarios
from .marine_projection import HOME as G65
from .marine_projection import A, B, coding, frame, options
from .marine_rates import ROOTS, hulls, pareto, sets, spans, windows
from .systematics import dump, ensure, rows, tsv

HOME = ROOT / "study/g74"


def cases(groups, names):
    tree = list(rows(G65 / "plastid.tsv"))
    links = list(matches(tree, groups, names, False))
    yield from scenarios(tree, groups, names, links)
    choices = list(options(list(rows(G65 / "results/triples.tsv"))))
    for src in ("p21", "li23"):
        _, selected = next(
            (tag, selected) for tag, selected in choices if tag.startswith(src + ".")
        )
        yield src, "first", selected


def intersection(data, field):
    ends = sorted({Fraction(r["lo"]) for group in data.values() for r in group})
    line = []
    for i, left in enumerate(ends):
        right = ends[i + 1] if i + 1 < len(ends) else None
        for v in ([left] if left else []) + [(left + right) / 2 if right else left + 1]:
            agree = True
            for group in data.values():
                (row,) = (
                    r
                    for r in group
                    if r["lo"] == r["hi"] == str(v)
                    or Fraction(r["lo"]) < v
                    and (r["hi"] == "inf" or Fraction(r["hi"]) > v)
                )
                agree = agree and row[field] == row["trees"]
            line.append(
                {
                    "lo": str(left),
                    "hi": str(left) if v == left else (str(right) if right else "inf"),
                    "trees": 1,
                    "hit": int(agree),
                }
            )
    return spans(line, "hit", True)


def run(chen):
    obs = coding(chen)
    groups, states, names = frame(obs)
    structure = next(v for k, v in pareto.data() if k == ("g40", "strict", ""))
    prior = {(r["source"], r["case"]): r for r in rows(G68 / "results/scenarios.tsv")}
    cache = {}
    summary = []
    records = []
    registry = []
    for src, case, selection in cases(groups, names):
        rules = restrict(selection)
        key = tuple(tuple(sorted(rules[n])) for n in (A, B))
        if key not in cache:
            tag = f"m{len(cache) + 1:02}"
            for n in (A, B):
                for x, y, z in sorted(rules[n]):
                    registry.append({"profile": tag, "node": n, "x": x, "y": y, "z": z})
            table = hulls(obs, groups, states, structure, rules)
            ensure(table, "incompatible rules")
            data = {r: list(windows(tag, r, sets(table, r))) for r in ROOTS}
            for group in data.values():
                records.extend(group)
            classes = pareto.spectra(table)["0", "1:1"]
            cache[key] = (
                tag,
                data,
                classes,
                intersection(data, "only_2"),
                intersection(data, "allows_2"),
            )
        tag, data, classes, unique, admits = cache[key]
        status = "testable"
        if case != "first":
            old = prior[src, case]
            status = "counterfactual" if case == "counterfactual_Ruppia" else old["status"]
            k, rem = divmod(sum(classes.values()), int(old["local_pairs"]))
            ensure(
                k
                and not rem
                and len(classes) == int(old["classes"])
                and sum(n for (s, o), n in classes.items() if s == 3) == k * int(old["score3"])
                and sum(n for (s, o), n in classes.items() if "0,2," not in o)
                == k * int(old["excludes_two"]),
                "G68 discrepancy",
            )
        else:
            expected = {
                (int(r["score"]), r["optima"]): int(r["trees"])
                for r in rows(G65 / "results/spectrum.tsv")
                if r["case"].startswith(src + ".") and int(r["trees"])
            }
            ensure(classes == expected, "G65 fixed representative discrepancy")
        summary.append(
            dict(
                source=src,
                case=case,
                profile=tag,
                status=status,
                rules92=len(rules[A]),
                rules114=len(rules[B]),
                all_roots_only_2=unique,
                all_roots_allows_2=admits,
                **{
                    "root_" + r + "_only_2": spans(group, "only_2", True)
                    for r, group in data.items()
                },
                root_0_allows_1=spans(data["0"], "allows_1", True),
            )
        )
    return {"summary.tsv": tsv(summary), "rules.tsv": tsv(registry), "windows.tsv.gz": tsv(records)}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--chen", type=Path)
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    files = run(args.chen)
    files["manifest.json"] = dump({k: sha256(v.encode()).hexdigest() for k, v in files.items()})
    if args.out:
        args.out.mkdir(parents=True, exist_ok=False)
        for name, data in files.items():
            (args.out / name).write_bytes(
                gzip.compress(data.encode(), mtime=0) if name.endswith(".gz") else data.encode()
            )
    else:
        for name, data in files.items():
            raw = (HOME / "results" / name).read_bytes()
            ensure((gzip.decompress(raw) if name.endswith(".gz") else raw) == data.encode(), name)
    print(files["summary.tsv"])
