"""G37 sensitivity on fixed early trees. Reuse the G31 estimands without pooling studies."""

import argparse
import gzip
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from heapq import nlargest
from math import prod
from pathlib import Path
from struct import Struct

from . import ROOT
from .study_files import fetch
from .study_followup import FollowupResources
from .systematics import dump, tsv
from .validate import loads, require
from .window_counts import DIRECTIONS, decimal, side_profiles

CELL = Struct("<4H4Q")
ARMS = ("x", "z", "y", "d")
PANELS = ("n1", "n2", "m134_1", "m134_3", "m134_4", "m234_2", "m234_3", "m234_4")
RESOLVED = DIRECTIONS[:3]


def read_manifest(files):
    info = loads(files.load("g37.counts.manifest").decode())
    require(
        info["version"] == "g20261227.37"
        and info["format"] == CELL.format
        and info["columns"] == [*ARMS, *DIRECTIONS]
        and set(info["files"]) == set(PANELS)
        and info["tests"] == [r["test"] for r in files.read("g33.inputs.tests")]
        and info["genes"] == [r["gene"] for r in files.read("maundia.loci")]
        and len(set(info["tests"])) == 2837
        and len(set(info["genes"])) == 353,
        "wrong G37 count layout or order",
    )
    return info


def panel(base, info, name):
    require(name in PANELS, "unknown G37 panel")
    raw = fetch(base, "study/g37/counts/" + name + ".bin.gz")
    reference = info["files"][name]
    require(
        len(raw) == len(info["tests"]) * len(info["genes"]) * CELL.size == reference["size"]
        and sha256(raw).hexdigest() == reference["sha256"],
        "changed G37 counts " + name,
    )
    return raw


def series_at(raw, j, width):
    return [
        CELL.unpack_from(raw, offset)
        for offset in range(j * CELL.size, len(raw), width * CELL.size)
    ]


def counts_at(files, early, test, gene):
    """For one question and locus keep observed zero distinct from no comparison."""
    require(early in ("1", "2"), "unknown early release")
    info = read_manifest(files)
    require(gene in info["genes"] and test in info["tests"], "unknown G37 locus or question")
    i = info["genes"].index(gene)
    j = info["tests"].index(test)
    offset = (i * len(info["tests"]) + j) * CELL.size
    names = ["n" + early] + [f"m{early}34_{s}" for s in (early, "3", "4")]
    result = {}
    for key in names:
        row = CELL.unpack_from(panel(files.base, info, key), offset)
        result[key] = dict(
            sizes=dict(zip(ARMS, row[:4], strict=True)),
            counts=dict(zip(DIRECTIONS, row[4:], strict=True)) if sum(row[4:]) else None,
        )
    return dict(
        early=early, test=test, gene=gene, manifest="file.g37.counts.manifest", panels=result
    )


def partition(native, common):
    mask = []
    for n, m in zip(native, common, strict=True):
        require(
            all(x <= y for x, y in zip(m, n, strict=True))
            and prod(n[:4]) == sum(n[4:])
            and prod(m[:4]) == sum(m[4:]),
            "G37 common scope must be a subtable of native",
        )
        mask.append(bool(sum(m[4:])))
    return mask


def withdrawals(entries, label, means, bounds):
    """The least favourable remaining mean deletes the two largest locus fractions."""
    if label not in RESOLVED:
        return "not_directional", {}
    n = len(entries)
    j = 4 + DIRECTIONS.index(label)
    require(n >= 2, "one omission requires two observed loci")
    ranked = nlargest(2, entries, key=lambda r: Fraction(r[1][j], sum(r[1][4:])))
    highest = [Fraction(row[j], sum(row[4:])) for gene, row in ranked[:2]]
    total = means[label] * n
    low = (total - highest[0]) / (n - 1)
    require(low == bounds[label] and low > Fraction(1, 2), "unexpected single-omission lower bound")
    second = (total - sum(highest)) / (n - 2) if n > 2 else None
    status = "too_few" if second is None else "kept" if 2 * second > 1 else "lost"
    return status, dict(
        mean=str(means[label]),
        worst_one=ranked[0][0],
        min_one=str(low),
        next_gene=ranked[1][0] if second is not None else "",
        min_two=str(second) if second is not None else "",
    )


def analyze(early, test, primary, genes, native, common):
    mask = partition(native, common)
    profiles, _, means, bounds = side_profiles({False: native, True: common}, mask)
    votes = {w: p["vote"] for w, p in profiles.items()}
    opposed = votes["N"] != votes["M"] and {votes["N"], votes["M"]} <= set(RESOLVED)
    root = dict(early=early, test=test, primary=primary)
    effects = dict(root, **votes, opposed=int(opposed))
    # The p20261227.2 table keys BOTH differences by the starting window.
    # N_xz is M−N and S_xz is M−S. Keep that encoding and verify the
    # omitted S−N component separately, without subtracting rounded values.
    for label in DIRECTIONS:
        for start, end in ("NM", "SM"):
            effects[f"{start}_{label}"] = (
                decimal(means[end][label] - means[start][label])
                if means[start] and means[end]
                else ""
            )

    windows = []
    exact = []
    for w, p in profiles.items():
        entries = [
            (gene, row)
            for i, (gene, row) in enumerate(zip(genes, common if w == "M" else native, strict=True))
            if sum(row[4:]) and (w in "MN" or mask[i] == (w == "S"))
        ]
        require(len(entries) == p["usable"], "window locus mismatch")
        status, witness = withdrawals(entries, p["vote"], means[w], bounds[w])
        windows.append(dict(root, window=w, **p, drop_two=status))
        if opposed:
            # The intermediate S or omitted E can be undecided in a different data set.
            fields = ("mean", "worst_one", "min_one", "next_gene", "min_two")
            exact.append(
                dict(
                    root,
                    window=w,
                    usable=len(entries),
                    vote=p["vote"],
                    **{k: witness.get(k, "") for k in fields},
                    drop_two=status,
                )
            )
    loci = []
    if opposed:
        for gene, n, m in zip(genes, native, common, strict=True):
            item = dict(root, gene=gene)
            for w, row in (("N", n), ("M", m)):
                item.update({f"{w}_{k}": v for k, v in zip((*ARMS, *DIRECTIONS), row, strict=True)})
            loci.append(item)
    return windows, effects, exact, loci


def calculate(files):
    info = read_manifest(files)
    width = len(info["tests"])
    profiles = {(r["panel"], r["test"]): r for r in files.read("g37.profiles.scores")}
    compared = {(r["early"], r["test"]): r for r in files.read("g37.results.comparison")}
    results = dict(windows=[], effects=[], opposed=[], loci=[])
    for early in "12":
        n, m = "n" + early, f"m{early}34_{early}"
        a = panel(files.base, info, n)
        b = panel(files.base, info, m)
        for j, test in enumerate(info["tests"]):
            native, shared = series_at(a, j, width), series_at(b, j, width)
            row = compared.pop((early, test))
            windows, effects, exact, loci = analyze(
                early, test, row["primary"], info["genes"], native, shared
            )
            for p in windows:
                if p["window"] in ("M", "N"):
                    key = m if p["window"] == "M" else n
                    original = profiles.pop((key, test))
                    require(
                        all(str(p[k]) == original[k] for k in original if k != "panel"),
                        f"G37 original profile mismatch {key} {test}",
                    )
            require(
                (effects["N"], effects["M"], str(effects["opposed"]))
                == (row["native"], row["shared"], row["opposite"]),
                "G37 decision mismatch",
            )
            results["windows"].extend(windows)
            results["effects"].append(effects)
            results["opposed"].extend(exact)
            results["loci"].extend(loci)
        del a, b
    require(not compared and len(profiles) == 4 * width, "missing G37 profiles")
    return results


def write_or_check(files, tables, out=None):
    for key, values in tables.items():
        raw = tsv(values).encode("utf-8")
        role = "scope37." + key
        if out is None:
            require(files.load(role) == raw, "changed sensitivity result " + key)
        else:
            path = Path(out) / Path(files.files[role][0]).name
            with path.open("xb") as target:
                target.write(gzip.compress(raw, mtime=0) if path.suffix == ".gz" else raw)


def main():
    from .study_followup_joint import calculate as joint

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--base", type=Path, default=ROOT)
    parser.add_argument("--out", type=Path, help="write to a new directory instead of verifying")
    options = parser.parse_args()
    files = FollowupResources(options.base)
    if options.out:
        options.out.mkdir(parents=True, exist_ok=False)
    result = calculate(files)
    result.update(joint(files))
    write_or_check(files, result, options.out)
    print(
        dump(
            dict(
                rows={k: len(v) for k, v in result.items()},
                paths=Counter(
                    " ".join(r[w] for w in "NSM") for r in result["effects"] if r["primary"] == "1"
                ),
            )
        )
    )


if __name__ == "__main__":
    main()
