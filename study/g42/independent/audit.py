"""Reconstruct the attachment sets, score all G42 placements and check strict enumerations."""

import argparse
import subprocess
import tempfile
from collections import Counter
from pathlib import Path

from study.g40.constraints.history import check, sign
from study.g40.constraints.storage import Tables, destination

from .positions import HERE, labels, shapes
from .scores import brute, solve

PRIMARY = ("native", "0", "1:1")
HEADER = "panel layer policy "


def run(study, chen, output):
    destination(output)
    structural = Tables(HERE / "structure", output / "structure" if output else None)
    empirical = Tables(HERE / "results", output / "results" if output else None)
    if output:
        destination(output / "structure")
        if chen:
            destination(output / "results")
    treatments = labels(study, chen) if chen else {}
    base = []
    anchors = []
    topology = []
    blocks = []
    full = []
    spectrum = []
    settings = []
    replay = []
    witnesses = []
    layouts = {}
    checked = {}
    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp) / "check"
        if chen:
            subprocess.run(
                [
                    "c++",
                    "-O3",
                    "-Wall",
                    "-Wextra",
                    "-pedantic",
                    "-std=c++17",
                    str(HERE / "enumerate.cpp"),
                    "-o",
                    str(exe),
                ],
                check=True,
            )
        for shape in shapes(study):
            key = shape.key
            print(*key, shape.total, flush=True)
            base.append(
                (
                    *key,
                    shape.conflicts,
                    shape.suspended,
                    len(shape.nodes),
                    len(shape.anchors),
                    len(shape.blocks),
                    shape.total,
                )
            )
            topology.extend(
                (*key, k, shape.parent[k] or "", shape.bands[k].key)
                for k in shape.nodes
            )
            anchors.extend((*key, x, k) for x, k in sorted(shape.anchors.items()))
            blocks.extend(
                (*key, b, ",".join(shape.blocks[b]), len(v), ",".join(v))
                for b, v in shape.choices.items()
            )
            for treatment, obs in treatments.items():
                answers, witness, dims, payload = solve(shape, obs)
                measured, multiplier, _classes = dims
                settings.append(
                    (
                        *key,
                        treatment,
                        "measured" if obs else "no_observations",
                        len(obs),
                        sum(obs.values()),
                        *dims,
                    )
                )
                focus = Counter()
                for (root, cost, score, optima), n in sorted(answers.items()):
                    row = (*key, treatment, root, cost, score, optima, n)
                    full.append(row)
                    if (treatment, root, cost) == PRIMARY:
                        spectrum.append((*key, score, optima, n))
                        focus[score, optima] += n
                    place = witness[root, cost, score, optima]
                    text = tuple(b + "=" + k for b, k in sorted(place.items()))
                    code = sign("place", text)
                    check(layouts.setdefault(code, text) == text, "layout collision")
                    witnesses.append((*row[:-1], code))
                if shape.layer == "strict" and treatment == "native":
                    if payload not in checked:
                        answers2 = brute(exe, payload)
                        check(
                            sum(answers2.values()) == measured,
                            "missing direct placement",
                        )
                        checked[payload] = shape.panel, answers2
                    source, answers2 = checked[payload]
                    check(
                        {k: n * multiplier for k, n in answers2.items()} == focus,
                        ("enumeration mismatch", key),
                    )
                    replay.extend(
                        (*key, source, s, v, n, multiplier, n * multiplier)
                        for (s, v), n in sorted(answers2.items())
                    )
    structural.table(
        "summary.tsv",
        HEADER + "full_conflicts suspended targets anchors blocks placements",
        base,
    )
    structural.table("targets.tsv.gz", HEADER + "node parent target", topology)
    structural.table("anchors.tsv.gz", HEADER + "unit parent", anchors)
    structural.table("blocks.tsv.gz", HEADER + "block units n locations", blocks)
    structural.table("manifest.tsv", "file rows sha256", structural.manifest.copy())
    if not chen:
        print("Structure only. Observation-dependent results not recalculated.")
        return
    empirical.table("spectrum.tsv", HEADER + "score optima placements", spectrum)
    empirical.table(
        "full.tsv.gz", HEADER + "treatment root cost score optima placements", full
    )
    empirical.table(
        "contexts.tsv",
        HEADER
        + "treatment status observed positives measured_combinations unknown_multiplier classes",
        settings,
    )
    empirical.table(
        "enumeration.tsv",
        HEADER
        + "computed_with score optima measured_combinations unknown_multiplier placements",
        replay,
    )
    empirical.table(
        "examples.tsv.gz", HEADER + "treatment root cost score optima layout", witnesses
    )
    empirical.table(
        "layouts.tsv.gz",
        "layout positions",
        [(k, ",".join(v)) for k, v in sorted(layouts.items())],
    )
    empirical.table("manifest.tsv", "file rows sha256", empirical.manifest.copy())


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--study", type=Path, default=HERE.parents[1])
    p.add_argument(
        "--chen", type=Path, help="G29 source S1 workbook or supplementary archive"
    )
    p.add_argument("--out", type=Path)
    args = p.parse_args()
    run(args.study, args.chen, args.out)
