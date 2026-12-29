"""G101. Fully matched per-locus quartets across two archived releases; BYQM kept apart."""

import argparse
from collections import Counter, defaultdict
from hashlib import sha256
from pathlib import Path

from . import ROOT
from .early_kew import LABEL, ROSTER, VERSIONS, originals
from .kew3 import META, release_rows
from .marine_external import BYQM, K3, OTHER, E, cuts, direction, leaves
from .marine_external import HOME as BASE
from .optional_scores import HALVES, classify
from .quartet_rows import integers, parse_published, prune
from .systematics import dump, ensure, rows, tsv

HOME = ROOT / "study/g101"


def references():
    result = []
    early = list(rows(ROSTER.parent / "audit.tsv.gz"))
    late = list(rows(META / "audit.tsv.gz"))
    for v in VERSIONS:
        source = early if v in VERSIONS[:2] else late
        for r in rows(BASE / "results/references.tsv"):
            key = r["source"]
            hits = [
                t
                for t in source
                if t.get("version", t.get("release") + ".0" if "release" in t else "") == v
                and t["identifier"] == key
            ]
            ensure(
                len(hits) <= 1
                and all(
                    t["terminal"] == "unique"
                    and t["reused"] == "0"
                    and t.get("id_multiple", t.get("duplicate_set")) == "0"
                    and t.get("correction_list", "0") == "0"
                    for t in hits
                ),
                "ambiguous record",
            )
            t = hits[0] if hits else {}
            result.append(
                {
                    "version": v,
                    "k3": r["k3"],
                    "arm": r["arm"],
                    "source": key,
                    "row": t.get("row", ""),
                    "label": t.get("leaf_sha256", ""),
                }
            )
    return result


def select(raw, names):
    text = raw.decode("utf-8-sig")
    tips = LABEL.findall(text)
    ensure(len(tips) == text.count(",") + 1, "terminal count")
    mapping = {}
    for j, tag in enumerate(tips):
        src = tag.split("_")[-1]
        if src in names:
            k, sha = names[src]
            ensure(
                sha256(tag.encode()).hexdigest() == sha and k not in mapping.values(),
                "tag mismatch " + src,
            )
            mapping[str(j)] = k
    if not mapping:
        return None
    numbers = iter(str(i) for i in range(len(tips)))
    tree, _, _ = parse_published(LABEL.sub(lambda _: next(numbers), text))
    return prune(tree, mapping)


def count(tree, right, c):
    present = leaves(tree)
    parts = cuts(tree)
    votes = {}
    for r in sorted(right):
        for e in (OTHER, BYQM):
            votes[r, e] = direction(parts, E, r, e, c) if {E, r, e, c} <= present else ""
    return present, votes


def summarize(cells):
    grades = []
    for kind in ("runs", "transcript", "paired_runs", "paired_transcript"):
        focus = OTHER if kind.endswith("runs") else BYQM
        shared = {(r["position"], r["R"]) for r in cells if r["pattern"]}
        for version, key in [("2.1", "old"), ("3.0", "new")]:
            data = defaultdict(Counter)
            for r in cells:
                if (
                    r["e"] == focus
                    and r["old"]
                    and r["new"]
                    and (not kind.startswith("paired") or (r["position"], r["R"]) in shared)
                ):
                    data[r["position"], r["locus"]][r[key]] += 1
            entries = [
                (pos, locus, tuple(v[x] for x in "ABCU"))
                for (pos, locus), v in sorted(data.items())
            ]
            _, pieces = classify(entries)
            for label, part in zip(HALVES, pieces, strict=True):
                grades.append(dict(kind=kind, version=version, part=label, **part))
    return grades


def survey(early):
    labels = references()
    reg = {v: {int(r["k3"]): r for r in labels if r["version"] == v and r["row"]} for v in VERSIONS}
    ensure(
        not any(r["arm"] == "R" for r in reg["1.1"].values())
        and not any(r["arm"] == "e" for r in reg["4.0"].values()),
        "unexpected arm",
    )
    ref = reg["2.1"]
    names = {r["source"]: (i, r["label"]) for i, r in ref.items()}
    ensure(set(ref) == {2825, 4583, 6946, 9694, 10115, E, BYQM, OTHER}, "reference set")
    right = {i for i in ref if ref[i]["arm"] == "R"}
    c = 10115
    tags = {str(i).encode(): i for i in ref}
    manifest = originals()
    ledger = []
    cells = []
    for ordinal, locus, newick in release_rows(K3):
        if not ordinal:
            continue
        entry = manifest.get(("2.1", locus))
        study = None
        if entry:
            raw = (early / ("2.1-" + locus + ".tree")).read_bytes()
            ensure(sha256(raw).hexdigest() == entry["sha256"], "early digest")
            study = select(raw, names)
        p, a = count(study, right, c)
        q, b = count(integers(newick, tags), right, c)
        header = {"position": ordinal - 1, "locus": locus}
        ledger.append(
            dict(
                **header,
                has_file=int(bool(entry)),
                old=",".join(map(str, sorted(p))),
                new=",".join(map(str, sorted(q))),
            )
        )
        for r in sorted(right):
            group = "".join(v[r, e] for v in (a, b) for e in (BYQM, OTHER))
            for e in (OTHER, BYQM):
                cells.append(
                    dict(
                        **header,
                        R=r,
                        e=e,
                        old=a[r, e],
                        new=b[r, e],
                        pattern=group if len(group) == 4 else "",
                    )
                )
    pairs = [
        {k: r[k] for k in ("position", "locus", "R", "pattern")}
        for r in cells
        if r["e"] == OTHER and r["pattern"]
    ]
    calls = [{k: v for k, v in r.items() if k != "pattern"} for r in cells]
    files = {}
    for k, data in [
        ("references", labels),
        ("ledger", ledger),
        ("calls", calls),
        ("pairs", pairs),
        ("grades", summarize(cells)),
    ]:
        files[k + ".tsv"] = tsv(data)
    files["manifest.json"] = dump({k: sha256(v.encode()).hexdigest() for k, v in files.items()})
    return files


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--early", type=Path, required=True)
    p.add_argument("--out", type=Path)
    args = p.parse_args()
    if args.out:
        args.out.mkdir()
    for k, v in survey(args.early).items():
        if args.out:
            (args.out / k).write_text(v)
        else:
            ensure(v == (HOME / "results" / k).read_text(), k)
