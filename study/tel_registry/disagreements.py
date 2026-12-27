"""Two different G22 questions, with G23 fixed witnesses joined by node and peer."""

import argparse
import sys
from collections import Counter
from hashlib import sha256
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from registry import USED, check, indexed, parts, read_text_bytes, rows, tsv


def collect(root):
    USED.clear()
    source = indexed(root, "g23/inputs/candidates.tsv.gz", "node")
    runs = indexed(root, "g27/initial/literal_runs.tsv.gz", "node")
    check(
        runs.keys() == source.keys() and all(runs[n]["id"] == r["id"] for n, r in source.items()),
        "G22 join",
    )
    questions = {
        (n, s)
        for n, r in source.items()
        if (r["genetic"], r["published"]) == ("1", "0")
        for s in ("nuclear", "chen", "onekp")
        if r["tree_" + s] == "conflict"
    }
    pairs = {}
    for r in rows(root, "g23/inputs/matching.tsv.gz"):
        if r["policy"] == "literal_runs" and r["peer"] == "nuclear":
            check(r["left"] not in pairs, "duplicate matched sample")
            pairs[r["left"]] = r["peer_sample"]
    check(len(set(pairs.values())) == len(pairs) == 7272, "run set")
    tips = {r["left"]: r["id"] for r in rows(root, "g23/inputs/scaffold.tsv.gz") if r["sample"]}
    matrix = indexed(root, "g23/inputs/matrix.tsv.gz", "test")
    witness = {}
    for r in rows(root, "g23/results/comparisons.tsv.gz"):
        key = (r["node"], r["peer"])
        if key not in questions or r["kind"] != "three" or r["profile"] != "main":
            continue
        q = (*key, r["policy"])
        votes = {r["a"], r["b"]}
        call = "supports" if votes == {"xz"} else "counter" if votes & {"xy", "yz"} else "unresolved"
        check(
            q not in witness
            and call == r["verdict"]
            and r["primary"] == "0"
            and {r["branch"], r["witness"]} <= set(parts(r["projected"])),
            q,
        )
        witness[q] = r
    crossed = []
    verdicts = Counter()
    seen = set()
    for n, s in sorted(questions):
        k, z = (runs[n]["old_paired_" + x] for x in ("kew4", "nuclear")) if s == "nuclear" else ("", "")
        fixed = witness.get((n, s, "literal_runs"))
        extra = [""] * 12
        if fixed:
            check(s == "nuclear", n)
            seq = matrix[fixed["test"]]
            t = [seq[i] for i in "xzy"]
            check(len(set(t)) == 3 and set(t) <= pairs.keys(), n)
            omitted = parts(seq["exclude"])
            check(
                len(omitted) == len(set(omitted))
                and set(omitted) <= pairs.keys() - set(t)
                and len(pairs) - 3 - len(omitted) == int(fixed["d"]),
                n,
            )
            extra = (
                [fixed[x] for x in ("test", "branch", "witness", "a", "b", "verdict")]
                + [tips[i] for i in t]
                + [pairs[i] for i in t]
            )
            if k == z == "ab":
                verdicts[fixed["verdict"]] += 1
                seen.add(fixed["witness"])
        crossed.append(
            [
                n,
                source[n]["id"],
                s,
                source[n]["confirming"],
                witness[n, s, "overlap"]["witness"],
                witness[n, s, "same_unit"]["witness"],
                k,
                z,
                *extra,
            ]
        )
    alt = indexed(root, "contrary/cases.tsv", "node")
    opposed = []
    for n, r in sorted(source.items()):
        if r["paired_kew4"] != "ab" or r["paired_nuclear"] not in ("ac", "bc"):
            continue
        k, z = [runs[n]["old_paired_" + x] for x in ("kew4", "nuclear")]
        x = alt[n]
        kept = k == "ab" and z in ("ac", "bc")
        check(
            (x["z_reference"], x["g10_gate"]) == (r["paired_nuclear"], r["gate"])
            and kept == (int(x["literal_loci"]) > 0),
            n,
        )
        opposed.append(
            [
                n,
                r["id"],
                r["gate"],
                r["paired_kew4"],
                r["paired_nuclear"],
                k,
                z,
                x["unit_loci"],
                x["literal_loci"],
                x["lost"],
            ]
        )
    check(
        {r[0] for r in opposed} == alt.keys() and not alt.keys() & {r[0] for r in crossed},
        "disjoint questions",
    )
    files = []
    for name in sorted(USED):
        raw = read_text_bytes(root / name)
        files.append([name, len(raw), sha256(raw).hexdigest()])
    print(len({r[0] for r in crossed}), len(crossed), len(seen), dict(verdicts), len(opposed))
    return {
        "evidence_sources.tsv": tsv(["path", "bytes", "sha256"], files),
        "crossed.tsv": tsv(
            [
                "node",
                "id",
                "peer",
                "confirming",
                "overlap_witness",
                "unit_witness",
                "k",
                "z",
                "test",
                "branch",
                "witness",
                "a",
                "b",
                "verdict",
                "kew_x",
                "kew_z",
                "kew_y",
                "z24_x",
                "z24_z",
                "z24_y",
            ],
            crossed,
        ),
        "opposed.tsv": tsv(
            ["node", "id", "gate", "unit_k", "unit_z", "k", "z", "unit_loci", "run_loci", "lost"], opposed
        ),
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--study", type=Path, default=Path("study"))
    cli.add_argument("--out", type=Path)
    args = cli.parse_args()
    if args.out:
        args.out.mkdir(parents=True, exist_ok=False)
    for name, body in collect(args.study.resolve(strict=True)).items():
        if args.out:
            (args.out / name).write_bytes(body)
        else:
            check((HERE / name).read_bytes() == body, name)
