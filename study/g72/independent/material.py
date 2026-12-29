"""G72. Recompute every counterexample's forcing votes by independently colouring the original trees."""

import argparse
import json
import subprocess
from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory, TemporaryFile

from study.g40.constraints.history import check, read, verified
from study.g40.independent import audit
from study.g66.independent.check import STUDY
from tibo.benchmark import deliver
from tibo.systematics import tsv

HERE = STUDY / "g72"
META = {
    r["panel"]: r
    for r in map(
        json.loads, (STUDY / "topologies/sources.jsonl").read_text().splitlines()
    )
}


def exact(vectors):
    """Independent rational decision, preserving marker ordinals and unresolved quartets."""
    result = []
    for half in (None, 0, 1):
        m = [
            v
            for j, v in enumerate(vectors)
            if sum(v) and (half is None or j % 2 == half)
        ]
        if len(m) < 2:
            result.extend([len(m), "single" if m else "missing"])
            continue
        winners = []
        for k in range(3):
            values = [Fraction(x[k], sum(x)) for x in m]
            if 2 * (sum(values) - max(values)) > len(values) - 1:
                winners.append("ABC"[k])
        check(len(winners) <= 1, "two strict majorities")
        result.extend([len(m), winners[0] if winners else "mixed"])
    return tuple(result)


def measure(exe, trees, p, extra, ref, arms, pairs):
    current = {}
    queries = defaultdict(set)
    for n, u, _ in pairs:
        queries[n].add(u)
    for n, units in sorted(queries.items()):
        current[n] = *arms[n], sorted(units)
    with TemporaryFile(mode="w+t", encoding="ascii") as fp:
        genes = audit.feed(
            fp, META[p], trees / p / "topologies.tsv.gz", ref, current, extra
        )
        with subprocess.Popen([str(exe)], stdin=fp, stdout=subprocess.PIPE) as job:
            cells = defaultdict(list)
            for gene in genes:
                check(job.stdout.readline().decode().strip() == gene, "locus order")
                for n, (_, _, _, units) in current.items():
                    for q in ("O", "I"):
                        for u in units:
                            v = audit.CELL.unpack(job.stdout.read(audit.CELL.size))
                            check(
                                v[0] * v[1] * v[2] * v[3] == sum(v[4:]),
                                "quartet dimensions",
                            )
                            cells[n, u, q].append(v[4:])
            check(not job.stdout.read(1) and job.wait() == 0, "truncated quartet audit")
    return genes, {k: cells[k] for k in pairs}


def compute(exe, trees, witness):
    verified(witness, "votes.tsv.gz")
    evidence = list(read(witness / "votes.tsv.gz"))
    blocks, records, extra, refs = audit.registration(STUDY)
    native = {
        r["record"]: (r["study"], int(r["tip"]))
        for r in read(STUDY / "voucher2/incidence.tsv.gz")
    }
    scaffold = audit.tree(STUDY, records)
    inside = defaultdict(set)
    for r in reversed(scaffold[0]):
        if r["sample"]:
            inside[r["node"]].add(int(r["left"]))
        inside[r["parent"]].update(inside[r["node"]])
    claims = defaultdict(dict)
    for r in evidence:
        p = r["panel"]
        source = audit.PANELS[p]
        dropped = {refs[source][i] for i in inside[r["clade"]] if i in refs[source]}
        check(
            dropped == set(map(int, filter(None, r["withdrawn"].split(",")))),
            "wrong projection",
        )
        check(
            native[r["record"]] == (source, extra[source][r["unit"]])
            and blocks[r["unit"]] == r["cause_block"],
            "wrong focal record",
        )
        key = r["cause"], r["unit"], r["question"]
        for withdrawal, fields in (
            ((), "n vote n0 half0 n1 half1"),
            (tuple(sorted(dropped)), "after_n after after_n0 after0 after_n1 after1"),
        ):
            grade = tuple(r[k] for k in fields.split())
            check(
                grade == claims[p, withdrawal].setdefault(key, grade),
                "inconsistent repeated profile",
            )
    detail = []
    ledger = []
    stats = Counter()
    originals = {}
    for (p, withdrawal), expected in sorted(claims.items()):
        source = audit.PANELS[p]
        pool = {i: t for i, t in refs[source].items() if t not in withdrawal}
        arms = dict(audit.sides(scaffold, pool))
        active = set()
        for n, u, q in expected:
            a, b, c = map(len, arms[n])
            dims = (a, b, c) if q == "I" else (a + b, c, len(pool) - a - b - c)
            if min(dims) > 0:
                active.add((n, u, q))
            else:
                check(expected[n, u, q] == ("0", "missing") * 3, "a role is empty")
        if active:
            genes, counts = measure(exe, trees, p, extra[source], pool, arms, active)
        for key, grade in sorted(expected.items()):
            n, u, q = key
            digest = ""
            if key in active:
                v = counts[key]
                check(tuple(map(str, exact(v))) == grade, "independent grade")
                digest = sha256(
                    "".join(
                        f"{g}\t{a}\t{b}\t{c}\t{d}\n"
                        for g, (a, b, c, d) in zip(genes, v, strict=True)
                    ).encode()
                ).hexdigest()
                if not withdrawal:
                    originals[p, key] = v
                else:
                    for j, (gene, x, y) in enumerate(
                        zip(genes, originals[p, key], v, strict=True)
                    ):
                        check(
                            all(a >= b for a, b in zip(x, y, strict=True)),
                            "new quartet after deletion",
                        )
                        detail.append(
                            {
                                "panel": p,
                                "node": n,
                                "unit": u,
                                "question": q,
                                "withdrawn": ",".join(map(str, withdrawal)),
                                "position": j,
                                "locus": gene,
                                "a": x[0],
                                "b": x[1],
                                "c": x[2],
                                "unresolved": x[3],
                                "after_a": y[0],
                                "after_b": y[1],
                                "after_c": y[2],
                                "after_unresolved": y[3],
                            }
                        )
                method = "recount" if withdrawal else "baseline"
            else:
                method = "empty_role"
            stats[method] += 1
            ledger.append(
                dict(
                    panel=p,
                    node=n,
                    unit=u,
                    question=q,
                    withdrawn=",".join(map(str, withdrawal)),
                    method=method,
                    vectors_sha256=digest,
                    **dict(
                        zip(
                            ["n", "vote", "n0", "half0", "n1", "half1"],
                            grade,
                            strict=True,
                        )
                    ),
                )
            )
    print(len(evidence), stats, len(detail), flush=True)
    return {"profiles.tsv": tsv(ledger), "markers": detail}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path)
    p.add_argument("--trees", type=Path, required=True)
    p.add_argument("--witness", type=Path, default=HERE / "witness")
    args = p.parse_args()
    with TemporaryDirectory() as tmp:
        exe = Path(tmp) / "census"
        subprocess.run(
            [
                "c++",
                "-O3",
                "-std=c++17",
                str(STUDY / "g40/independent/ledger.cpp"),
                "-o",
                str(exe),
            ],
            check=True,
        )
        print(
            deliver(
                args.out or HERE / "independent/materials",
                compute(exe, args.trees, args.witness),
                args.out is None,
            )
        )
