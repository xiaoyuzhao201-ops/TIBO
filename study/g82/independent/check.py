"""Verify every triple profile and report the half and locus attaining each joint minimum."""

import argparse
import csv
import gzip
from collections import Counter, defaultdict
from fractions import Fraction
from math import lcm
from pathlib import Path

BASE = Path(__file__).resolve().parents[1]
KEY = ["version", "panel", "node", "block", "record"]


def read(name):
    op = gzip.open if name.endswith(".gz") else open
    with op(BASE / name, "rt", encoding="utf-8") as f:
        yield from csv.DictReader(f, delimiter="\t")


def key(r):
    return tuple(r[k] for k in KEY)


def replay():
    assert __debug__, "requires assertions"
    seq = defaultdict(list)
    for r in read("counts/observed.tsv.gz"):
        parts = []
        for raw in r["counts"].split(";"):
            if raw != "-":
                parts.append({s[:6]: int(s[7:]) for s in raw.split(",")})
        seq[key(r)].append((int(r["position"]), r["locus"], parts))
    freq = {
        (key(r), r["source"], r["window"], r["triple"]): int(r["count"])
        for r in read("results/frequencies.tsv")
    }
    switches = {(key(r), r["source"], r["I"]): r for r in read("results/changes.tsv")}
    tested = 0
    out = [
        "\t".join(
            KEY
            + [
                "source",
                "window",
                "triple",
                "half",
                "n",
                "drop_position",
                "drop_locus",
                "minimum",
            ]
        )
    ]
    for r in read("results/profiles.tsv"):
        source, w = r["source"], r["window"]
        start = 0 if source == "K" else 3
        groups = defaultdict(list)
        names = {}
        total = Counter()
        flags = Counter()
        for i, locus, parts in seq[key(r)]:
            selected = (
                parts[:1]
                if w == "closest"
                else parts[-1:]
                if w == "farthest"
                else parts
            )
            obs = Counter()
            for piece in selected:
                for t, n in piece.items():
                    obs[t[start : start + 3]] += n
            names[i] = locus
            groups[i].append(obs)
            total.update(obs)
            (letter,) = {v[0] for v in obs}
            cc = obs[letter + "CC"]
            flags[
                letter,
                "no_CC" if not cc else "all_CC" if cc == obs.total() else "some_CC",
            ] += 1
        if w == "full":
            for letter in "ABCU":
                s = switches.pop((key(r), source, letter))
                assert int(s["pairs"]) == sum(
                    int(s[col]) for col in ("no_CC", "some_CC", "all_CC")
                )
                for col in ("no_CC", "some_CC", "all_CC"):
                    assert int(s[col]) == flags[letter, col]
        assert len(groups) == int(r["n"]) and sum(map(len, groups.values())) == int(
            r["pairs"]
        )
        assert total.total() == int(r["quintets"])
        for triple, count in total.items():
            assert freq.pop((key(r), source, w, triple)) == count
        for j, question in enumerate(("I", "left", "right", "joint")):
            called = ""
            for answer in ("BCC", "CCC") if j == 3 else "ABC":
                if j == 3:
                    assert int(r[answer]) == total[answer]
                shares = {}
                allowed = {t for t in total if (t if j == 3 else t[j]) == answer}
                for i, items in groups.items():
                    shares[i] = sum(
                        Fraction(sum(c[t] for t in allowed), c.total()) for c in items
                    ) / len(items)
                low = []
                for part in ("all", "0", "1"):
                    active = {
                        i: x
                        for i, x in shares.items()
                        if part == "all" or i % 2 == int(part)
                    }
                    assert len(active) == int(r["n" + ("" if part == "all" else part)])
                    factor = lcm(*(s.denominator for s in active.values()))
                    points = {i: int(s * factor) for i, s in active.items()}
                    full = sum(points.values())
                    num, locus = min((full - amount, i) for i, amount in points.items())
                    value = Fraction(num, factor * (len(points) - 1))
                    low.append(value)
                    if j == 3:
                        out.append(
                            "\t".join(
                                (
                                    *key(r),
                                    source,
                                    w,
                                    answer,
                                    part,
                                    str(len(points)),
                                    str(locus),
                                    names[locus],
                                    str(value),
                                )
                            )
                        )
                assert min(low) == Fraction(r[question + "_" + answer])
                if min(low) > Fraction(1, 2):
                    assert not called
                    called = answer
                tested += 1
            assert r[question] == called
    assert not freq and not switches
    print(tested, "exact minima verified")
    return "\n".join(out) + "\n"


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--out", type=Path)
    a = p.parse_args()
    data = replay()
    if a.out:
        with a.out.open("x") as f:
            f.write(data)
    else:
        assert (BASE / "independent/withdrawals.tsv").read_text() == data
