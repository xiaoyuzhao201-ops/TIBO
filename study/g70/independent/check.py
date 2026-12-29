"""Read Kew tree splits directly and regrade each window without TIBO imports."""

import argparse
import csv
import gzip
import re
from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
from pathlib import Path

HERE = Path(__file__).resolve().parents[1]
STUDY = HERE.parent
RUN = re.compile(r"(?<![a-zA-Z0-9])[DES]RR[0-9]+(?![a-zA-Z0-9])")


def read(path):
    with (gzip.open if path.suffix == ".gz" else open)(
        path, "rt", encoding="utf-8-sig"
    ) as f:
        yield from csv.DictReader(f, delimiter="\t", quoting=csv.QUOTE_NONE)


def get(r, names):
    return tuple(r[k] for k in names.split())


def tree(text, ids):
    # A closing parenthesis contributes the union of descendants as one split.
    pieces = re.findall(r"\(|\)|(?<=[(,])[^:(),;]+", text)
    counts = Counter(x for item in pieces for x in RUN.findall(item))
    bit, parts = [0], set()
    for w in pieces:
        if w == "(":
            bit.append(0)
        elif w == ")":
            b = bit.pop()
            bit[-1] |= b
            if b:
                parts.add(b)
        elif w in ids and counts[w.split("_")[-1]] == 1:
            bit[-1] |= ids[w]
    assert len(bit) == 1
    return bit[0], parts


def replay(records, originals, historical):
    files = {r["path"]: r["sha256"] for r in read(STUDY / "maundia/sources.tsv")}
    reg = list(read(HERE / "counts/registration.tsv"))
    mask = {
        r["tip"]: 1 << j for j, r in enumerate(read(STUDY / "g67/counts/materials.tsv"))
    }
    for v in ("1.1", "2.1"):
        a, b = (records / f"k{v}{s}" for s in ("-sequence_manifest.txt", ".tree"))
        for path in (a, b):
            assert sha256(path.read_bytes()).hexdigest() == files[path.name]
        listing = list(read(a))
        counts = Counter(x for r in listing for x in RUN.findall(r["Sequence_ID"]))
        names = re.findall(r"(?<=[(,])[^:(),;]+", b.read_text())
        ids = {}
        for r in reg:
            if r["version"] != v:
                continue
            run = r["run"]
            if not int(r["eligible"]):
                assert not counts[run]
                continue
            source = listing[int(r["rows"]) - 1]
            assert counts[run] == 1 and source["Sequence_ID"].strip() == run
            (name,) = (s for s in names if s.endswith("_" + run))
            assert sha256(name.encode()).hexdigest() == r["leaf_sha256"]
            ids[name] = mask[r["tip"]]
        ledger = {
            r["gene"]: r["sha256"]
            for r in read(STUDY / "g36/originals.tsv")
            if r["release"] == v
        }
        for (version, locus), queries in historical.items():
            if version != v:
                continue
            if locus not in ledger:
                assert all(r["missing_file"] == "1" and not r["vote"] for r in queries)
                continue
            raw = (originals / f"{v}-{locus}.tree").read_bytes()
            assert sha256(raw).hexdigest() == ledger[locus]
            seen, splits = tree(raw.decode("utf-8-sig"), ids)
            for r in queries:
                assert r["missing_file"] == "0"
                missing = "".join(k for k in "LReC" if not mask[r[k]] & seen)
                assert missing == r["missing"]
                if missing:
                    assert not r["vote"]
                    continue
                a, b, c, d = (mask[r[k]] for k in "LReC")
                total = a + b + c + d
                votes = {
                    letter
                    for letter, y in zip("ABC", (b, c, d))
                    for part in splits
                    if part & total in (a + y, total - a - y)
                }
                assert len(votes) <= 1 and r["vote"] == next(iter(votes), "U")


def classify(series):
    if len(series) < 2:
        return "missing" if not series else "single"
    for letter in "ABC":
        values = [Fraction(v.count(letter), len(v)) for v in series]
        total = sum(values)
        if all((total - x) * 2 > len(values) - 1 for x in values):
            return letter
    return "mixed"


def main(records=None, originals=None):
    if not __debug__:
        raise RuntimeError("requires assertions")
    historical = defaultdict(list)
    observations = defaultdict(dict)
    for path, provider in (
        (HERE / "counts", "version"),
        (STUDY / "g67/counts", "panel"),
    ):
        for r in read(path / "quartets.tsv.gz"):
            if provider == "version":
                historical[get(r, "version locus")].append(r)
            if r["vote"]:
                observations[get(r, provider + " node record")][
                    get(r, "position R")
                ] = r["vote"]
    if records:
        replay(records, originals, historical)
    count = 0
    for r in read(HERE / "results/profiles.tsv"):
        h, z = [observations[get(r, k + " node record")] for k in ("version", "panel")]
        intersection = h.keys() & z.keys()
        for tag, data in (("K_", h), ("Z_", z)):
            votes = defaultdict(str)
            for k, x in data.items():
                if r["window"] == "native" or k in intersection:
                    votes[int(k[0])] += x
            for i, num, verdict in (
                (0, "n0", "half0"),
                (1, "n1", "half1"),
                (None, "n", "vote"),
            ):
                series = [v for j, v in votes.items() if i is None or j % 2 == i]
                assert len(series) == int(r[tag + num])
                assert classify(series) == r[tag + verdict]
                count += 1
    limits = 0
    for r in read(HERE / "contrast/limits.tsv"):
        h, z = [observations[get(r, k + " node record")] for k in ("version", "panel")]
        intersection = h.keys() & z.keys()
        common = {k[0] for k in intersection}
        data = h if r["source"] == "K" else z
        votes = defaultdict(str)
        for k, x in data.items():
            if r["half"] != "all" and int(k[0]) % 2 != int(r["half"]):
                continue
            if (
                r["window"] == "native"
                or k in intersection
                or (r["window"] == "loci" and k[0] in common)
            ):
                votes[k[0]] += x
        assert len(votes) == int(r["n"]) and sum(map(len, votes.values())) == int(
            r["quartets"]
        )
        for code in "ABC":
            data = [Fraction(v.count(code), len(v)) for v in votes.values()]
            tot = sum(data)
            assert min((tot - x) / (len(data) - 1) for x in data) == Fraction(r[code])
            limits += 1
    print(count, "subset grades;", limits, "bounds; Kew trees checked:", bool(records))


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--records", type=Path)
    p.add_argument("--originals", type=Path)
    args = p.parse_args()
    main(args.records, args.originals)
