"""Frozen-case SQL comparison. Requires only the two raw identifier manifests."""

import argparse
import csv
import gzip
import re
import sqlite3
from hashlib import sha256
from pathlib import Path

HOME = Path(__file__).resolve().parent


def need(cond, msg):
    if not cond:
        raise ValueError(msg)


def table(name):
    with gzip.open(HOME / (name + ".tsv.gz"), "rt", encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def main():
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument("kew3", type=Path)
    args.add_argument("kew4", type=Path)
    a = args.parse_args()
    with (HOME / "sources.tsv").open(encoding="utf-8") as f:
        expected = {
            r["release"]: r["sha256"]
            for r in csv.DictReader(f, delimiter="\t")
            if r["type"] == "manifest"
        }
    db = sqlite3.connect(":memory:")
    db.execute("create table hits(v integer,i integer,n integer,tok text)")
    for v, folder in [(3, a.kew3), (4, a.kew4)]:
        file = folder / "sequence_manifest.txt"
        need(sha256(file.read_bytes()).hexdigest() == expected[str(v)], "input version")
        with file.open(encoding="utf-8-sig", newline="") as fp:
            for i, row in enumerate(csv.DictReader(fp, delimiter="\t"), 1):
                value = row["Sequence_ID"].strip()
                tokens = re.findall("(?:ERR|SRR|DRR)[0-9]+", value)
                if tokens:
                    need(
                        "_".join(tokens) == value
                        and row["Repository_name"] == "INSDC"
                        and row["Sequence_type"] == "Read",
                        "mixed identifier",
                    )
                    db.executemany(
                        "insert into hits values(?,?,?,?)",
                        [(v, i, len(tokens), t) for t in tokens],
                    )
    # This special-case reduction is valid only when all 3.0 run sets are
    # singletons and every token has one occurrence per release.
    need(
        db.execute("select max(n)from hits where v=3").fetchone() == (1,),
        "Kew 3 singletons",
    )
    db.execute("create unique index uses on hits(tok,v)")
    joined = list(
        db.execute(
            "select a.i,b.i,b.n,a.tok from hits a join hits b using(tok)where a.v=3 and b.v=4"
        )
    )
    full = {(str(i), str(j), t) for i, j, n, t in joined if n == 1}
    partial = {(str(i), str(j)) for i, j, n, _ in joined if n > 1}
    pairs = table("pairs")
    need(
        len(full) == len(pairs)
        and full == {(r["k3_row"], r["k4_row"], r["runs"]) for r in pairs},
        "whole-set agreement",
    )
    rows = table("audit")
    for v in ["3", "4"]:
        hits = {
            (r["row"], r["peer_rows"]) if v == "3" else (r["peer_rows"], r["row"])
            for r in rows
            if r["release"] == v and r["status"] == "partial"
        }
        need(partial == hits, "partial-set agreement")
    print("SQL full/partial matches", len(full), len(partial))


if __name__ == "__main__":
    main()
