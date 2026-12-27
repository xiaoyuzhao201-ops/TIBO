"""Regression checks for TEL 0.1.1 through 0.15.0 and pre-change SQLite snapshots."""

import argparse
import csv
import gzip
import hashlib
import json
import shutil
import sys
import tempfile
from copy import deepcopy
from pathlib import Path

BASE = Path(__file__).resolve().parent
sys.path.insert(0, str(Path.cwd()))
from tibo import VERSION
from tibo.notation import decode, encode, read_document
from tibo.research import upgrade
from tibo.schema import SCHEMA, VERSIONS, collections_for, layout
from tibo.store import connect, export, ingest
from tibo.validate import canonical, links, loads, validate

LAST = "0.15.0"
VERS = ("0.1.1", "0.1.2", "0.1.3", *(f"0.{v}.0" for v in range(2, 16)))
NAMES = [
    "agreement",
    "domains",
    "fit",
    "induced",
    "joint",
    "lineage",
    "loci",
    "modern",
    "panels",
    "tied",
    "tip-states",
]
REAL = (1, 2, 7, 18, 19, 20)
APP_ID = 0x54454C32
LIMIT = 85_000_000
DB = "before.sqlite"


def check(ok, why):
    if not ok:
        raise ValueError(why)


def sha(raw):
    return hashlib.sha256(raw).hexdigest()


def checksum(obj):
    return sha(canonical(obj).encode())


def filehash(path):
    h = hashlib.sha256()
    with path.open("rb") as s:
        for data in iter(lambda: s.read(1 << 20), b""):
            h.update(data)
    return h.hexdigest()


def text(obj):
    return json.dumps(obj, sort_keys=True, indent=2, ensure_ascii=False, allow_nan=False) + "\n"


def contracts():
    check(tuple(VERSIONS[: len(VERS)]) == VERS, "old version ordering")
    check(
        SCHEMA["$schema"] == "https://json-schema.org/draft/2020-12/schema"
        and SCHEMA["required"] == ["tel"]
        and SCHEMA["type"] == "object",
        "root schema",
    )
    result = {}
    for v in VERSIONS:
        obj = layout(v)
        actual = [r["then"] for r in SCHEMA["allOf"] if r["if"]["properties"]["tel"]["const"] == v]
        check(actual == [obj] and v in SCHEMA["properties"]["tel"]["enum"], ("schema branch", v))
        definitions = {}

        def resolve(item, definitions=definitions):
            if isinstance(item, dict):
                if "$ref" in item:
                    ref = item["$ref"]
                    check(ref.startswith("#/$defs/"), ("unrecognised reference", ref))
                    key = ref[len("#/$defs/") :]
                    check(key in SCHEMA["$defs"], ("unresolved type", ref))
                    if key not in definitions:
                        definitions[key] = SCHEMA["$defs"][key]
                        resolve(definitions[key])
                for value in item.values():
                    resolve(value)
            elif isinstance(item, list):
                for value in item:
                    resolve(value)

        resolve(obj)
        if v not in VERS:
            # New collections may be empty in every legacy example. A dangling
            # item reference would otherwise pass a round trip without a lookup.
            continue
        result[v] = {
            "collections": list(collections_for(v).items()),
            "layout": checksum(obj),
            "definitions": len(definitions),
            "closure": checksum(definitions),
        }
    return result


def examples():
    # Freeze the old fixture set. New releases may add other fixtures.
    folder = Path("tests/fixtures")
    f = {k: read_document(folder / (k + ".tel")) for k in NAMES}
    f["synthetic"] = read_document(folder / "synthetic.tel.json")
    docs = list(f.values())
    for v, k in (
        ("0.1.1", "synthetic"),
        ("0.1.2", "synthetic"),
        ("0.3.0", "modern"),
        ("0.13.0", "joint"),
        ("0.14.0", "joint"),
        (LAST, "joint"),
    ):
        name = "test.015.legacy" if v == LAST else "baseline." + v
        doc = {field: deepcopy(f[k].get(field, [])) for field in collections_for(v)}
        doc.update(tel=v, dataset="synthetic", release=name)
        docs.append(validate(doc))
    check(
        len(docs) == 18
        and {d["tel"] for d in docs} == set(VERS)
        and all(d["dataset"] == "synthetic" for d in docs),
        "synthetic coverage",
    )
    return docs


def fingerprint(doc):
    v = doc["tel"]
    check(set(doc) == {"tel", "dataset", "release", *collections_for(v)}, "collections")
    members = []
    lines = [f"TEL {v} {doc['dataset']} {doc['release']}"]
    graph = set()
    for kind in collections_for(v):
        for i, r in enumerate(doc[kind]):
            body = canonical({k: v for k, v in r.items() if k != "id"})
            lines.append(f"{kind} {r['id']} {body}")
            members.append((r["id"], kind, i, checksum(r)))
            for p, t, _ in links(kind, r, v):
                graph.add((r["id"], p, t))
    return {
        "tel": v,
        "collections": len(collections_for(v)),
        "records": len(members),
        "links": len(graph),
        "json": checksum(doc),
        "lines": sha(("\n".join(lines) + "\n").encode()),
        "members": checksum(sorted(members)),
        "edges": checksum(sorted(graph)),
    }


def historic(legacy=None, expected=None):
    if legacy:
        with legacy.open() as s:
            rows = list(csv.reader(s, delimiter="\t"))
        check(len(rows) == 20, "historical ledger length")
    out = {}
    docs = []
    for n in range(1, 21):
        key = f"r20261226.{n}"
        p = Path("data/history") / (key + ".tel.json.gz")
        d = loads(gzip.decompress(p.read_bytes()).decode("utf-8-sig"))
        check(d["dataset"] == "literature" and d["release"] == key, ("identity", key))
        fields = fingerprint(d)
        if legacy:
            r = rows[n - 1]
            check(
                r
                == [
                    key,
                    *(str(fields[x]) for x in ("tel", "collections", "records", "links", "json", "lines")),
                    "same" if n == 20 else "ok",
                ],
                ("pre-existing checks", key),
            )
        if expected is not None:
            check(expected[key] == fields, ("source or graph drift", key))
        out[key] = fields
        docs.append(d)
    check({r["tel"] for r in out.values()} == set(VERS), "historical layouts")
    if expected is not None:
        check(out == expected, "release map")
    return out, docs


def sqlite_check(db):
    check(db.execute("PRAGMA application_id").fetchone() == (APP_ID,), "SQLite app")
    check(db.execute("PRAGMA integrity_check").fetchall() == [("ok",)], "SQLite integrity")
    check(not db.execute("PRAGMA foreign_key_check").fetchall(), "SQLite foreign keys")


def sql_rows(db, key, fields):
    row = db.execute("SELECT tel,digest FROM releases WHERE id=?", (key,)).fetchone()
    check(row == (fields["tel"], fields["json"]), ("SQL header", key))
    for kind, sql in (
        ("edges", "SELECT subject,predicate,object FROM links"),
        ("members", "SELECT id,kind,ordinal,digest FROM members"),
    ):
        rows = sorted(db.execute(sql + " WHERE release=?", (key,)))
        check(checksum(rows) == fields[kind], ("SQL", key, kind))


def capture(folder, docs, expected, ledger, seed):
    check(VERSION == LAST and not folder.exists(), "capture requires TEL 0.15.0 and a new directory")
    folder.mkdir(parents=True)
    snapshot = folder / DB
    if seed:
        check(seed.stat().st_size < 2_000_000, "seed size")
        shutil.copyfile(seed, snapshot)
    hist = {}
    if ledger:
        hist, real = historic(legacy=ledger)
        docs = docs + [real[i - 1] for i in REAL]
    with connect(snapshot) as db:
        db.execute(f"PRAGMA max_page_count={LIMIT // db.execute('PRAGMA page_size').fetchone()[0]}")
        already = {x for (x,) in db.execute("SELECT id FROM releases")}
        if seed:
            check(len(already) == 13 and already <= expected["examples"].keys(), "seed membership")
        check(db.execute("PRAGMA user_version").fetchone() == (4,), "database baseline version")
        for d in docs:
            key = d["release"]
            fields = (hist if d["dataset"] == "literature" else expected["examples"])[key]
            if key not in already:
                check(ingest(db, d), ("snapshot ingestion", key))
            sql_rows(db, key, fields)
        sqlite_check(db)
    meta = {"tel": VERSION, "sha256": filehash(snapshot), "history": hist, "count": len(docs)}
    (folder / "snapshot.json").write_text(text(meta))
    print("Captured", len(docs), "releases,", snapshot.stat().st_size, "bytes, database version 4")


def exercise(d, fields, fresh, prior):
    key = d["release"]
    lines = encode(d)
    check(sha(lines.encode()) == fields["lines"], ("encoded TEL Lines", key))
    check(checksum(decode(lines)) == fields["json"], ("decoded TEL Lines", key))
    if prior is not None:
        sql_rows(prior, key, fields)
        check(checksum(export(prior, key)) == fields["json"], ("existing database export", key))
        check(ingest(prior, d) is False, ("duplicate release accepted", key))
    check(ingest(fresh, d), "fresh ingestion")
    sql_rows(fresh, key, fields)
    check(checksum(export(fresh, key)) == fields["json"], ("fresh export", key))
    if d["tel"] != VERSION:
        name = "migration." + key
        upgraded = validate(upgrade(d, name))
        check(
            upgraded["tel"] == VERSION
            and upgraded["release"] == name
            and upgraded["dataset"] == d["dataset"],
            "upgrade",
        )
        for c in collections_for(d["tel"]):
            check(canonical(upgraded[c]) == canonical(d[c]), ("changed old collection", key, c))
        for c in collections_for(VERSION).keys() - collections_for(LAST).keys():
            check(upgraded[c] == [], ("upgrade invented new claims", key, c))
        check(checksum(d) == fields["json"], ("input mutated", key))
    return True


def verify(docs, expected, folder, deep):
    from contextlib import ExitStack

    fields = expected["examples"].copy()
    prior = None
    extra = []
    with ExitStack() as context:
        if folder:
            info = loads((folder / "snapshot.json").read_text())
            path = folder / DB
            check(
                info["tel"] == LAST and path.stat().st_size <= LIMIT and filehash(path) == info["sha256"],
                "old database SHA",
            )
            if info["history"]:
                h, all_real = historic(expected=info["history"])
                fields.update(h)
                docs = docs + [all_real[i - 1] for i in REAL]
                extra = [d for i, d in enumerate(all_real, 1) if i not in REAL]
                print(
                    "Verified all 20 original source digests, TEL Lines reconstructions, order and reference graphs"
                )
            check(len(docs) == info["count"], "snapshot count")
            temp = Path(context.enter_context(tempfile.TemporaryDirectory(dir=folder))) / "copy.sqlite"
            shutil.copyfile(path, temp)
            prior = context.enter_context(connect(temp))
            check(
                {x for (x,) in prior.execute("SELECT id FROM releases")} == {d["release"] for d in docs},
                "database membership",
            )
            sqlite_check(prior)
        fresh = context.enter_context(connect(":memory:"))
        for d in docs:
            exercise(d, fields[d["release"]], fresh, prior)
        if deep:
            check(extra, "--deep requires a history snapshot")
            for d in extra:
                exercise(d, fields[d["release"]], fresh, None)
        if prior is not None:
            # Append a new ID to a disposable old file and verify it survives reopening.
            d = next(r for r in docs if r["release"] == "test.015.legacy")
            marker = deepcopy(d) if VERSION == LAST else upgrade(d, "test.migration.append")
            marker["release"] = "test.migration.append"
            check(ingest(prior, marker), "append test")
            with connect(temp) as reopen:
                check(checksum(export(reopen, marker["release"])) == checksum(marker), "after reopen")
                reject = deepcopy(marker)
                reject["taxa"].reverse()
                check(reject != marker, "negative mutation")
                validate(reject)
                try:
                    ingest(reopen, reject)
                except ValueError as e:
                    check("immutable release" in str(e), "wrong rejection")
                else:
                    raise ValueError("replaced an existing release")
                for d in docs:
                    sql_rows(reopen, d["release"], fields[d["release"]])
                sqlite_check(reopen)
        sqlite_check(fresh)
    if folder:
        check(filehash(path) == info["sha256"], "modified snapshot")
    print(
        "TEL",
        VERSION,
        "layouts",
        len(VERS),
        "round trips",
        len(docs) + (len(extra) if deep else 0),
        "old SQLite",
        len(docs) if prior is not None else 0,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--capture", type=Path)
    mode.add_argument("--snapshot", type=Path)
    mode.add_argument("--emit", action="store_true")
    parser.add_argument("--legacy", type=Path)
    parser.add_argument("--seed", type=Path)
    parser.add_argument("--deep", action="store_true")
    args = parser.parse_args()
    check(not (args.seed or args.legacy) or args.capture, "seed/legacy only when capturing")
    docs = examples()
    actual = {"schema": contracts(), "examples": {d["release"]: fingerprint(d) for d in docs}}
    if args.emit:
        check(VERSION == LAST, "old baseline only")
        print(text(actual), end="")
        return
    expected = loads((BASE / "expected.json").read_text())
    for section in ("schema", "examples"):
        check(actual[section].keys() == expected[section].keys(), (section, "membership"))
        for key, row in expected[section].items():
            check(text(actual[section][key]) == text(row), ("historical change", section, key))
    if args.capture:
        capture(args.capture, docs, expected, args.legacy, args.seed)
    else:
        verify(docs, expected, args.snapshot, args.deep)


if __name__ == "__main__":
    main()
