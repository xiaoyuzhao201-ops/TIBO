"""Reviewed sample and rate comparisons, with exact text weights and explicit missing cells."""

import csv
from hashlib import sha256
from io import StringIO
from pathlib import Path

# G110 used independently regenerated result tables without a separate manifest.
DIGESTS = {
    "joint": "ad16a7474c631b993386042e323a0a9b857b9faeab73f4b0d807c561492da0e8",
    "results": "7f497095a91cf5ed7f26881596c60958c86e0d2873d6d4ae51910581d230118e",
}


def export():
    from tools.export_research import Tables, check

    reader = Tables()
    data = {"sources": reader.sources}
    for study, entries in [
        (95, {"references": 17, "materials": 7, "ledger": 2832, "patterns": 148, "details": 48}),
        (98, {"paths": 53, "quartets": 1241, "thresholds": 226}),
        (101, {"references": 68, "ledger": 353, "calls": 2824, "pairs": 131, "grades": 24}),
        (104, {"reports": 10, "samples": 6}),
        (107, {"summary": 27, "windows": 1733, "joint": 9}),
        (110, {"results": 24, "joint": 46}),
    ]:
        block = data[str(study)] = {}
        for name, n in entries.items():
            fn = name + (".tsv.gz" if name == "windows" else ".tsv")
            if study == 110:
                path = Path("study/g110/results") / fn
                body = path.read_bytes()
                check(sha256(body).hexdigest() == DIGESTS[name], fn)
                reader.sources[str(path)] = DIGESTS[name]
                vals = list(csv.DictReader(StringIO(body.decode()), delimiter="\t"))
            else:
                folder = "evidence" if name == "materials" else "results"
                cols = (
                    "version k3 arm source row" if study == 101 and name == "references" else None
                )
                vals = list(reader.read(study, fn, folder=folder, cols=cols))
            check(len(vals) == n, (study, name))
            block[name] = vals
    for r in data["110"]["results"]:
        eq = [v for v in data["110"]["joint"] if v["case"] == r["case"] and v["fail"] == r["fail"]]
        check(int(r["count"]) == sum(int(v["count"]) for v in eq), "G110 joint")
    for r in data["107"]["summary"]:
        eq = [
            v
            for v in data["107"]["windows"]
            if all(v[k] == r[k] for k in ("policy", "case", "root"))
        ]
        check(len(eq) == int(r["windows"]), "G107 cells")
    return data
