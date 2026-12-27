"""G37. Annotate the members of collapsed groups only after all topological decisions are fixed."""

import argparse
import gzip
import json
from collections import Counter, defaultdict
from pathlib import Path

from . import ROOT
from .benchmark import deliver
from .early_counts import Questions, source_tables
from .early_decisions import BASE, HOME, RESULTS, source
from .early_kew import ROSTER, VERSIONS
from .early_profiles import QUESTIONS
from .kew_prior import expand
from .quartet_rows import NUMERIC
from .systematics import dump, ensure, rows, tsv
from .systematics.tree import Index

OUTPUT = HOME / "members"


def run(folder=OUTPUT, verify=True):
    previous = Index(rows(source(BASE, "working.tsv.gz")))
    focused = [r for r in rows(source(RESULTS, "changes.tsv")) if r["working"] == "0"]
    catalog = {
        r[0]: r
        for r in json.loads(gzip.decompress((ROOT / "site/data/catalog.json.gz").read_bytes()))["rows"]
    }
    anchors = {r["id"]: r for r in rows(ROOT / "study/g27/g23/inputs/scaffold.tsv.gz") if r["sample"]}
    q = Questions()
    usable = {v: {int(r["left"]) for r in rows(ROSTER) if r["version"] == v} for v in VERSIONS[:2]}
    usable.update({v: set(q.pairs) for v in VERSIONS[2:]})
    occurrences = defaultdict(Counter)
    for gene, pack in source_tables():
        for v, (buf, meta) in pack.items():
            ids = {int(k) for k in NUMERIC.findall(buf) if k.isdigit()}
            ensure(len(ids) == int(meta["used"]) and ids <= usable[v], "unprojectable tip")
            occurrences[v].update(ids)
    matrix = {r["test"]: r for r in rows(QUESTIONS / "matrix.tsv.gz")}
    cases = list(rows(QUESTIONS / "cases.tsv.gz"))
    answer = []
    roles = []
    for r in focused:
        node, key = r["node"], r["id"]
        scope = [s for s in cases if s["node"] == node]
        pairs = {s["published"]: expand(matrix[s["base"]], set(q.pairs)) for s in scope}
        retained = {int(anchors[k]["left"]) for k in previous.descendants(key)} & set(q.pairs)
        ensure(
            len(retained) == int(r["projected"])
            and all(p["x"] | p["z"] == retained for p in pairs.values()),
            "mismatched rival partition",
        )
        for child in previous.children[key]:
            for record in previous.descendants(child):
                a = anchors[record]
                tip = int(a["left"])
                item = catalog[record]
                ensure(item[1] == a["sample"] and item[3] == "kew4", "changed lookup")
                row = {
                    "node": node,
                    "child": child,
                    "source": previous.records[child]["source"],
                    "record": record,
                    "sample": item[1],
                    "left": tip,
                    "scientific_name": item[4],
                    "ref_family": item[5],
                    "ref_order": item[6],
                    "accession": item[10],
                }
                for v in VERSIONS:
                    row["registered" + v[0]] = int(tip in usable[v])
                    row["visible" + v[0]] = occurrences[v][tip] if tip in usable[v] else ""
                answer.append(row)
                if tip in retained:
                    ensure(q.pairs[tip]["record"] == record, "paired record changed")
                    for published, p in pairs.items():
                        roles.append(
                            {
                                "node": node,
                                "published": published,
                                "record": record,
                                "left": tip,
                                "role": "x" if tip in p["x"] else "z",
                            }
                        )
    summary = {
        r["node"]: {
            "ref_families": dict(Counter(a["ref_family"] for a in answer if a["node"] == r["node"])),
            "by_release": {
                v: sum(a["registered" + v[0]] for a in answer if a["node"] == r["node"])
                for v in VERSIONS
            },
        }
        for r in focused
    }
    return deliver(
        folder,
        {"members.tsv": tsv(answer), "roles.tsv": tsv(roles), "summary.json": dump(summary)},
        verify,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, help="generate in a new folder")
    a = p.parse_args()
    print(run(a.out or OUTPUT, a.out is None))
