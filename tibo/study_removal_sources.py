"""G46. Rebuild study-specific block requests, without conflating reused samples."""

import gzip
import json
import re
from collections import Counter, defaultdict
from itertools import combinations, product

from study.g40.constraints.audit import requests
from study.g40.constraints.history import LAYERS, check, read, verified
from study.g40.constraints.provenance import STUDIES
from study.g41.constraints.audit import PANELS

from .conflict_choices_sources import ORIGINAL, panels

SOURCES = (*ORIGINAL, *PANELS[1:])
WEIGHTS = (1, 2, 4)
MATERIAL = {
    p: STUDIES[next(q for q in ORIGINAL if q.split("-")[0] == p.split("-")[0])]
    for p in SOURCES
}


def identifiers(text):
    return frozenset(x for x in re.split(r"[,;\s]+", text) if x)


def list_text(codes):
    return ",".join(sorted(codes))


def grade(row, n):
    """Require the same strong alternative in the full and both half profiles."""
    size, even, odd = (int(row[k]) for k in ("n", "n0", "n1"))
    v, a, b = (row[k] for k in ("vote", "half0", "half1"))
    check(
        size == even + odd and 0 <= even <= (n + 1) // 2 and 0 <= odd <= n // 2,
        "marker coverage",
    )
    for count, value in ((size, v), (even, a), (odd, b)):
        check(
            value
            in (
                {"missing"}
                if count == 0
                else {"single"}
                if count == 1
                else {"mixed", "A", "B", "C"}
            ),
            "profile classification",
        )
    return v in ("B", "C") and v == a == b


class Archive:
    def __init__(self, u, models):
        self.u = u
        self.study = study = u.study
        self.inc = {r["record"]: r for r in read(study / "voucher2/incidence.tsv.gz")}
        self.catalog = {}
        data = json.loads(
            gzip.decompress((study.parent / "site/data/catalog.json.gz").read_bytes())
        )
        for r in data["rows"]:
            raw = r[0]
            ref = self.inc[raw]
            check(
                (r[1], r[3]) == (ref["sample"], ref["study"])
                and raw not in self.catalog,
                "catalog sample",
            )
            self.catalog[raw] = identifiers(r[10] or "")
        check(
            self.catalog.keys() == self.inc.keys() == u.unit.keys(),
            "missing original record",
        )
        self.by_block = {x: b for b, units in u.blocks.items() for x in units}
        self.layers = {layer: set(models[layer].frame.variables()) for layer in LAYERS}
        self.votes = {p: defaultdict(list) for p in SOURCES}
        self.used = set()
        self.coverage = []
        self.joint = []
        self.available = set()
        self.key = {}
        for folder in ("g40", "g41"):
            self.read_profiles(folder)
        self.keys = sorted(set().union(*(d.keys() for d in self.votes.values())))
        check(
            self.available == set().union(*self.layers.values()),
            "missing profile block",
        )

    def read_profiles(self, folder):
        base = self.study / folder
        verified(base / "scores", "profiles.tsv.gz")
        verified(base / "counts", "ledger.tsv.gz")
        refs = {
            (r["panel"], r["node"], r["question"]): (int(r["units"]), int(r["loci"]))
            for r in read(base / "counts/ledger.tsv.gz")
        }
        positions = Counter()
        totals = Counter()
        active = Counter()
        for index, row in enumerate(read(base / "scores/profiles.tsv.gz")):
            p, k, q, x, raw = (
                row[h] for h in ("panel", "node", "question", "unit", "record")
            )
            material = self.inc[raw]
            check(
                q in ("I", "O")
                and self.u.unit[raw] == x
                and material["tip"] == row["tip"]
                and material["study"] == MATERIAL[p],
                "unmatched study profile",
            )
            b = self.by_block[x]
            self.available.add((k, b))
            j = positions[p, k, q]
            positions[p, k, q] += 1
            totals[p] += 1
            width, n = refs[p, k, q]
            check(j < width, "unexpected column")
            if k in ("i10-n00124", "i10-n00092"):
                self.key[p, k, q, j] = (index, b, row)
            if grade(row, n):
                active[p] += 1
                request = (k, b, "in" if q == "I" else "out")
                cols = self.votes[p][request]
                check(not any(r == raw for _, r in cols), "duplicate vote")
                cols.append((index, raw))
                self.used.add(raw)
        check(
            all(positions[key] == width for key, (width, _) in refs.items()),
            "missing profile",
        )
        for p in sorted(totals):
            self.coverage.append(
                (folder, p, MATERIAL[p], totals[p], active[p], len(self.votes[p]))
            )

    def materials(self):
        for raw in sorted(self.used):
            r = self.inc[raw]
            unit = self.u.unit[raw]
            yield (
                raw,
                r["study"],
                r["sample"],
                r["tip"],
                unit,
                self.by_block[unit],
                r["literal"],
                r["expanded"],
                list_text(self.catalog[raw]),
            )

    def origin(self, key):
        return {
            p: [r for _, r in self.votes[p].get(key, ())]
            for p in SOURCES
            if key in self.votes[p]
        }

    def code(self, panel, key):
        return sum(w for w, p in zip(WEIGHTS, panels(panel)) if key in self.votes[p])

    def matrix(self):
        for key in self.keys:
            yield (
                *key,
                *(int(key[:2] in self.layers[layer]) for layer in LAYERS),
                *(self.code(panel, key) for panel in PANELS),
                *(
                    ",".join(str(i) for i, _ in self.votes[p].get(key, ()))
                    for p in SOURCES
                ),
            )

    def common(self, a, b):
        x, y = self.inc[a], self.inc[b]
        return (
            int(a == b),
            int(self.u.unit[a] == self.u.unit[b]),
            list_text(identifiers(x["literal"]) & identifiers(y["literal"])),
            list_text(identifiers(x["expanded"]) & identifiers(y["expanded"])),
            list_text(self.catalog[a] & self.catalog[b]),
        )

    def treatment(self, panel):
        """Re-aggregate original profile directions and verify every full-on flag."""
        here = panels(panel)
        codes = {}
        for w, p in zip(WEIGHTS, here):
            for key in self.votes[p]:
                codes[key] = codes.get(key, 0) | w
        for key, mask in sorted(codes.items()):
            if mask.bit_count() > 1:
                for p, q in combinations(here, 2):
                    if key not in self.votes[p] or key not in self.votes[q]:
                        continue
                    for (_, x), (_, y) in product(
                        self.votes[p][key], self.votes[q][key]
                    ):
                        self.joint.append((panel, *key, p, q, x, y, *self.common(x, y)))
        return codes

    def selected(self, panel, models):
        codes = self.treatment(panel)
        head = self.study
        path = (
            head / "g40/scores/blocks.tsv.gz"
            if panel == "g40"
            else head / f"g41/scores/{panel}.blocks.tsv.gz"
        )
        shared = {}
        used = set()
        for layer in LAYERS:
            reference = requests(path, layer, models[layer].frame, shared)["split"]
            selected = {r: m for r, m in codes.items() if r[:2] in self.layers[layer]}
            check(
                selected.keys() == reference, ("profile/block mismatch", panel, layer)
            )
            used.update(selected)
            yield layer, selected
        check(used == codes.keys(), "unscoped request")
