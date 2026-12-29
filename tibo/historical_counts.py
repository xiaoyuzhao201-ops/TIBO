"""G59. Same-label comparison at original loci, retaining absent arms and absent files."""

import argparse
from collections import Counter
from hashlib import sha256
from pathlib import Path

from .benchmark import deliver
from .early_decisions import source
from .early_kew import GENES, LABEL, originals
from .historical_sources import (
    EARLY,
    EXTRA,
    HOME,
    STUDY,
    TARGET,
    VERSION,
    C,
    E,
    M,
    R,
    inventory,
    registrations,
    status,
)
from .kew3 import release_rows
from .quartet_rows import encode, integers, leaves, parse_published, prune
from .seagrass_reference_byqm import DIR as G58
from .seagrass_reference_byqm import cell as prior
from .seagrass_reference_byqm import cuts, direction, regions
from .systematics import dump, ensure, rows

COUNTS = HOME / "counts"
K3 = STUDY / "kew3/numeric"
KEYS = ("x1", "x2", "x3", "s3")


def projection(raw, spec, identity):
    """Select by occurrence number only after checking every full source suffix."""
    text = raw.decode("utf-8-sig").strip()
    labels = LABEL.findall(text)
    ensure(len(labels) == text.count(",") + 1, "lost historical tips")
    occurrences, index = inventory(labels, spec)
    used = {}
    states = {}
    for code, u in spec.items():
        result = status(occurrences[code], len(index[code]))
        fingerprint = ""
        changed = ""
        if result == "unique":
            ((i, label),) = index[code]
            fingerprint = sha256(label.encode()).hexdigest()
            changed = int(fingerprint != identity[code][1])
            used[str(i)] = u
        states[code] = dict(
            status=result, occupancy=occurrences[code], different=changed, leaf_sha256=fingerprint
        )
    ensure(len(set(used.values())) == len(used), "duplicate projected role")
    numbers = iter(map(str, range(1, len(labels) + 1)))
    numeric = LABEL.sub(lambda match: next(numbers), text)
    original, leafset, _ = parse_published(numeric)
    ensure(len(leafset) == len(labels), "tip count")
    tree = prune(original, used)
    ensure(leaves(tree) == set(used.values()), "missing projected leaf")
    return tree, states, len(labels)


def call(tree, first, r, c=C):
    present = leaves(tree)
    if not {first, r, c, TARGET[E]} <= present:
        return "-"
    return direction(cuts(tree), first, r, TARGET[E], c)


def load_file(v, gene, trees, files, early):
    if gene == "species":
        return trees[v].read_bytes()
    record = files.get((v, gene))
    if record is None:
        return None
    raw = (early / (v + "-" + gene + ".tree")).read_bytes()
    ensure(
        len(raw) == int(record["bytes"]) and sha256(raw).hexdigest() == record["sha256"],
        "different archived gene tree",
    )
    return raw


def previous(row, raw, right, sister):
    mapping = {str(k).encode(): k for k in (*right, *sister, 6174, 6175, 8086)}
    result = prior(integers(raw, mapping), right, sister)
    old = tuple(int(v) for k, v in row.items() if k not in ("position", "locus"))
    ensure(tuple(result.values()) == old, "G58 BYQM count disagreement")


def calculate(records, early):
    used, positions, trees, tables = registrations(records)
    archive = originals()
    right, sister = regions()
    ledger = []
    observations = []
    locations = []
    old = rows(source(G58, "ledger.tsv.gz"))
    numbering = {str(positions["3.0"][s][0]).encode(): k for s, k in used["3.0"].items()}
    for (ordinal, gene, raw), control in zip(release_rows(K3), old, strict=True):
        i = ordinal - 1
        ensure(
            gene == (["species", *GENES][ordinal]) == control["locus"]
            and i == int(control["position"]),
            "gene order",
        )
        base = dict(position=i, locus=gene)
        previous(control, raw, right, sister)
        current = {}
        for v in EARLY:
            text = load_file(v, gene, trees, archive, early)
            if text is None:
                locations.append(
                    dict(release=v, **base, file=0, tips="", sha256="", projected="", tree="")
                )
                continue
            tree, states, n = projection(text, used[v], positions[v])
            current[v] = tree
            locations.append(
                dict(
                    release=v,
                    **base,
                    file=1,
                    tips=n,
                    sha256=sha256(text).hexdigest(),
                    projected=len(leaves(tree)),
                    tree=encode(tree),
                )
            )
            for s, d in states.items():
                observations.append(dict(release=v, **base, identifier=s, tip=used[v][s], **d))
        tree = integers(raw, numbering)
        current["3.0"] = tree
        locations.append(
            dict(
                release="3.0",
                **base,
                file=1,
                tips=raw.count(b",") + 1,
                sha256=sha256(raw).hexdigest(),
                projected=len(leaves(tree)),
                tree=encode(tree),
            )
        )
        for s, u in used["3.0"].items():
            n = int(u in leaves(tree))
            observations.append(
                dict(
                    release="3.0",
                    **base,
                    identifier=s,
                    tip=u,
                    status="unique" if n else "absent",
                    occupancy=n,
                    different="",
                    leaf_sha256="",
                )
            )
        for r in R:
            row = dict(**base, r=r, c=C)
            for col, v, first in zip(
                KEYS, (*EARLY, "3.0", "3.0"), (EXTRA, EXTRA, EXTRA, M), strict=True
            ):
                row[col] = call(current[v], TARGET[first], r) if v in current else "."
            ensure(row["x1"] in ("-", "."), "new 1.1 right arm")
            ledger.append(row)
        if ordinal % 50 == 0:
            print(ordinal, gene, flush=True)
    ensure(len(ledger) == 1416 and len(locations) == 1062, "historical coverage")
    totals = Counter((r["release"], r["identifier"], r["status"]) for r in observations)
    ensure(
        all(k[-1] in ("unique", "absent") for k in totals),
        "unexpected ambiguous historical material",
    )
    tables.update(ledger=ledger, occurrences=observations, locations=locations)
    return tables | {
        "summary.json": dump(
            dict(
                version=VERSION,
                rows={k: len(t) for k, t in tables.items()},
                changed_labels=sum(int(r["different"] or 0) for r in observations),
                metadata="Board of Trustees of the Royal Botanic Gardens, Kew. CC BY 4.0. Released register and tree projections only.",
            )
        )
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--early", type=Path, required=True)
    p.add_argument("--records", type=Path, required=True)
    p.add_argument("--out", type=Path)
    a = p.parse_args()
    print(deliver(a.out or COUNTS, calculate(a.records, a.early), not a.out))
