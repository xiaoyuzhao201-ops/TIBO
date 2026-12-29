"""G59. Audit the original registration and complete identifiers before any topology calls."""

import csv
import gzip
import json
import re
from collections import Counter, defaultdict
from hashlib import sha256

from .boundary_input import G28, STUDY
from .early_decisions import source
from .early_kew import LABEL, RUN, registered
from .kew3 import META, SAMPLES, bridge
from .seagrass_reference import CATALOG
from .seagrass_reference import RESULTS as G58
from .seagrass_reference_byqm import regions
from .systematics import check_file, ensure, rows

HOME = STUDY / "g59"
VERSION = "g20261227.59"
VERSIONS = ("0.1", "1.0", "1.1", "2.0", "2.1", "3.0", "4.0")
EARLY = ("1.1", "2.1")
R = (48, 50, 51, 52)
C = 41
EXTRA = "ERR4180185"
M = "SRR18139173"
P = "SRR18139167"
ALT = "ERR2109151"
Z = "ERR4180097"
E = "BYQM"
TARGET = {EXTRA: 101, M: 102, E: 103, ALT: 104, Z: 105, P: 106}
CODE = re.compile(r"(?<![0-9A-Za-z])BYQM(?![0-9A-Za-z])")
DOMAINS = STUDY / "g27/g23/inputs"


def tsv_records(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t", quoting=csv.QUOTE_NONE))


def manifests(directory):
    references = {r["path"]: r for r in rows(SAMPLES / "sources.tsv") if r["set"] == "archive"}
    used = []

    def item(name):
        path = directory / name
        entry = references[name]
        ensure(check_file(path) == entry["sha256"], "different archived file " + name)
        used.append(dict(path=name, sha256=entry["sha256"], url=entry["url"]))
        return path

    materials = {}
    removed = {}
    trees = {}
    for v in VERSIONS:
        base = "k" + v
        manifest = tsv_records(item(base + "-sequence_manifest.txt"))
        materials[v] = [
            (
                r.get("Sequence_ID", r.get("Accession")).strip(),
                r["Repository_name"].strip(),
                r["Sequence_type"].strip(),
                r["Species_name"].strip(),
            )
            for r in manifest
        ]
        if v == "0.1":
            continue
        removed[v] = tsv_records(item(base + "-deleted_sequences.txt"))
        trees[v] = item(base + ".tree")
        item(base + "-kew_tree_of_life_release_notes_" + v + ".txt")
    ensure(
        materials["1.0"] == materials["1.1"]
        and check_file(trees["1.0"]) == check_file(trees["1.1"]),
        "early alias",
    )
    ensure(
        [len(materials[v]) for v in VERSIONS] == [310, 3109, 3109, 9833, 9833, 10709, 20485],
        "historical register sizes",
    )
    return materials, removed, trees, used


def membership():
    catalog = {r[0]: r for r in json.loads(gzip.decompress(CATALOG.read_bytes()))["rows"]}
    units = {r["anchor"]: r for r in rows(source(G28, "units.tsv.gz")) if r["anchor"]}
    tree = list(rows(source(DOMAINS, "scaffold.tsv.gz")))
    below = defaultdict(set)
    for r in reversed(tree):
        if r["left"]:
            below[r["node"]].add(int(r["left"]))
        below[r["parent"]] |= below[r["node"]]
    for i, lo, hi in (
        (81, 37, 42),
        (93, 43, 43),
        (94, 44, 67),
        (95, 44, 53),
        (115, 54, 58),
        (124, 59, 67),
    ):
        ensure(below[f"i10-n{i:05d}"] == set(range(lo, hi + 1)), "changed G10 arm")
    anchored = {int(r["left"]): r["id"] for r in tree if r["left"] and 37 <= int(r["left"]) <= 67}
    modern = {
        int(r["left"]): r
        for r in rows(META / "audit.tsv.gz")
        if r["release"] == "4" and r["left"] and int(r["left"]) in anchored
    }
    ensure(len(anchored) == len(modern) == 31, "missing G10 source")
    source_map = {}
    query = []
    tally = Counter((r[3], t) for r in catalog.values() for t in RUN.findall(r[10]))
    for i, rec in sorted(anchored.items()):
        m = modern[i]
        info = units[rec]
        ensure(
            catalog[rec][1] == f"k4-s{i:05d}"
            and catalog[rec][10] == m["identifier"]
            and m["terminal"] == "unique"
            and m["id_multiple"] == m["reused"] == "0",
            "wrong G10 terminal",
        )
        for entry in info["records"].split(","):
            row = catalog[entry]
            run = row[10]
            if RUN.fullmatch(run):
                ensure(
                    tally[row[3], run] == 1 and source_map.setdefault(run, i) == i,
                    "ambiguous current identifier",
                )
            query.append(
                dict(
                    role="anchor" if entry == rec else "same_unit",
                    left=i,
                    unit=info["unit"],
                    record=entry,
                    name=row[4],
                    source=run,
                    code="",
                    k4_row=m["row"] if entry == rec else "",
                )
            )
    for r in rows(source(G58, "materials.tsv.gz")):
        if r["role"] != "e":
            continue
        ensure(r["source"] == catalog[r["record"]][10], "different challenge record")
        query.append(
            dict(
                role="e",
                left="",
                unit=r["unit"],
                record=r["record"],
                name=r["label"],
                source=r["source"],
                code=r["code"],
                k4_row="",
            )
        )
    query.extend(
        dict(
            role="alternate", left="", unit="", record="", name=name, source=run, code="", k4_row=""
        )
        for name, run in (("Maundia triglochinoides", EXTRA), ("Phyllospadix iwatensis", ALT))
    )
    return query


def inventory(tips, requested):
    """Count all occupied run tokens before restricting the proposed matches."""
    occupancy = Counter()
    labels = defaultdict(list)
    for i, tip in enumerate(tips, 1):
        codes = RUN.findall(tip) + CODE.findall(tip)
        occupancy.update(codes)
        if len(codes) == 1 and codes[0] in requested and tip.endswith("_" + codes[0]):
            labels[codes[0]].append((i, tip))
    return occupancy, labels


def status(occupied, n):
    if occupied == 0:
        return "absent"
    if occupied > 1:
        return "duplicate"
    return "unique" if n == 1 else "incomplete"


def registrations(directory):
    materials, removed, trees, files = manifests(directory)
    query = membership()
    asked = {r["code"] or r["source"] for r in query if r["code"] or RUN.fullmatch(r["source"])}
    ensure(TARGET.keys() <= asked, "lost challenge identifiers")
    corrections = {
        r["runs"]
        for r in rows(STUDY / "older_kew/identity/revisions.tsv.gz")
        if r["action"] == "corrected"
    }
    earlier = registered()
    flagged = {
        int(r["left"])
        for r in rows(STUDY / "older_kew/identity/accepted.tsv.gz")
        if r["version"] == "2.1" and r["correction_list"] == "1"
    }
    ensure(len(corrections) == 41 and len(flagged) == 37, "correction list")
    positions = {v: {} for v in VERSIONS}
    report = []
    deletes = []
    aliases = []
    requested_names = {r["name"] for r in query}
    for v, records in materials.items():
        index = defaultdict(list)
        hits = Counter()
        for i, (s, repo, kind, name) in enumerate(records, 1):
            hits.update(RUN.findall(s) + CODE.findall(s))
            if s in asked:
                index[s].append((i, repo, kind, name))
            if name in requested_names and s not in asked:
                aliases.append(dict(release=v, row=i, name=name, identifier=s, reason="name_only"))
        if v != "0.1":
            occ, match = inventory(LABEL.findall(trees[v].read_text(encoding="utf-8-sig")), asked)
            for i, r in enumerate(removed[v], 1):
                s = r["Sequence_ID"].strip()
                if s in asked:
                    deletes.append(
                        dict(
                            ledger=v,
                            row=i,
                            identifier=s,
                            first=r["Release_first_included"],
                            removed=r["Release_deleted"],
                            reason=r["Deletion_reason"],
                        )
                    )
        for s in sorted(asked):
            present = status(hits[s], len(index[s]))
            terminal = status(occ[s], len(match[s])) if v != "0.1" else "not_audited"
            tag = ""
            i = repo = kind = name = ""
            if present == "unique":
                i, repo, kind, name = index[s][0]
                ensure(
                    (repo, kind) == (("oneKP", "Transcript") if s == E else ("INSDC", "Read")),
                    "unexpected source class",
                )
                if terminal == "unique":
                    tag = sha256(match[s][0][1].encode()).hexdigest()
                    positions[v][s] = (i, tag)
            report.append(
                dict(
                    release=v,
                    identifier=s,
                    kind="code" if s == E else "run",
                    row=i,
                    name=name,
                    register=present,
                    terminal=terminal,
                    leaf_sha256=tag,
                    corrected=int(v == "2.1" and s in corrections),
                )
            )
    ensure(
        [(r["ledger"], r["reason"]) for r in deletes if r["identifier"] == ALT]
        == [("3.0", "Overrepresented_genus"), ("4.0", "Other")],
        "changed deletion records",
    )
    scope = []
    used = {}
    for v in EARLY:
        direct = {}
        for r in query:
            s = r["code"] or r["source"]
            eligible = s in positions[v]
            accepted = earlier[v].get(s)
            if r["left"] and eligible:
                i = r["left"]
                ensure(
                    accepted == (i, positions[v][s][1]),
                    "new direct anchor beyond G36 requires separate evaluation",
                )
                direct[s] = i
            scope.append(
                dict(
                    release=v,
                    **r,
                    old_row=positions[v][s][0] if eligible else "",
                    match="code"
                    if s == E and eligible
                    else "run"
                    if eligible
                    else "absent"
                    if RUN.fullmatch(s) or s == E
                    else "no_run",
                    accepted=accepted[0] if accepted else "",
                    corrected=int(v == "2.1" and s in corrections),
                )
            )
        ensure(
            set(direct.values()) == ({C} if v == "1.1" else {C, *R})
            and len(direct) == len(set(direct.values())),
            "different anchor domain",
        )
        other = {s: i for s, i in TARGET.items() if s in positions[v]}
        ensure(
            set(other) == ({E, Z, EXTRA} if v == "1.1" else {E, Z, EXTRA, ALT}),
            "unexpected reference or sample",
        )
        ensure(
            {
                r["source"]
                for r in scope
                if r["release"] == v and r["role"] == "e" and r["match"] == "run"
            }
            == {Z},
            "unexpected challenge sample",
        )
        used[v] = direct | other
        ensure(
            not (set(used[v]) & corrections) and not flagged & set(direct.values()),
            "corrections affect comparison",
        )
    right, sister = regions()
    reverse = {j: i for i, j in bridge().items()}
    k3 = {i: reverse[i] for i in (C, *R)}
    ensure(k3[C] in sister and {k3[i] for i in R} <= right, "old K3 range")
    used["3.0"] = {s: i for s, i in used["2.1"].items() if s != ALT} | {M: TARGET[M], P: TARGET[P]}
    ensure(
        all(
            s in positions["3.0"] and (i >= 100 or positions["3.0"][s][0] == k3[i])
            for s, i in used["3.0"].items()
        ),
        "different Kew3 records",
    )
    return (
        used,
        positions,
        trees,
        dict(files=files, registers=report, scope=scope, deletions=deletes, name_only=aliases),
    )
