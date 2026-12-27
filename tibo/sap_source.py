"""G30 source audit. No classification or direction is read from scientific names."""

import gzip
import json
import re
from collections import Counter, defaultdict
from hashlib import sha256

from . import ROOT
from .quartet_rows import encode, integers, leaves, parse_published, prune
from .systematics import check_file, dump, ensure, rows, tsv

SURVEY = ROOT / "study/holdout_survey"
G27 = ROOT / "study/g27/g25"
HOME = ROOT / "study/g30"
INPUTS = HOME / "inputs"
VERSION = "g20261227.30"
SEQ_SHA = "972b0fa4c4bd1ee3206167565ec697a3e765971a53014bd4208e2b249eaa7eb5"
SOURCE = {
    "raw": "2_Sapindaceae_gene_trees.nwk",
    "astral": "3_Sapindaceae_astral_species_tree.nwk",
    "raxml": "4_Sapindaceae_RAxML_species_tree.nwk",
}
PREVIOUS = {"kew": "loci", "z24": "z24-loci"}
POLICIES = ("same_unit", "literal_runs")


def digest(b):
    return sha256(b).hexdigest()


def values(s):
    return frozenset(map(int, s.split(","))) if s else frozenset()


def join(v):
    return ",".join(map(str, sorted(v)))


def raw_source(source, manifest):
    from study.holdout_survey.survey import appendix

    meta = {r["file"]: r for r in rows(SURVEY / "files.tsv")}
    registry = []
    hashes = {}
    for name, record in meta.items():
        if name not in (*SOURCE.values(), "sapPMC1.xlsx") and not name.startswith("PRJEB"):
            continue
        path = source / name
        b = path.read_bytes()
        if name.startswith("PRJEB"):
            project = name.split(".")[0]
            for r in rows(path):
                ensure(r["study_accession"] == project, "unexpected experiment project")
                registry.append(r)
            b = ("\n".join(sorted(b.decode().splitlines())) + "\n").encode()
        h = digest(b)
        ensure(record["sha256"] == h and int(record["bytes"]) == len(b), f"unexpected version {name}")
        hashes[name] = h
    ensure(len(hashes) == 16 and len(registry) == 9146, "source count")
    app = list(appendix(source / "sapPMC1.xlsx"))
    by_author = defaultdict(list)
    erx_count = Counter()
    for label, erx, n in app:
        by_author[label].append((erx, n))
        erx_count[erx] += 1
    experiments = defaultdict(list)
    for q in registry:
        experiments[q["experiment_accession"]].append(q)
    with gzip.open(ROOT / "site/data/catalog.json.gz", "rt", encoding="utf-8") as f:
        kew = {int(r[1][4:]): r for r in json.load(f)["rows"] if r[3] == "kew4"}
    ensure(len(kew) == 20475 and check_file(manifest) == SEQ_SHA, "unexpected Kew file")
    single = defaultdict(list)
    for t, r in kew.items():
        if re.fullmatch(r"[DES]RR[0-9]+", r[10]):
            single[r[10]].append(t)
    whole = defaultdict(list)
    n = 0
    for n, r in enumerate(rows(manifest), 1):
        text = r["Sequence_ID"]
        for run in set(re.findall(r"[DES]RR[0-9]+", text)):
            whole[run].append((n + 1, text))
    ensure(n == 20485, "incomplete original Kew manifest")
    archive = {}
    labels = set()
    for source_id, name in SOURCE.items():
        data = []
        for line in (source / name).read_text(encoding="utf-8-sig").splitlines():
            if not line.strip():
                continue
            tree, tags, supports = parse_published(line)
            data.append((tree, tags, supports))
            labels.update(tags)
        archive[source_id] = data
    ensure(
        len(labels) == 137 and [len(archive[n]) for n in SOURCE] == [343, 1, 1],
        "unexpected author revision",
    )
    mapped = {}
    log = []
    for tag in sorted(labels):
        # IDs refer only to public tree labels. No material is inferred
        # through a cross-study name join.
        status = "no_unique_s1_experiment"
        candidate = None
        if len(by_author.get(tag, ())) == 1:
            erx, reference = by_author[tag][0]
            if erx_count[erx] == len(experiments[erx]) == 1:
                run = experiments[erx][0]["run_accession"]
                status = "no_unique_kew_single_run"
                if len(single[run]) == 1:
                    tip = single[run][0]
                    occ = whole[run]
                    status = "multiple_original_kew_entries"
                    if len(occ) == 1 and occ[0][1] == run:
                        status = "matched"
                        mapped[tag] = tip
                        candidate = {
                            "kew": tip,
                            "record": kew[tip][0],
                            "s1_row": reference,
                            "kew_row": occ[0][0],
                            "correspondence": digest((erx + "|" + run).encode()),
                        }
            else:
                status = "no_unique_ena_run"
        supplied = candidate or {
            "kew": "",
            "record": "",
            "s1_row": "",
            "kew_row": "",
            "correspondence": "",
        }
        log.append(dict(label=tag, status=status, **supplied))
    ensure(len(set(mapped.values())) == len(mapped), "two author tips assigned to one Kew record")
    ensure(len(mapped) == 114, "run intersection changed")
    details = {
        "source_files": hashes,
        "kew_sequence_manifest": SEQ_SHA,
        "ena_rows": len(registry),
        "assigned": len(mapped),
        "excluded": len(labels) - len(mapped),
        "reasons": dict(Counter(r["status"] for r in log)),
    }
    return archive, mapped, log, details


def record(source, num, locus, tree):
    encoded = encode(tree)
    ensure(encode(integers(encoded.encode())) == encoded, "terminal encoding")
    return {"source": source, "row": num, "locus": locus, "tips": len(leaves(tree)), "tree": encoded}


def projections(archive, mapped, stats):
    primary = [*rows(SURVEY / "presence.tsv.gz")]
    want = {(r["source"], int(r["index"])): values(r["kew_tips"]) for r in primary}
    panel = []
    meta = {}
    for source_id, items in archive.items():
        counted = Counter()
        roots = Counter()
        tip_counts = []
        for i, (tree, tags, supports) in enumerate(items, 1):
            counted.update(supports)
            roots[tree[1]] += 1
            tip_counts.append(len(tags))
            if source_id == "raw":
                ensure(
                    all(q is not None and int(q) == q and 0 <= q <= 100 for q in supports),
                    "not a percentage",
                )
            raw = prune(tree, mapped)
            tips = leaves(raw)
            surveyed = (
                want["sap_gene", i]
                if source_id == "raw"
                else want["sap_summary", 1 if source_id == "astral" else 2]
            )
            ensure(
                tips == surveyed == {mapped[k] for k in tags if k in mapped},
                "terminal list disagreement",
            )
            panel.append(record(source_id, i, "", raw))
            if source_id == "raw":
                less = prune(tree, mapped, 10)
                ensure(leaves(less) == tips, "contraction lost terminals")
                panel.append(record("lt10", i, "", less))
        valid = [q for q in counted if q is not None]
        meta[source_id] = {
            "lines": len(items),
            "terminal_range": [min(tip_counts), max(tip_counts)],
            "internal_edges": sum(counted.values()),
            "missing_support": counted[None],
            "min_support": str(min(valid)),
            "max_support": str(max(valid)),
            "equal_10": counted[10] if source_id == "raw" else None,
            "below_10": sum(counted[x] for x in valid if x < 10) if source_id == "raw" else None,
            "root_missing": roots[None],
            "root_below_10": sum(n for x, n in roots.items() if x is not None and x < 10)
            if source_id == "raw"
            else None,
        }
    stats["archive"] = meta
    return panel


def prior_mapping(eligible):
    lookups = {p: {} for p in POLICIES}
    for r in rows(G27 / "inputs/matching.tsv.gz"):
        if r["peer"] == "nuclear" and r["policy"] in lookups and int(r["left"]) in eligible:
            lookup = lookups[r["policy"]]
            left = int(r["left"])
            right = int(r["right"])
            ensure(left not in lookup and right not in lookup.values(), "reused sample")
            lookup[left] = right
    km = lookups[POLICIES[0]]
    ensure(
        km == lookups[POLICIES[1]] and eligible - km.keys() == {11001, 11002}, "wrong earlier pairing"
    )
    return km


def prior_panel(directory, eligible):
    km = prior_mapping(eligible)
    manifests = {
        r["panel"]: r
        for r in (
            json.loads(line)
            for line in (ROOT / "study/topologies/sources.jsonl").read_text().splitlines()
        )
    }
    panel = []
    seen = {}
    for key, s in PREVIOUS.items():
        lookup = {str(i if key == "kew" else km[i]).encode(): i for i in km}
        path = directory / s / "topologies.tsv.gz"
        data = gzip.decompress(path.read_bytes())
        ensure(digest(data) == manifests[s]["numeric_sha256"], "different source panel " + s)
        lines = data.splitlines()
        ensure(lines[0] == b"locus\ttree" and len(lines) == 354, "row coverage")
        for i, line in enumerate(lines[1:], 1):
            number, raw = line.split(b"\t")
            locus = int(number)
            ensure(seen.setdefault(i, locus) == locus, "different numbering")
            panel.append(record(key, i, locus, integers(raw, lookup)))
    ensure(len(set(seen.values())) == 353, "duplicate locus labels")
    return panel


def collect(source, manifest, directory):
    archive, mapped, log, details = raw_source(source, manifest)
    panel = projections(archive, mapped, details)
    control = prior_panel(directory, set(mapped.values()))
    details.update(version=VERSION, matched=len(prior_mapping(set(mapped.values()))))
    return {"bindings.tsv": tsv(log), "trees": panel + control, "summary.json": dump(details)}
