"""Recompute G40 from the published score rows and the exact revision-bound inputs.

No tree archive is consulted. The integer digests are cross-checked with the second
algorithm, not a substitute for rerunning both on their external tree archives.
"""

from collections import Counter, defaultdict
from hashlib import sha256
from itertools import product

from .boundary_input import FOCUS, LAYERS, QUESTIONS, SOURCES, VERSION, Design
from .boundary_logic import POLICIES, Framework
from .boundary_results import FIELDS, crosscheck, emit_layer
from .boundary_scores import FLAGS, PROFILE, collect
from .study_followup_decisions import agrees, index
from .study_validation import signature
from .systematics import tsv
from .validate import loads, require


def source_panel(design, files):
    """Tie each grade to the same unit, numeric sample, exposure count and fixed G10 split."""
    meta = loads(files.load("g40.counts.summary").decode())
    require(
        design.summary() == {k: meta[k] for k in design.summary()},
        "changed G40 candidate population",
    )
    old = {(r["panel"], r["question"]): r for r in files.read("g39.counts.ledger")}
    contexts = index(files, "g40.independent.context", "node", "panel")
    ledger = index(files, "g40.counts.ledger", "node", "panel", "question")
    marker = defaultdict(list)
    for r in files.read("g40.counts.markers"):
        loci = marker[r["panel"]]
        agrees(r, position=len(loci))
        loci.append(r["locus"])
    require(
        set(marker) == SOURCES.keys() and all(len(set(v)) == len(v) for v in marker.values()),
        "G40 marker order",
    )
    totals = Counter()
    for node, p in product(design.candidates, SOURCES):
        selected = design.available(node, p)
        sets = []
        for layer in LAYERS:
            c = design.claims[layer].get(node)
            sets.append(c.optional if c and c.kept else frozenset())
        a, b = sets
        w, s = a & selected.keys(), b & selected.keys()
        left, right, other = map(len, design.arms(node, p))
        exterior = len(design.registered[SOURCES[p][0]]) - left - right - other
        agrees(
            contexts.pop((node, p)),
            working=len(a),
            strict=len(b),
            w_registered=len(w),
            s_registered=len(s),
            shared=len(w & s),
            registered=len(selected),
            L=left,
            R=right,
            C=other,
            D=exterior,
            units=",".join(sorted(selected)),
        )
        for q in QUESTIONS:
            row = ledger.pop((node, p, q))
            agrees(row, units=len(selected), loci=len(marker[p]))
            if not selected:
                agrees(row, sha256=sha256().hexdigest())
            if node == FOCUS:
                require(old.pop((p, q)) == row, "G39 focus digest changed")
            totals[p] += len(selected) * len(marker[p])
    require(
        not any((contexts, ledger, old))
        and totals == meta["by_panel"]
        and sum(totals.values()) == meta["cells"],
        "G40 incomplete count index",
    )
    return marker


def grade_rows(files, markers):
    prior = {
        (r["panel"], r["question"], r["unit"], r["subset"]): r
        for r in files.read("g39.results.profiles")
        if r["panel"] in SOURCES and r["question"] in QUESTIONS and r["window"] == "own"
    }
    for row in files.read("g40.scores.profiles"):
        panel, q, u = row["panel"], row["question"], row["unit"]
        n = len(markers[panel])
        require(
            int(row["n0"]) <= (n + 1) // 2 and int(row["n1"]) <= n // 2,
            "G40 half exceeds available loci",
        )
        if row["node"] == FOCUS:
            for subset, count, vote in (
                ("all", "n", "vote"),
                ("even", "n0", "half0"),
                ("odd", "n1", "half1"),
            ):
                agrees(
                    prior.pop((panel, q, u, subset)),
                    n=row[count],
                    vote=row[vote],
                    record=row["record"],
                    tip=row["tip"],
                )
        yield tuple(int(row[k]) if k in ("tip", "n", "n0", "n1") else row[k] for k in PROFILE)
    require(not prior, "incomplete G39 audit")


def demands(files, design):
    markers = source_panel(design, files)
    for a, b in (("counts", "ledger"), ("scores", "profiles")):
        require(
            files.scans[f"g40.{a}.{b}"] == files.scans["g40.independent." + b],
            "G40 primary and independent " + b,
        )
    rebuilt = collect(design, grade_rows(files, markers))
    for k, payload in (
        ("profiles", rebuilt["profiles.tsv.gz"]),
        ("blocks", tsv(rebuilt["blocks"])),
    ):
        require(
            files.scans["g40.scores." + k] == sha256(payload.encode()).hexdigest(),
            "G40 recomputed " + k,
        )
    require(
        loads(rebuilt["summary.json"]) == loads(files.load("g40.scores.summary").decode()),
        "G40 profile totals",
    )
    by_layer = {layer: {} for layer in LAYERS}
    for r in rebuilt["blocks"]:
        by_layer[r["layer"]][r["node"], r["block"]] = tuple(r[f] for f in FLAGS)
    for r in files.read("g40.independent.blocks"):
        agrees(r, **dict(zip(FLAGS, by_layer[r["layer"]][r["node"], r["block"]], strict=True)))
    (item,) = files.read("g40.constraints.inputs")
    agrees(item, source="blocks.tsv.gz", sha256=files.scans["g40.scores.blocks"])
    return by_layer


class Groups:
    """Capture both endpoints of each marginal without turning either into a tree decision."""

    def __init__(self, design, doc, evidence="ev16.g40"):
        self.design = design
        self.evidence = evidence
        self.archive = doc["memberSets"]
        self.known = {item["id"]: item for item in self.archive}

    def __getattr__(self, name):
        return getattr(self.design, name)

    def group(self, units):
        material = sorted(r for u in units for r in self.records[u])
        digest = signature(material)
        key = "tbg" + digest[:20]
        if key in self.known:
            require(self.known[key]["records"] == material, "inconsistent complete group identity")
        else:
            record = dict(
                id=key,
                evidence=[self.evidence],
                space="records",
                signature=digest,
                records=material,
            )
            self.archive.append(record)
            self.known[key] = record
        return key


def formatted(columns):
    return ("\t".join(map(str, columns)) + "\n").encode("ascii")


class Journal:
    """Stream independently regenerated rows to checksums instead of retaining multiple tree copies."""

    def __init__(self):
        self.sizes = Counter()
        self.data = {name: sha256(formatted(cols.split())) for name, cols in FIELDS.items()}

    def append(self, name, *fields):
        self.data[name].update(formatted(fields))
        self.sizes[name] += 1

    def verify(self, doc, files):
        tables = {r["id"].removeprefix("file."): r for r in doc["evidenceFiles"]}
        independent = index(files, "g40.constraints.manifest", "file")
        for role in ("inputs", "base", "meeting", "conflicts", "summary"):
            info = tables["g40.constraints." + role]
            agrees(
                independent.pop(info["file"].split("/")[-1]),
                sha256=info["digest"],
                rows=info["rowCount"],
            )
        comparison = {}
        for key, digest in self.data.items():
            actual = digest.hexdigest()
            target = tables["g40.results." + key]
            require(
                actual == target["digest"] and self.sizes[key] == target["rowCount"],
                "G40 reconstruction failed " + key,
            )
            if key in ("summary", "conflicts"):
                require(
                    actual == tables["g40.constraints." + key]["digest"], "G40 independent " + key
                )
            elif key in ("variables", "members", "trees", "witness", "cross"):
                agrees(independent.pop(key + ".tsv.gz"), sha256=actual, rows=self.sizes[key])
            else:
                continue
            comparison[target["file"].split("/")[-1]] = dict(sha256=actual, rows=self.sizes[key])
        require(not independent, "unmatched G40 solver digest")
        return comparison


def replay(doc, files):
    design = Design(read=files.read)
    scores = demands(files, design)
    active = Groups(design, doc)
    record = Journal()
    graph = {}
    status = defaultdict(dict)
    baseline = index(files, "g40.constraints.base", "layer")
    for layer in LAYERS:
        frame = Framework(active, layer)
        graph[layer] = frame.totals
        older = {
            r["id"]: tuple(r[x] for x in ("parent", "sample", "source", "target"))
            for r in files.read("g37.results.whole_" + layer)
        }
        counts = Counter()
        for node, c in sorted(design.claims[layer].items()):
            record.append("targets", layer, node, c.target, c.status, int(c.kept))
            counts[("kept_" if c.kept else "removed_") + c.status] += 1
        r = baseline.pop(layer)
        agrees(
            r,
            **{k: counts[k] for k in r if k.startswith(("kept_", "removed_"))},
            choices=len(frame.id),
            optional_units=sum(len(c.optional) for c in frame.nodes.values()),
        )
        for policy, result in frame.analyses(scores[layer]):
            groups = emit_layer(frame, policy, result, record, older)
            if groups is not None:
                status[policy][layer] = groups
        del frame
    cross = {p: crosscheck(active, p, status[p], record) for p in POLICIES}
    independent = record.verify(doc, files)
    observed = loads(files.load("g40.results.metadata").decode())
    require(
        observed
        == dict(
            version=VERSION,
            graph=graph,
            cross=cross,
            rows=dict(record.sizes),
            independent=independent,
        ),
        "G40 graph, cross-layer results or independent manifest changed",
    )
