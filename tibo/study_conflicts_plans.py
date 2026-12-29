"""Replay G44 from bound G28/G37 archives and G40/G41 calls."""

from collections import Counter, defaultdict
from contextlib import redirect_stdout
from io import StringIO
from pathlib import Path

from study.g40.constraints.audit import baseline, cross, requests
from study.g40.constraints.history import LAYERS, Universe

from .conflict_choices_layer import Case
from .conflict_choices_results import FIELDS, solve
from .conflict_choices_sources import sources
from .sensitivity_results import PANELS
from .study_conflicts import REUSED
from .study_files import resolved
from .study_followup_decisions import agrees
from .validate import require


def inputs(files):
    """The G44 library reads local paths. Check all fixed source roles before calling it."""
    paths = {files.files[k][0] for k in REUSED["g44"]}
    paths.update(
        files.files[k][0]
        for k in files.added
        if k.endswith(".manifest") and "plan.g44" in files.plans[k]
    )
    expected = {
        "study/registry/inputs/records.tsv.gz",
        "study/registry/inputs/clades.tsv.gz",
        "study/g28/results/units.tsv.gz",
        "study/g28/results/sets.tsv.gz",
        "study/g28/results/claims.tsv.gz",
        "study/g42/independent/structure/blocks.tsv.gz",
        "study/g40/scores/blocks.tsv.gz",
        "study/g40/scores/profiles.tsv.gz",
        "study/g41/scores/profiles.tsv.gz",
        *(f"study/g41/scores/{p}.blocks.tsv.gz" for p in PANELS[1:]),
        *(
            f"study/{path}{layer}.tsv.gz"
            for layer in LAYERS
            for path in ("g27/g25/results/", "g37/results/", "g37/results/whole_")
        ),
        *(
            f"study/{name}/manifest.json"
            for name in ("registry/inputs", "g27/g25/results", "g28/results", "g37/results")
        ),
        "study/g44/results/manifest.tsv",
    }
    require(paths == expected, "unbound G44 input")
    for role in REUSED["g44"]:
        files.load(role)
    for path in paths:
        resolved(files.base, path)
    return Path(files.base) / "study"


def recover(files):
    """Compute G44 tables in memory. Independently produced rows may be in another order."""
    universe = Universe(inputs(files))
    models = {layer: baseline(universe, layer)[0] for layer in LAYERS}
    graph = []
    tables = defaultdict(list)
    for panel in PANELS:
        role = "g40.scores.blocks" if panel == "g40" else "g41.scores." + panel + ".blocks"
        source = resolved(files.base, files.files[role][0])
        shared = {}
        demands = {k: requests(source, k, v.frame, shared) for k, v in models.items()}
        for mode in ("split", "all") if panel == "g40" else ("split",):
            layers = []
            for layer, whole in models.items():
                case = Case(whole, panel, layer, mode, demands[layer][mode])
                # The standalone G44 solver reports per-family progress on stdout.
                # Capture it to keep the ledger's single JSON response intact.
                with redirect_stdout(StringIO()):
                    layers.append(solve(tables, case, source, graph, False))
                whole.cache.clear()
                del case
            counts = Counter()
            for row in cross(mode, *layers):
                tables["differences.tsv.gz"].append((panel, *row))
                counts[row[1]] += 1
            same = len(layers[0][0].keys() & layers[1][0].keys()) - counts["different_members"]
            tables["cross.tsv"].append(
                (
                    panel,
                    mode,
                    same,
                    counts["one_layer"],
                    counts["different_members"],
                    counts["crossing"],
                )
            )
    tables["sources.tsv.gz"].extend(sources(universe, graph))
    for name in ("split", "summary"):
        prior = Counter(tuple(r.values()) for r in files.read("g44.independent." + name))
        require(
            prior == Counter(tuple(map(str, r)) for r in tables[name + ".tsv"]),
            "G44 independent " + name,
        )
    inventory = {r["file"]: r for r in files.read("g44.results.manifest")}
    for file, header in FIELDS.items():
        records = tables.pop(file)
        key = "g44.results." + file.split(".")[0]
        raw = files.load(key)
        require(
            raw.partition(b"\n")[0].decode().split("\t") == header.split(), "G44 columns " + file
        )
        for actual, old in zip(records, files.read(key), strict=True):
            require(tuple(map(str, actual)) == tuple(old.values()), "G44 changed " + file)
        agrees(inventory.pop(file), rows=len(records), sha256=files.scans[key])
    require(not tables and not inventory, "uncovered G44 tables")
