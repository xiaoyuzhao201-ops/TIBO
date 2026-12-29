"""Read-only portal data for G29 conditional histories and G30 sampling tests.

Use export() at the repository root. The returned object is JSON-safe. All
ratios and cost cutoffs retain their exact strings. Neither an individual
trait matrix nor an original study archive is read here.
"""

import csv
import gzip
import json
from hashlib import sha256
from pathlib import Path

# SHA-256 of the public inventory files. Each entry there names uncompressed bytes.
INVENTORIES = {
    "g29/trees": "e79b33584758b8efdcbf14602cea31fd82328195590c7b8f5f8efba2db013744",
    "g29/results": "103f7c8e16b1c1f9a09dd8f8a717d7e918855a12090469dbb4499f11fea30143",
    "g29/refinements": "3dc17ea4f9e09957b5e90891720f737d7e2e3e2a3be15474216906ed7b291b2b",
    "g30/inputs": "cb8cf052bdc1cca763200dfa742b7d9f251c5d54e2d1efef37ca20992bee496b",
    "g30/results": "e8be86ccfd6df2b06e44b33b4a7a623246f1f98ce42d0ed8a8291dd796d81248",
}
OUTCOMES = ("xz", "xy", "yz", "unresolved")
WINDOWS = ("matched", "same_loci", "extra", "native")


def require(ok, message):
    if not ok:
        raise ValueError(message)


class Tables:
    def __init__(self, root, study):
        self.base = Path(root) / "study" / study
        self.tables = {}
        self.inventory = {}
        for key, digest in INVENTORIES.items():
            name, folder = key.split("/")
            if name == study:
                index = "hashes.json" if folder == "refinements" else "manifest.json"
                raw = (self.base / folder / index).read_bytes()
                require(sha256(raw).hexdigest() == digest, "changed G29/G30 inventory " + key)
                self.inventory[folder] = json.loads(raw)

    def lines(self, name):
        folder, file = name.split("/")
        entry = self.inventory[folder][file.removesuffix(".gz") if folder == "refinements" else file]
        digest = entry if isinstance(entry, str) else entry["sha256"]
        check = sha256()
        with (gzip.open if file.endswith(".gz") else open)(self.base / name, "rb") as stream:
            for line in stream:
                check.update(line)
                yield line
        require(check.hexdigest() == digest, "changed research table " + name)
        self.tables[name] = digest

    def rows(self, name):
        return csv.DictReader((line.decode("utf-8") for line in self.lines(name)), delimiter="\t")

    def summary(self, folder):
        return json.loads(b"".join(self.lines(folder + "/summary.json")))


def numbers(s):
    return list(map(int, s.split(",")))


def vectors(s):
    return [numbers(v) for v in s.split("|")]


def columns(r, numeric, omit=()):
    return {
        key: int(value) if key in numeric else value or None
        for key, value in r.items()
        if key not in omit
    }


def _marine(t):
    summary = t.summary("trees")
    views = {}
    fields = "full units records coding outside_count groups root_degree largest_degree suppressed"
    for r in t.rows("trees/views.tsv"):
        views[r["view"]] = dict(
            columns(r, fields.split(), {"view", "linked"}),
            linked=r["linked"] == "1",
            profiles={},
            sensitivity={},
            paths={},
            masking={},
        )

    def profile(r):
        return views[r["view"]]["profiles"][r["field"]][r["scope"]]

    for r in t.rows("results/observations.tsv.gz"):
        by_scope = views[r["view"]]["profiles"].setdefault(r["field"], {})
        by_scope[r["scope"]] = {
            "observed": int(r["observed"]),
            "unknown": int(r["unknown"]),
            "counts": numbers(r["counts"]),
            "source_counts": json.loads(r["source_counts"]),
            "conflicts": r["conflicts"].split(",") if r["conflicts"] else [],
            "evidence": r["evidence"],
            "exact": {},
        }
    for r in t.rows("results/exact.tsv.gz"):
        target = profile(r)["exact"].setdefault(r["root"], {})
        target[r["cost"]] = {"score": int(r["score"]), "optima": vectors(r["optima"])}
    for r in t.rows("results/regimes.tsv.gz"):
        group = profile(r).setdefault("regimes", {}).setdefault(r["root"], [])
        group.append([int(r[k]) for k in ("actual_root", "gains", "losses")] + [r["low"], r["high"]])

    # These comparisons only use marine/all with equal costs. A refinement
    # spectrum contains directions per score, not inferred root assignments.
    for r in t.rows("results/sensitivity.tsv.gz"):
        table = views[r["view"]]["sensitivity"].setdefault(r["treatment"], {})
        table[r["root"]] = {
            "ruppia": r["ruppia"] or None,
            "observed": int(r["observed"]),
            "positive": int(r["positive"]),
            "evidence": r["evidence"],
            "hard": int(r["hard"]),
            "hard_optima": vectors(r["hard_optima"]),
            "joint": int(r["joint"]),
            "joint_optima": vectors(r["joint_optima"]),
            "worst": int(r["worst"]),
            "spectra": {},
        }
    for r in t.rows("refinements/spectra.tsv.gz"):
        item = views[r["view"]]["sensitivity"][r["treatment"]][r["root"]]
        item["spectra"][r["cost"]] = numbers(r["gains"])

    # Paths fix root 0. A path alternative is a joint set of changing edges,
    # whereas each edge records its own marginal parent/child possibilities.
    for r in t.rows("results/paths.tsv.gz"):
        table = views[r["view"]]["paths"].setdefault(r["treatment"], {})
        table[r["record"]] = {
            "unit": r["unit"],
            "length": int(r["length"]),
            "changes": [[] if v == "-" else numbers(v) for v in r["changes"].split("|")],
            "edges": [],
        }
    for r in t.rows("results/edges.tsv.gz"):
        path = views[r["view"]]["paths"][r["treatment"]][r["record"]]
        require(int(r["step"]) == len(path["edges"]) + 1, "unexpected path order")
        path["edges"].append([r["child"], r["origin"], r["pairs"].split(",")])

    for r in t.rows("results/masking.tsv.gz"):
        counts = ("tests", "unchanged", "changed_score", "changed_directions_only", "score")
        views[r["view"]]["masking"][r["model"]] = dict(
            columns(r, counts, ("view", "model", "optima")), optima=vectors(r["optima"]), changes=[]
        )
    for r in t.rows("results/influences.tsv.gz"):
        views[r["view"]]["masking"][r["model"]]["changes"].append(
            {
                "unit": r["unit"],
                "records": r["records"].split(","),
                "change": r["change"],
                "score": int(r["score"]),
                "optima": vectors(r["optima"]),
            }
        )
    return {
        "version": summary["version"],
        "primary": summary["primary"],
        "views": views,
        "sources": {
            "guide": "study/g29/README.md",
            "protocol": "docs/research/152-marine-histories.md",
            "coding": "study/marine_inputs/README.md",
            "ruppia": "study/ruppia/README.md",
            "refinements": "study/g29/refinements/README.md",
            "tables": t.tables,
        },
    }


def _sapindaceae(t):
    summary = t.summary("results")
    # Many policies and zones project to exactly the same question. Only
    # eligible IDs can enter the lookup. In particular D114 is a negative
    # control with two interior tips mistakenly assigned to the exterior.
    plan = []
    for r in t.rows("results/plan.tsv"):
        if r["eligible"] == "1":
            sizes = list("xzyd") + [z + "_before" for z in "xzyd"]
            plan.append(dict(columns(r, sizes, ("primary", "eligible")), primary=r["primary"] == "1"))
    allowed = {p["id"] for p in plan}
    tests = {}
    for r in t.rows("results/regions.tsv"):
        if r["id"] in allowed:
            arms = {z: numbers(r[z]) for z in "xzyd"}
            tests[r["id"]] = {"arms": arms, "weights": {}, "coverage": {}}
    used = {tip for q in tests.values() for side in q["arms"].values() for tip in side}
    tips = {
        r["kew"]: columns(r, ("s1_row", "kew_row"), ("kew", "status", "correspondence"))
        for r in t.rows("inputs/bindings.tsv")
        if r["status"] == "matched" and int(r["kew"]) in used
    }
    require(used == set(map(int, tips)), "unbound G30 terminal")
    for r in t.rows("results/weights.tsv.gz"):
        if r["id"] in allowed:
            target = tests[r["id"]]["weights"].setdefault(r["source"], {})
            target[r["weight"]] = columns(
                r, ("possible", "missing", "usable", "instances"), ("id", "source", "weight")
            )
    for r in t.rows("results/coverage.tsv"):
        if r["id"] in allowed:
            windows = {}
            for prefix in (*WINDOWS, "leaves", "loci"):
                sub = {k[len(prefix) + 1:]: v for k, v in r.items() if k.startswith(prefix + "_")}
                windows[prefix] = columns(sub, ("usable",))
            tests[r["id"]]["coverage"][r["source"]] = windows

    primary = {
        p["id"]: dict(p, **tests[p["id"]], withdrawals=[], raw_rows=[], quartets=[])
        for p in plan
        if p["primary"]
    }
    cases = [primary[r["id"]] for r in t.rows("results/main.tsv")]
    for r in t.rows("results/withdrawals.tsv"):
        primary[r["id"]]["withdrawals"].append(columns(r, ("tip", "rows", "usable"), ("id",)))
    for r in t.rows("results/counts.tsv.gz"):
        if r["source"] == "raw" and r["id"] in primary:
            primary[r["id"]]["raw_rows"].append(
                [int(r[k]) for k in ("row", *"xzyd", *OUTCOMES)]
            )
    # Read the 975,772-row integer file once without materializing non-primary
    # quartets. The checked table contains tab-separated, unquoted numbers.
    raw = t.lines("results/quartets.tsv.gz")
    require(
        next(raw).split() == b"source id x z y d xz xy yz unresolved total".split(),
        "unexpected quartet header",
    )
    selected = {key.encode(): case["quartets"] for key, case in primary.items()}
    for line in raw:
        if line.startswith(b"raw\t"):
            _, key, values = line.split(b"\t", 2)
            if key in selected:
                selected[key].append(list(map(int, values.split()[:-1])))
    impact = {}
    for r in t.rows("results/impact.tsv"):
        impact.setdefault(r["node"], {})[r["layer"]] = {
            "id": r["id"],
            "tests": int(r["tests"]),
            "retained": r["retained"] == "1",
            "counter": r["counter"] == "1",
        }
    return {
        "version": summary["version"],
        "cases": cases,
        "impact": impact,
        "tips": tips,
        "plan": plan,
        "controls": {k: v for k, v in tests.items() if k not in primary},
        "sources": {
            "guide": "study/g30/README.md",
            "protocol": "docs/research/153-sapindaceae.md",
            "independent": "study/g30/independent/README.md",
            "tables": t.tables,
        },
    }


def export(root=Path(".")):
    """Return one JSON object without reading private data or writing files."""
    return {"g29": _marine(Tables(root, "g29")), "g30": _sapindaceae(Tables(root, "g30"))}
