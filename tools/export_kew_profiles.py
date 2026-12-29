"""Public, lazy portal tables for G33, G34 and G36. No per-locus tree files.

From the repository root, pass each item of export() to export_site.emit.
Fields follow the archived tables. Read the stored decisions, never reclassify
using rounded proportions. G34 matrices and G36 words have different orders.
"""

import csv
import gzip
import json
from hashlib import sha256
from pathlib import Path


# Frozen inventories name the exact decompressed bytes of each result table.
PIN = {
    "g33/inputs": "3bb40e90ab1759afeeb72851d1ab478bcd2578b6a0db496d215f9e8b985fd8f0",
    "g33/counts": "724f40d4943c4783346ec647a19763ee3adc94d7150bf9d3b19bb5c7fc5a1acc",
    "g33/results": "d9d5069807d800cdbf6c7143cb45c88171f39b1c79f5276725daceac967675ac",
    "g34/inputs": "df9ca3edb116903848fdc32672821c5d3df3b5d98b0da4fdd8aee0a4c66947cc",
    "g34/results": "da2d685e5ffc7e430503c7ef2575cdfad0f3eeaea65d1360bf977b209626a312",
    "g36/counts": "171fd3666bec08e5d473b8c39ee3b328c9f7073fa4e79a3fb298b56786b004ea",
    "g36/results": "f387eb3eae715d811b0f2e9eaa07566bf5bf3d451009d280e3e2e5c0987ecc8d",
}
PAIRS = "kew3_pair/pairs.tsv.gz"
PAIRS_SHA = "31a5a93c06e9c9edfdccfe78e5bbf44fb44e705a29629a12c9b2d42461603b96"
AXES = "xzyd"
LABELS = ["xz", "xy", "yz", "u"]
VERSIONS = {"left": "4.0", "right": "3.0"}
ZONES = ("base", "a", "b", "common")
MEASURES = ("usable", "vote", "half0", "n0", "half1", "n1")


class Study:
    def __init__(self, root, name, protocol):
        self.root = Path(root) / "study"
        self.name = name
        self.tables = {PAIRS: PAIRS_SHA}
        self.sources = {
            "protocol": "docs/research/" + protocol + ".md",
            "guide": "study/" + name + "/README.md",
            "materials": "study/kew3_pair/README.md",
            "attribution": "Royal Botanic Gardens, Kew · Kew Tree of Life Explorer · CC BY 4.0",
            "citation": "https://doi.org/10.1093/sysbio/syab035",
            "tables": self.tables,
        }
        self.digests = {}
        for folder, pin in PIN.items():
            if folder.startswith(name + "/"):
                raw = (self.root / folder / "manifest.json").read_bytes()
                if sha256(raw).hexdigest() != pin:
                    raise ValueError("Changed Kew inventory " + folder)
                for file, data in json.loads(raw).items():
                    self.digests[folder + "/" + file] = data["sha256"]

    def read(self, table):
        key = PAIRS if table == PAIRS else self.name + "/" + table
        digest = PAIRS_SHA if key == PAIRS else self.digests[key]
        with (gzip.open if key.endswith(".gz") else open)(self.root / key, "rb") as f:
            raw = f.read()
        if sha256(raw).hexdigest() != digest:
            raise ValueError("Changed Kew table " + key)
        self.tables[key] = digest
        return raw

    def rows(self, table):
        return csv.DictReader(self.read(table).decode("utf-8").splitlines(), delimiter="\t")


def fields(row, omit=()):
    """Type integer fields, decimal estimates and flags while preserving opaque IDs."""
    result = {}
    for k, s in row.items():
        if k in omit:
            continue
        if not s:
            value = None
        elif k in ("mode", "version", "gene", "match1", "match2"):
            value = s
        elif k in ("zones", "published", "branch"):
            value = s.split(",")
        elif s.isdecimal():
            value = int(s)
        else:
            try:
                value = float(s)
            except ValueError:
                value = s
        result[k] = value
    return result


def _challenges(t, pairs):
    info = json.loads(t.read("counts/index.json"))
    version = info["version"]
    retained = [r["node"] for r in t.rows("results/retained.tsv")]
    nodes = {
        r["node"]: dict(fields(r, ("node",)), retained=r["node"] in retained, cases=[], blockers=[])
        for r in t.rows("results/disputed.tsv")
    }
    for r in t.rows("inputs/candidates.tsv.gz"):
        if r["node"] in nodes:
            nodes[r["node"]]["parent"] = r["parent"]
    tests = {
        r["test"]: dict(fields(r, ("test",)), nodes=[], panels={})
        for r in t.rows("inputs/tests.tsv.gz")
    }
    for r in t.rows("results/contrasts.tsv.gz"):
        tests[r["test"]].update(fields(r, ("test",)))
    # The same question can serve several zones, branches and candidates.
    grades = {
        (r["node"], r["b_sha256"]): fields(r, ("node", "b_sha256"))
        for r in t.rows("results/cases.tsv.gz")
    }
    for r in t.rows("inputs/cases.tsv.gz"):
        node = r["node"]
        case = fields(r, ("node", "id", "strict"))
        case.update(grades.pop((node, r["b_sha256"])))
        nodes[node]["cases"].append(case)
        for zone in ZONES:
            if case[zone]:
                targets = tests[case[zone]]["nodes"]
                if node not in targets:
                    targets.append(node)
    ids = {k for v in nodes.values() for c in v["cases"] for k in c["published"]}
    published = {
        r["node"]: fields(r, ("node",))
        for r in t.rows("inputs/published.tsv.gz")
        if r["node"] in ids
    }
    for r in t.rows("results/blockers.tsv.gz"):
        nodes[r["node"]]["blockers"].append(fields(r, ("node",)))
    detail = {k: {"panels": {}, "effects": {}} for k in tests}
    for r in t.rows("counts/panels.tsv.gz"):
        test, side, window = r["test"], r["side"], r["window"]
        full = fields(r, ("test", "side", "window"))
        compact = {k: full.pop(k) for k in MEASURES}
        tests[test]["panels"].setdefault(window, {})[side] = compact
        detail[test]["panels"].setdefault(window, {})[side] = full
    for r in t.rows("counts/coverage.tsv.gz"):
        detail[r["test"]]["coverage"] = fields(r, ("test",))
    for r in t.rows("counts/effects.tsv.gz"):
        detail[r["test"]]["effects"][r["side"]] = fields(r, ("test", "side"))
    arms = {}
    for r in t.rows("inputs/matrix.tsv.gz"):
        arms[r["test"]] = dict(
            mode=r["mode"], **{z: [int(i) for i in r[z].split(",") if i] for z in AXES}
        )
    main = dict(
        version=version, order=VERSIONS, sources=t.sources, nodes=nodes, tests=tests,
        retained=retained, genes=info["loci"], published=published,
    )
    return {
        "kew33": main,
        "kew33-detail": dict(version=version, tests=detail),
        "kew33-arms": dict(version=version, tests=arms, pairs=pairs),
    }


def _contexts(t):
    tests = {}
    nodes = {}
    for r in t.rows("results/contexts.tsv" + (".gz" if t.name == "g36" else "")):
        tests.setdefault(r["test"], []).append(fields(r, ("test",)))
        ids = nodes.setdefault(r["node"], [])
        if r["test"] not in ids:
            ids.append(r["test"])
    return tests, nodes


def _example(r, pairs):
    # The tree strings are induced four-tip witnesses only.
    result = fields(r, ("test",))
    result["records"] = {}
    for z in AXES:
        p = pairs[r[z]]
        if p["runs"] != r[z + "_run"]:
            raise ValueError("Witness sample does not match the original run set")
        result["records"][z] = p["record"]
    return result


def _transitions(t, pairs):
    summary = json.loads(t.read("results/summary.json"))
    version = summary["version"]
    contexts, nodes = _contexts(t)
    tests = {}
    for r in t.rows("results/queries.tsv"):
        key = r["test"]
        tests[key] = dict(
            fields(r, ("test", "part")), contexts=contexts[key], parts={}, coverage={}, counts=[0] * 16
        )
    for r in t.rows("results/panels.tsv.gz"):
        tests[r["test"]]["parts"][r["part"]] = fields(r, ("test", "part"))
    for r in t.rows("results/coverage.tsv"):
        tests[r["test"]]["coverage"][r["side"]] = fields(r, ("test", "side"))
    for r in t.rows("inputs/witnesses.tsv"):
        tests[r["test"]]["first"] = _example(r, pairs)

    # These are joint counts on the very same leaves, not products of margins.
    loci = {key: {} for key in tests}
    names = [a + "_" + b for a in LABELS for b in LABELS]
    for r in t.rows("inputs/matched.tsv.gz"):
        key = r["test"]
        cells = [int(r[k]) for k in names]
        sizes = [int(r[z]) for z in AXES]
        loci[key][r["gene"]] = sizes + cells
        for i, value in enumerate(cells):
            tests[key]["counts"][i] += value
    for q in tests.values():
        a, b = q["M_left"], q["M_right"]
        q["actual_count"] = (
            q["counts"][4 * LABELS.index(a) + LABELS.index(b)] if q["M_opposed"] else None
        )
    t.sources["material_review"] = "study/hold34/README.md"
    return {
        "kew34": dict(version=version, order=VERSIONS, labels=LABELS, sources=t.sources,
                      tests=tests, nodes=nodes, summary=summary),
        "kew34-loci": dict(version=version, order=VERSIONS, labels=LABELS, tests=loci),
    }


def _early(t, pairs):
    summary = json.loads(t.read("results/summary.json"))
    version = summary["edition"]
    modes = json.loads(t.read("counts/summary.json"))
    contexts, nodes = _contexts(t)
    tests = {k: dict(contexts=v, windows={}, examples=[]) for k, v in contexts.items()}
    for r in t.rows("results/comparison.tsv.gz"):
        target = tests[r["test"]]["windows"]
        target[r["mode"]] = dict(fields(r, ("mode", "test")), profiles={}, sensitivity={})
    for dest in ("profiles", "sensitivity"):
        for r in t.rows("results/" + dest + ".tsv.gz"):
            table = tests[r["test"]]["windows"][r["mode"]][dest]
            table[r["version"]] = fields(r, ("test", "mode", "version"))
    for r in t.rows("results/example.tsv.gz"):
        tests[r["test"]]["examples"].append(_example(r, pairs))
    reuse = []
    for r in t.rows("results/reuse.tsv.gz"):
        reuse.append(dict(fields(r, ("tests",)), tests=r["tests"].split(",")))

    # Missing files are common to all questions at one gene. Retain their
    # identities once. A measured zero size on an existing tree is different.
    missing = {mode: {} for mode in modes}
    loci = {key: {mode: {} for mode in modes} for key in tests}
    for r in t.rows("counts/windows.tsv.gz"):
        mode, gene = r["mode"], r["gene"]
        if r["missing"]:
            missing[mode][gene] = r["missing"].split(",")
            continue
        sizes = [int(r[z]) for z in AXES]
        loci[r["test"]][mode][gene] = [*sizes, r["counts"] or None]
    t.sources["early_materials"] = "study/older_kew/identity/README.md"
    t.sources["independent"] = "study/g36/independent/README.md"
    codes = dict(zip("ABCU", LABELS))
    return {
        "kew36": dict(version=version, modes=modes, codes=codes, sources=t.sources, tests=tests,
                      nodes=nodes, reuse=reuse, summary=summary["results"]),
        "kew36-loci": dict(version=version, missing=missing, modes=modes, codes=codes, tests=loci),
    }


def export(root=Path(".")):
    """Return {file stem: JSON-ready object}. Only archived public tables are used."""
    main = Study(root, "g33", "156-kew3-challenges")
    pairs = {r["left"]: fields(r, ("left",)) for r in main.rows(PAIRS)}
    return {
        **_challenges(main, pairs),
        **_transitions(Study(root, "g34", "157-kew-transitions"), pairs),
        **_early(Study(root, "g36", "159-early-kew-protocol"), pairs),
    }
