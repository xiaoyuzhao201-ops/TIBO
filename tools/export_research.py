"""Build read-only study queries from the reviewed result tables. No raw downloads."""

import csv
import gzip
import io
import json
from collections import defaultdict
from hashlib import sha256
from pathlib import Path

from tools.export_clades import clades, matched
from tools.export_exterior_studies import export as exteriors
from tools.export_layers import check, number, prove, registry


class Tables:
    """Keep large integers and rational numbers as text. Empty is not zero."""

    def __init__(self):
        self.sources = {}

    def read(self, study, name, folder="results", cols=None):
        path = Path(f"study/g{study}") / folder / name
        index = json.loads((path.parent / "manifest.json").read_bytes())[name]
        expected = index if isinstance(index, str) else index["sha256"]
        raw = path.read_bytes()
        if name.endswith(".gz"):
            raw = gzip.decompress(raw)
        check(sha256(raw).hexdigest() == expected, f"Unexpected contents in {path}")
        self.sources[str(path)] = expected
        reader = csv.DictReader(io.StringIO(raw.decode("utf-8")), delimiter="\t")
        check(
            len(reader.fieldnames) == len(set(reader.fieldnames)),
            f"Ambiguous column in {path}",
        )
        wanted = cols.split() if cols else reader.fieldnames
        for row in reader:
            check(None not in row and None not in row.values(), f"Ragged row in {path}")
            yield {k: row[k] or None for k in wanted}


def by(items, *keys):
    data = {}
    for r in items:
        scope = data
        for k in keys[:-1]:
            scope = scope.setdefault(r[k], {})
        last = r[keys[-1]]
        check(last and last not in scope, ("duplicate or blank field", keys, last))
        scope[last] = {k: v for k, v in r.items() if k not in keys}
    return data


def conditional():
    """Order by original identifiers within siblings. Full membership defines each group."""
    t = Tables()
    catalog, units, _ = registry()
    keys = {k: j for j, k in enumerate(sorted(units))}
    anchors = {k for k, v in catalog.items() if v[2] == "kew4"}
    trees = {"working": {}, "strict": {}}
    for r in t.read(40, "trees.tsv.gz"):
        level = r["layer"]
        if r["policy"] != ("split" if level == "strict" else "split_deferred"):
            continue
        check(r["id"] not in trees[level], r["id"])
        trees[level][r["id"]] = r
    out = {"sources": t.sources}
    for level, tree in trees.items():
        children = defaultdict(list)
        for k, r in tree.items():
            children[r["parent"]].append(k)
        check(len(children[None]) == 1, "conditional root")
        ordered = []
        pending = [children[None][0]]
        while pending:
            k = pending.pop()
            ordered.append(tree[k])
            pending.extend(sorted(children.get(k, []), reverse=True))
        check(
            len(ordered) == len(tree) == 22006 + (1468 if level == "strict" else 6415),
            level,
        )
        prove(ordered, units, "tbg", anchors)
        ranks = {r["id"]: i for i, r in enumerate(ordered)}
        out[level] = [
            [ranks.get(r["parent"], -1), keys[r["id"]]]
            if r["sample"]
            else [
                ranks.get(r["parent"], -1),
                r["id"],
                number(r["source"]),
                int(r["id"] in trees["strict"]),
            ]
            for r in ordered
        ]
    return out


def screening():
    t = Tables()
    nodes = by(
        t.read(
            37,
            "decisions.tsv.gz",
            cols="node id full projected earlier_dispute k3_status g33 g35 state state1 state2 questions native shared double stable_counter before_working working strict whole_working whole_strict",
        ),
        "node",
    )
    check(
        len(nodes) == 11764
        and sum(r["working"] == "1" for r in nodes.values()) == 11734,
        "G37",
    )
    tests = by(t.read(37, "comparison.tsv.gz"), "test", "early")
    check(
        len(tests) == 2837 and all(set(r) == {"1", "2"} for r in tests.values()),
        "early questions",
    )
    hydro = list(t.read(38, "primary.tsv"))
    check(len(hydro) == 30 and all(r["test"] in tests for r in hydro), "Hydrolea")
    grass = by(t.read(35, "covered.tsv"), "node")
    check(len(grass) == 11, "grass coverage")
    return {
        "sources": t.sources,
        "nodes": nodes,
        "tests": tests,
        "grass": grass,
        "hydro": hydro,
    }


def windows():
    t = Tables()
    claims = by(
        t.read(
            28,
            "claims.tsv.gz",
            cols="node layer status ways low high shown anchors min_units max_units min_records max_records",
        ),
        "node",
        "layer",
    )
    check(
        len(claims) == 11782 and sum("strict" in r for r in claims.values()) == 2795,
        "historical targets",
    )
    views = by(
        (
            r
            for r in t.read(
                31,
                "decisions.tsv.gz",
                cols="node contexts distinct M M_working M_strict S S_working S_strict N N_working N_strict E",
            )
            if r["node"] in claims or int(r["contexts"])
        ),
        "node",
    )
    check(
        views.keys() >= claims.keys() and len(views) == 11905,
        "coverage of earlier targets",
    )
    for k, r in views.items():
        if k not in claims:
            check(
                r["M_working"] == r["M_strict"] == "0" and int(r["contexts"]) > 0,
                "unexpected non-target",
            )
            claims[k] = {}
        check(
            (r["M_working"] == "1") == ("working" in claims[k])
            and (r["M_strict"] == "1") == ("strict" in claims[k]),
            "G27 source",
        )
        claims[k]["windows"] = r
    for r in t.read(31, "blockers.tsv"):
        if r["node"] in claims:
            claims[r["node"]].setdefault("blockers", []).append(r)
    return {
        "sources": t.sources,
        "nodes": claims,
        "questions": sorted(k for k, v in views.items() if int(v["contexts"])),
    }


def panel31():
    t = Tables()
    contexts = defaultdict(list)
    fields = "node origin branch test policy base a b common fresh_a fresh_b window"
    for r in t.read(31, "contexts.tsv.gz", cols=fields):
        if r["window"] == "M":
            contexts[r.pop("node")].append(r)
    rows = by(
        t.read(
            31,
            "panels.tsv.gz",
            "counts",
            "test window side usable vote half0 half1 xz min_xz xy min_xy yz min_yz unresolved",
        ),
        "test",
        "window",
        "side",
    )
    check(len(contexts) == 338 and len(rows) == 6516, "G31 windows")
    check(
        all(
            r[k] in rows
            for c in contexts.values()
            for r in c
            for k in ("base", "a", "b", "common", "fresh_a", "fresh_b")
            if r[k]
        ),
        "G31 question",
    )
    return {"sources": t.sources, "contexts": contexts, "tests": rows}


def grass():
    t = Tables()
    data = defaultdict(list)
    for r in t.read(
        35,
        "votes.tsv.gz",
        "sensitivity",
        "scope side test removed zone usable vote xz min_xz xy min_xy yz min_yz unresolved",
    ):
        data[r["test"]].append(r)
    check(len(data) == 64 and sum(map(len, data.values())) == 47804, "withdrawals")
    return {"sources": t.sources, "tests": data}


def membership():
    t = Tables()
    summary = list(t.read(66, "summary.tsv"))
    items = by(t.read(66, "groups.tsv"), "layer", "node")
    conditions = by(t.read(66, "conditions.tsv"), "layer", "mask")
    results = by(
        t.read(
            66,
            "members.tsv.gz",
            cols="layer mask node zero_same lost changed failed_hard_feasible first loss_mask change_mask",
        ),
        "layer",
        "node",
        "mask",
    )
    anchors = []
    for i, r in enumerate(t.read(66, "anchors.tsv.gz"), 1):
        check(i == int(r["position"]), "reference order")
        anchors.append([r["anchor"], r["kew"]])
    check(
        len(anchors) == 20475
        and all(len({r[k] for r in anchors}) == len(anchors) for k in (0, 1)),
        "G66 reference mapping",
    )
    cohorts = by(t.read(66, "cohorts.tsv.gz"), "layer", "mask", "index")
    for layer, masks in cohorts.items():
        for mask, rows in masks.items():
            seen = set()
            check(list(map(int, rows)) == list(range(len(rows))), "cohort order")
            for key, r in rows.items():
                pos = list(map(int, r["anchors"].split(","))) if r["anchors"] else []
                if key != "0":
                    check(
                        len(set(pos) - seen) == len(pos) == int(r["count"])
                        and min(pos) > 0
                        and max(pos) <= len(anchors),
                        "G66 withdrawal partition",
                    )
                else:
                    check(not pos, "control class")
                seen.update(pos)
                r["anchors"] = pos
            check(
                int(rows["0"]["count"]) == len(anchors) - len(seen), "implicit control"
            )
            check(
                int(conditions[layer][mask]["hard_feasible"])
                == sum(int(r["count"]) for r in rows.values() if r["conflicts"] == "0"),
                "feasible reference count",
            )
    for layer, nodes in items.items():
        check(len(nodes) == (387 if layer == "strict" else 174), layer)
        for n, row in nodes.items():
            row["conditions"] = results[layer][n]
            check(len(row["conditions"]) == 8, n)
    for r in t.read(40, "new.tsv.gz"):
        if r["policy"] == "split_deferred":
            row = items[r["layer"]][r["node"]]
            check(row["original"] == r["id"], "G40 identity")
            row.update(
                {k: r[k] for k in ("units", "records", "original_ways", "target")}
            )
    for tag in ("states", "effects", "votes"):
        for r in t.read(66, tag + ".tsv.gz", "witness"):
            items[r["layer"]][r["node"]].setdefault(tag, []).append(r)
    return {
        "sources": t.sources,
        "summary": summary,
        "groups": items,
        "conditions": conditions,
        "anchors": anchors,
        "cohorts": cohorts,
        "interventions": list(t.read(66, "interactions.tsv")),
    }


def roles():
    t = Tables()
    groups = by(t.read(69, "groups.tsv"), "layer", "node")
    summary = by(t.read(69, "summary.tsv"), "layer", "mask")
    members = by(t.read(69, "members.tsv.gz"), "layer", "node", "mask")
    refs = defaultdict(lambda: defaultdict(list))
    for r in t.read(69, "roles.tsv.gz"):
        refs[r["layer"]][r["panel"].split("-")[0]].append(
            [r["kew"], r["record"], int(r["index"])]
        )
    hard = by(t.read(69, "compatibility.tsv.gz"), "layer", "onekp", "chen")
    exceptions = by(t.read(69, "exceptions.tsv.gz"), "layer", "node", "onekp", "chen")
    for layer, entries in groups.items():
        for panel, n in (("z24", 8124), ("onekp", 383), ("chen", 56)):
            items = refs[layer][panel]
            check(
                len(items) == n + 1
                and items[0] == [None, None, 0]
                and len({r[0] for r in items}) == len({r[1] for r in items}) == n + 1,
                "role coverage",
            )
        check(
            sum(int(r["cases"]) for r in summary[layer].values()) == 177840000,
            "role population",
        )
        for n, item in entries.items():
            item["masks"] = members[layer][n]
            check(
                len(item["masks"]) == 8
                and all(
                    v["original"] == item["original"] for v in item["masks"].values()
                ),
                "role identity",
            )
            check(
                item["same"] == item["g54"], "role equal to earlier single withdrawal"
            )
            check("0" in exceptions[layer][n]["0"], "role default")
    witness = {
        k: list(t.read(69, k + ".tsv.gz", "witness"))
        for k in ("states", "effects", "votes")
    }
    check(len(witness["states"]) == 32 and len(witness["votes"]) == 20, "witnesses")
    return dict(
        sources=t.sources,
        groups=groups,
        summary=summary,
        refs=refs,
        hard=hard,
        exceptions=exceptions,
        **witness,
    )


def marine():
    t = Tables()
    rates = list(
        t.read(
            62,
            "summary.tsv.gz",
            cols="panel layer representative treatment root cost placements pairs trees tree_classes hard_min hard_max min_score max_score min_gain max_gain one_gain_trees",
        )
    )
    check(len(rates) == 5328, "G62 scenarios")
    crossings = list(t.read(62, "crossings.tsv", "thresholds"))
    choices = {
        k: v for k, v in by(t.read(65, "summary.tsv"), "case").items() if "." not in k
    }
    for r in t.read(65, "spectrum.tsv"):
        if r["case"] in choices:
            choices[r["case"]].setdefault("spectrum", []).append(r)
    for values in choices.values():
        check(
            sum(int(r["local_pairs"]) > 0 for r in values["spectrum"])
            == int(values["classes"]),
            "tie classes",
        )
        check(
            sum(int(r["local_pairs"]) for r in values["spectrum"])
            == int(values["local_pairs"]),
            "local count",
        )
    sensitivity = list(t.read(68, "scenarios.tsv"))
    return {
        "sources": t.sources,
        "rates": rates,
        "crossings": crossings,
        "choices": choices,
        "sensitivity": sensitivity,
        "matches": by(t.read(68, "links.tsv"), "sample"),
        "intervals": by(t.read(71, "summary.tsv"), "case", "root"),
        "windows": list(t.read(71, "windows.tsv.gz")),
        "removals": by(t.read(74, "summary.tsv"), "source", "case"),
        "removal_windows": list(t.read(74, "windows.tsv.gz")),
    }


def conflicts():
    t = Tables()
    cases = list(t.read(61, "cases.tsv"))
    edges = [r for r in t.read(61, "edges.tsv.gz") if r["change"] != "lost"]
    check(len(cases) == 174, "paired scenarios")
    for c in cases:
        c["edges"] = [
            r
            for r in edges
            if (c["panel"], c["mask"], c["window"])
            == (r["panel"], r["mask"], r["window"])
        ]
        check(len(c["edges"]) == int(c["conflicts"]), "active conflicts")
    residual = list(t.read(64, "edges.tsv.gz"))
    active = [r for r in edges if r["mask"] == "7" and r["window"] == "base_A"]
    check(len(residual) == len(active) == 59, "residual edges")
    for row, original in zip(residual, active):
        check(
            all(row[k] == v for k, v in original.items()) and row["shared"],
            "edge identity",
        )
        original["shared"] = row["shared"]
    records = by(t.read(67, "materials.tsv", "counts"), "record")
    for k, r in by(t.read(64, "materials.tsv"), "record").items():
        check(
            all(records[k][a] == r[a] for a in r.keys() & records[k].keys()),
            "record identity",
        )
        records[k].update(r)
    outer = list(t.read(73, "summary.tsv"))
    check(
        len(outer) == 104 and all(r["K_O"] == r["Z_O"] == "C" for r in outer),
        "paired exclusions",
    )
    return {
        "sources": t.sources,
        "cases": cases,
        "extra": by(t.read(64, "summary.tsv"), "panel"),
        "variables": list(t.read(64, "variables.tsv")),
        "materials": records,
        "rules": by(t.read(67, "summary.tsv"), "panel", "rule"),
        "singles": list(t.read(67, "records.tsv")),
        "subsets": list(t.read(67, "subsets.tsv")),
        "earlier": list(t.read(70, "summary.tsv")),
        "profiles": list(t.read(70, "profiles.tsv")),
        "limits": list(t.read(70, "limits.tsv", "contrast")),
        "outer": outer,
        "coverage": list(t.read(73, "coverage.tsv", "counts")),
        "outer_votes": list(t.read(73, "profiles.tsv")),
        "outer_joint": list(t.read(73, "joint.tsv")),
        "outer_limits": list(t.read(73, "limits.tsv")),
        "eminium": [
            r
            for r in t.read(63, "details.tsv.gz")
            if r["view"] == "paired" and r["scope"] == "literal"
        ],
        "pairs": [r for r in t.read(63, "paired.tsv") if r["scope"] == "literal"],
    }


def joint_marine():
    t = Tables()
    rows = list(t.read(77, "cases.tsv"))
    counts = list(t.read(77, "spectrum.tsv"))
    changes = list(t.read(77, "comparisons.tsv"))
    check(
        len(rows) == 12 and len(counts) == 1285 and len(changes) == 36, "G77 coverage"
    )
    for r in changes:
        for k, src in (("before", "old"), ("after", "new")):
            s = [
                v
                for v in counts
                if (v["profile"], v["measure"], v["root"])
                == (r[k], r["measure"], r["root"])
            ]
            check(
                len(s) == int(r["prior_classes" if k == "before" else "classes"]),
                "history classes",
            )
            check(sum(int(v["count"]) for v in s) == int(r[src]), "history counts")
        check(
            int(r["lost"]) + int(r["shared"]) == int(r["old"])
            and int(r["added"]) + int(r["shared"]) == int(r["new"]),
            "joint overlap",
        )
    return {
        "sources": t.sources,
        "cases": rows,
        "counts": counts,
        "changes": changes,
        "domains": by(t.read(77, "domains.tsv"), "profile", "block"),
        "local": list(t.read(77, "summary.tsv", "local")),
        "votes": list(t.read(77, "votes.tsv", "local")),
    }


TEL_SERIES = (
    "tel16",
    "tel_followup",
    "tel_constraints",
    "tel_sensitivity",
    "tel_positions",
    "tel_conflicts",
    "tel_conditions",
    "tel_crosschecks",
    "tel_windows",
    "tel_retests",
    "tel_layers",
    "tel_combinations",
    "tel_projections",
    "tel_memberships",
)


def ledger():
    docs = []
    bindings = {}
    for folder in TEL_SERIES:
        base = Path("study") / folder
        m = json.loads((base / "manifest.json").read_bytes())
        if docs:
            prior = docs[-1]
            check(
                m["parent"]
                == {
                    "release": prior["release"],
                    "digest": prior["sha256"],
                    "tel": prior["tel"],
                },
                "TEL chain",
            )
        for name, digest in (
            ("public.tel.json.gz", m["sha256"]),
            ("public.tel.gz", m["lines"]),
        ):
            check(
                sha256(gzip.decompress((base / name).read_bytes())).hexdigest()
                == digest,
                base / name,
            )
        raw = (base / "bindings.tsv").read_bytes()
        check(
            sha256(raw).hexdigest()
            in {v for k, v in m.items() if k.lower().endswith("inventory")},
            "TEL inventory",
        )
        for row in csv.DictReader(io.StringIO(raw.decode("utf-8")), delimiter="\t"):
            role = row.pop("role")
            path = Path(row["file"])
            check(
                role not in bindings
                and path.parts[0] == "study"
                and ".." not in path.parts
                and path.is_file(),
                role,
            )
            bindings[role] = dict(row, release=m["release"])
        check(m["counts"]["evidenceFiles"] == len(bindings), "TEL file count")
        docs.append(dict(m, folder=str(base)))
    examples = json.loads(Path("study/tel_explanations/examples.json").read_bytes())
    check(
        any(
            r["release"] == examples["release"] and r["sha256"] == examples["document"]
            for r in docs
        ),
        "TEL examples version",
    )
    checked = {}
    for case in examples["examples"].values():
        for source in case["basis"]:
            path = Path(source["file"])
            check(bindings[source["role"]]["file"] == str(path), path)
            if path not in checked:
                raw = path.read_bytes()
                checked[path] = sha256(
                    gzip.decompress(raw) if path.suffix == ".gz" else raw
                ).hexdigest()
            check(checked[path] == source["sha256"], path)
    return {"releases": docs, "bindings": bindings, "guide": examples}


def marine_states():
    from tools.export_marine_states import export

    return export()


def plans():
    from tools.export_plans import export

    return export()


def samples():
    from tools.export_samples import export

    return export()


EXPORTS = {
    "plans": plans,
    "samples": samples,
    "clades": clades,
    "matched": matched,
    "roles": roles,
    "marine-states": marine_states,
    "exteriors": exteriors,
    "ledger": ledger,
    "joint-marine": joint_marine,
    "conditional": conditional,
    "screen": screening,
    "grass": grass,
    "windows": windows,
    "panel31": panel31,
    "membership": membership,
    "marine": marine,
    "conflicts": conflicts,
}


def write(out, emit):
    for name, make in EXPORTS.items():
        emit(out, name, make())
