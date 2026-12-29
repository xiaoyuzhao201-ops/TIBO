"""Compile the reviewed research subset for GitHub Pages.

No network access. All group membership and statistical decisions must already
exist before any name is read. Keep unobserved values distinct from zero.
Run from the project root. --public rebuilds the reviewed research tables, including the TEL index, regions and repeat flags.
"""

import argparse
import csv
import gzip
import hashlib
import json
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

G23 = Path("study/g23")
ATLAS = Path("build/atlas")
DATA = Path("data")
PORTAL = Path("site/data")
SOURCES = {
    "kew4": "kew4/kew4",
    "nuclear": "genetic/nuclear",
    "chen": "genetic/chen",
    "onekp": "genetic/onekp",
}
VIEWS = ("working", "replicated", "challenged", "local", "published", "genetic", "both")
GATES = (
    "candidate",
    "no_majority",
    "start_sensitive",
    "one_locus_sensitive",
    "neighbour_sensitive",
    "global_omission_sensitive",
    "no_leave_one_test",
)
SUPPORT_FIELDS = (
    "z24",
    "z24retained",
    "z24cut",
    "z24raw",
    "chen",
    "chen50",
    "onekp",
    "onekpraw",
    "paired_kew4",
    "paired_nuclear",
)
VOTES = ("absent", "changed_sister", "unseen", "undecided", "ab", "ac", "bc")


def require(cond, message):
    if not cond:
        raise ValueError(message)


def table(path):
    with (gzip.open if path.suffix == ".gz" else open)(path, "rt", encoding="utf-8-sig") as f:
        yield from csv.DictReader(f, delimiter="\t")


def gtable(name):
    return table(G23 / (name + ".tsv.gz"))


def num(s):
    return float(s) if s else None


def digest(raw):
    return hashlib.sha256(raw).hexdigest()


def emit(folder, name, value):
    raw = (
        json.dumps(value, separators=(",", ":"), allow_nan=False, ensure_ascii=False) + "\n"
    ).encode()
    # Fix the gzip stream timestamp and the OS byte for portable archives.
    blob = gzip.compress(raw, compresslevel=7, mtime=0)
    blob = blob[:9] + b"\xff" + blob[10:]
    (folder / (name + ".json.gz")).write_bytes(blob)
    print(f"{name:<14} {len(blob):>9,} B · {digest(raw)[:16]}", flush=True)


def parents(rows, key="id"):
    index = {r[key]: i for i, r in enumerate(rows)}
    require(len(rows) == len(index) and rows and not rows[0]["parent"], "non-unique or missing root")
    for i, r in enumerate(rows):
        parent = index[r["parent"]] if i else -1
        require(parent < i, "parent must precede child")
        yield parent, r


def scaffold(out):
    rows = list(gtable("inputs/scaffold"))
    cases = list(table(G23 / "controls.tsv"))
    candidates = {r["node"]: r for r in gtable("inputs/candidates")}
    decisions = {r["node"]: r for r in gtable("results/decisions")}
    nodes, counts = [], Counter()
    for p, r in parents(rows, "node"):
        require(int(r["node"][5:]) == len(nodes) + 1, "G10 numbering changed")
        row = [p, r["id"], int(r["left"] or 0)]
        if p != -1 and not r["sample"]:
            c = candidates.pop(r["node"])
            d = decisions.pop(r["node"])
            require(r["id"] == c["id"] == d["id"], "candidate ID mismatch")
            flags = 0
            for j, name in enumerate(VIEWS):
                if int((d if j < 3 else c)[name]):
                    flags |= 1 << j
                    counts[name] += 1
            row += [
                flags,
                GATES.index(c["gate"]),
                int(c["original_genes"]),
                num(c["q1"]),
                num(c["gcf"]),
                num(c["min_without_one"]),
                num(c["pooled_q_ab"]),
                int(c["forced"]),
                int(c["passing_starts"]),
                "".join(str(VOTES.index(c[k])) for k in SUPPORT_FIELDS),
            ]
        nodes.append(row)
    require(not candidates and not decisions, "unused candidates")
    require(
        [counts[k] for k in VIEWS] == [11849, 2846, 2833, 11963, 11641, 2896, 2802],
        "unfamiliar research release",
    )
    emit(
        out,
        "g23",
        {
            "nodes": nodes,
            "views": VIEWS,
            "gates": GATES,
            "votes": VOTES,
            "tests": SUPPORT_FIELDS,
            "counts": counts,
            "cases": cases,
        },
    )
    controls(out, cases)


def controls(out, cases):
    groups = {r["test"]: r for r in gtable("inputs/matrix")}
    flags = {(r["test"], r["profile"], r["side"]): r for r in gtable("results/evidence")}
    tests = defaultdict(list)
    repeats = set()
    for r in table(G23.parent / "audits/reuse.tsv"):
        repeats.update(k for k in (r["same_unit_repeat"], r["same_runs_repeat"]) if k)
    require(len(repeats) == 141, "different repeated test count")
    for r in gtable("results/comparisons"):
        if r["primary"] != "1":
            continue
        key = r["test"]
        require(r["kind"] == "all" and r["profile"] == "main", "unexpected comparison scope")
        group = groups[key]
        trial = {
            k: r[k]
            for k in ("test", "peer", "policy", "branch", "projected", "verdict", "first", "second")
        }
        for k in ("x", "z", "y"):
            trial[k] = [int(v) for v in group[k].split(",") if v]
            require(len(trial[k]) == int(r[k]), "group count mismatch")
        trial["d"] = int(r["d"])
        if key in repeats:
            trial["reused"] = True
            repeats.remove(key)
        for side in ("left", "right"):
            z = flags[key, "main", side]
            trial[side] = {k: z[k] for k in ("vote", "half0", "half1")}
            trial[side].update({k: int(z[k]) for k in ("usable", "loci", "n0", "n1")})
            trial[side].update(
                {k: num(z[k]) for k in ("xz", "xy", "yz", "unresolved", "min_xz", "min_xy", "min_yz")}
            )
        tests[r["node"]].append(trial)
    require(
        not repeats and sum(map(len, tests.values())) == 2220 and len(tests) == len(cases) == 322,
        "incomplete cross-study controls",
    )
    for case in cases:
        require(len(tests[case["node"]]) == int(case["comparisons"]), "unaccounted comparison")
    emit(out, "evidence", tests)


def robustness(out):
    source = G23.parent / "g11"
    candidates = list(table(source / "tree.tsv.gz"))
    measurements = {r["node"]: r for r in table(source / "measurements.tsv.gz")}
    decisions = {r["node"]: r for r in table(source / "decisions.tsv.gz")}
    outcomes = {r["previous"]: r for r in table(source / "comparison.tsv")}
    register = {
        r["sample"]: r["id"] for r in gtable("inputs/scaffold") if r["sample"] or not r["parent"]
    }
    nodes = []
    for p, r in parents(candidates, "node"):
        key = r["node"]
        if r["sample"] or p < 0:
            nodes.append([p, register[r["sample"]], key])
        else:
            m, d = measurements.pop(key), decisions.pop(key)
            require(m["id"] == d["id"], "G11 identity drift")
            nodes.append(
                [
                    p,
                    d["id"],
                    key,
                    int(d["locus_review"]),
                    int(d["original_rule"]),
                    num(m["q1"]),
                    int(m["genes"]),
                    num(m["minimum"]),
                    d["tree_conflict"],
                    m["train0"],
                    m["train1"],
                    d["previous"],
                ]
            )
            if d["previous"] in outcomes:
                outcomes[d["previous"]].update({k: m[k] for k in ("train0", "train1", "broken")})
    require(not measurements and not decisions, "unused G11 measurements")
    for r in table(G23.parent / "audits/focus.tsv"):
        require(outcomes[r["node"]]["id"] == r["id"], "audit IDs")
        outcomes[r["node"]].update(
            {k: r[k] for k in ("kew4", "kew4_rivals", "same_neighbourhood", "g23_same_runs")}
        )
    emit(out, "g11", {"nodes": nodes, "cases": outcomes})


def public_accessions():
    items = {}
    for label, stem in SOURCES.items():
        for r in table(DATA / (stem + "_samples.tsv.gz")):
            source = r.get("accession", r.get("data_source", ""))
            # Restrict the public table to accession/code strings, never collector fields.
            parts = re.findall(r"\b[A-Z]{1,5}_?\d{5,15}(?:\.\d+)?\b", source)
            if re.fullmatch(r"[A-Z]{4}", source):
                parts = [source]
            elif label != "chen":
                parts = re.findall(
                    r"(?<![A-Za-z0-9])[A-Z]{1,5}_?\d{5,15}(?:\.\d+)?(?![A-Za-z0-9])", source
                )
            items[label, r["sample"]] = ", ".join(dict.fromkeys(parts))
    return items


def catalog(out, tel):
    lookup = public_accessions()
    records = []
    accepted = set()
    for r in table(ATLAS / "records.tsv"):
        if r["accepted_id"]:
            accepted.add(r["accepted_id"])
        records.append(
            [
                r["record"],
                r["sample"],
                r["unit"],
                r["study"],
                r["scientific_name"],
                r["ref_family"],
                r["ref_order"],
                r["match"],
                r["accepted_id"],
                bool(r["issue"]),
                lookup.pop((r["study"], r["sample"])),
                r["ref_discordance"] == "1",
            ]
        )
    require(
        len(records) == 30770 and len({r[2] for r in records}) == 22006 and not lookup,
        "unexpected material panel",
    )
    ranks = {r["latin"]: [r["zh"], r["source"], r["locator"]] for r in table(DATA / "zh_names.tsv")}
    labels = {
        t["latin"]: [t["label"]["zh"], t["aliases"], t["evidence"]]
        for t in tel["taxa"]
        if t["rank"] == "species"
    }
    emit(out, "catalog", {"rows": records, "ranks": ranks, "labels": labels})
    aliases = defaultdict(list)
    for path in sorted((DATA / "lexicon").glob("usage-*.tsv.gz")):
        for r in table(path):
            target = r["accepted_plant_name_id"]
            if target not in accepted or r["taxon_rank"] != "Species":
                continue
            if r["taxon_status"] not in ("Accepted", "Synonym"):
                continue
            aliases[target].append(
                [r["plant_name_id"], r["taxon_name"], r["taxon_authors"], r["ipni_id"]]
            )
    require(set(aliases) == accepted, "missing accepted name")
    for target, group in aliases.items():
        group.sort(key=lambda row: (row[0] != target, row[1], row[0]))
        require(group[0][0] == target, "accepted name absent")
    print(len(aliases), "WCVP targets,", sum(len(v) - 1 for v in aliases.values()), "synonyms")
    emit(out, "names", dict(sorted(aliases.items())))


def joint(out):
    records = list(table(ATLAS / "joint/nodes.tsv"))
    stability = {r["id"]: r for r in table(ATLAS / "stability.tsv")}
    stable = {r["id"] for r in table(ATLAS / "stable/nodes.tsv")}
    tested = {r["id"] for r in table(ATLAS / "tested/nodes.tsv")}
    nodes = []
    for p, r in parents(records):
        key = r["id"]
        s = stability.get(key)
        node = [p, key]
        if not r["sample"]:
            node += [
                r["source"],
                int(s["views"]) if s else None,
                key in stable,
                key in tested,
                s["matched_anchor"] if s else "",
            ]
        nodes.append(node)
    require(tested <= stable <= {r["id"] for r in records}, "non-nested views")
    emit(out, "joint", nodes)


def trees(out):
    fields = {
        "kew4": ("q1", "localPP"),
        "nuclear": ("q1", "pp1"),
        "chen": ("LPP",),
        "onekp": ("lpp_percent",),
        "dates": ("age154", "age247"),
    }
    for key, stem in {**SOURCES, "dates": "dates/tree"}.items():
        source = list(table(DATA / (stem + ".tsv.gz")))
        rows = []
        for p, r in parents(source):
            rows.append([p, r["id"], r["sample"], *[num(r[k]) for k in fields[key]]])
        emit(out, key, {"fields": fields[key], "rows": rows})


def tel_examples(out, tel):
    content = {
        k: tel[k]
        for k in (
            "tel",
            "release",
            "trees",
            "nodes",
            "taxa",
            "changes",
            "references",
            "events",
            "relations",
            "sources",
            "placements",
            "observations",
            "structures",
            "states",
            "reticulations",
        )
    }
    linked = {r["lineage"] for r in tel["events"] if "lineage" in r}
    content["lineages"] = [r for r in tel["lineages"] if r["id"] in linked]
    content["reconstructions"] = [r for r in tel["reconstructions"] if "tree" in r]
    nodes = {r["id"] for r in tel["nodes"]}
    content["metrics"] = [r for r in tel["metrics"] if r["target"] in nodes]
    # All displayed evidence locators remain attached to the original record ID.
    content["evidence"] = [{k: v for k, v in r.items() if k != "records"} for r in tel["evidence"]]
    # Preserve the OneKP figure's event sample scope independently of the nuclear tree.
    figure = list(table(DATA / "polyploidy/figure.tsv"))
    descendants = defaultdict(list)
    for r in reversed(figure):
        if r["sample"]:
            descendants[r["id"]].append(r["sample"])
        descendants[r["parent"]].extend(descendants[r["id"]])
    scope = {
        r["anchor"]: sorted(descendants[r["anchor"]])
        for r in content["lineages"]
        if r["genealogy"] == "gen.kp.figure"
    }
    content["figureSamples"] = {
        r["sample"]: r["printed"].removesuffix("_" + r["code"])
        for r in table(DATA / "polyploidy/samples.tsv")
    }
    content["figure"] = [[p, r["id"], r["sample"]] for p, r in parents(figure)]
    for r in table(DATA / "li23/materials.tsv"):
        content.setdefault("liSamples", {})[r["sample"]] = [r["scientific_name"], r["accession"]]
    plastid = list(table(DATA / "li23/tree.tsv"))
    content["li23"] = [
        [p, r["id"], r["sample"], num(r["bs_part"]), num(r["pp_part"])] for p, r in parents(plastid)
    ]
    for r in reversed(plastid):
        if r["sample"]:
            descendants[r["id"]].append(r["sample"])
        descendants[r["parent"]].extend(descendants[r["id"]])
    for r in content["lineages"]:
        if r["genealogy"] == "gen.li23":
            scope[r["anchor"]] = sorted(descendants[r["anchor"]])
    require(all(scope.get(r["anchor"]) for r in content["lineages"]), "unmapped event")
    known = set(content["figureSamples"]) | set(content["liSamples"])
    require(all(set(tips) <= known for tips in scope.values()), "unregistered event samples")
    content["scope"] = scope
    content["conflicts"] = {
        r["child"]: "ev." + r["id"]
        for r in table(DATA / "li23/events.tsv")
        if r["status"] == "type_conflict"
    }
    require(len(content["conflicts"]) == 3, "lost Li 2023 conflicting annotations")
    emit(out, "papers", content)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--public", action="store_true", help="rebuild public reviewed research tables, including the TEL index")
    parser.add_argument("--output", type=Path, default=PORTAL)
    args = parser.parse_args()
    out = args.output
    out.mkdir(parents=True, exist_ok=True)
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    from tools.export_review import export

    scaffold(out)
    robustness(out)
    export(out, emit, table, require)
    from tools.export_layers import export as export_layers
    from tools.export_histories import export as export_histories
    from tools.export_kew_profiles import export as export_kew
    emit(out, "layers", export_layers())
    for produce in (export_histories, export_kew):
        for stem, payload in produce().items():
            emit(out, stem, payload)
    from tools.export_research import write as write_research
    write_research(out, emit)
    if args.public:
        checksums(out)
        return
    joint(out)
    trees(out)
    # The original article views are an immutable 0.15.0 edition.
    tel = json.loads(gzip.decompress(Path("data/history/r20261226.20.tel.json.gz").read_bytes()))
    tel_examples(out, tel)
    catalog(out, tel)
    checksums(out)


def checksums(out):
    checks = []
    for path in sorted(out.iterdir()):
        if path.name.endswith((".json.gz", ".tsv")):
            raw = gzip.decompress(path.read_bytes()) if path.suffix == ".gz" else path.read_bytes()
            checks.append(f"{digest(raw)}  {path.name.removesuffix('.gz')}")
    (out / "SHA256SUMS").write_text("\n".join(checks) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
