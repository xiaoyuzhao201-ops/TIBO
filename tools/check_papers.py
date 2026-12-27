"""Read-only audit for TIBO r20261226.20. Run from the repository root.

python3 -IB tools/check_papers.py
    Public JSON/TSV exports, topology, identifiers, source and event semantics.
    Needs only the Python standard library. No network.
python3 -IB tools/check_papers.py --local
    Also needs the local, frozen TEL release, study extracts and original tables in data/.
    build/research/current.tel.json is checked if available. No large upstream archives needed.
python3 -IB tools/check_papers.py --models
    Also check actual JavaScript model and event links via the adjacent check_papers.mjs
    using Node >= 22, without a browser or npm packages. Options can be combined.
This checks recorded sources and URL structure, not third-party link availability or research validity.
"""

import argparse
import csv
import gzip
import hashlib
import json
import re
import subprocess
from collections import Counter, defaultdict
from functools import lru_cache
from pathlib import Path
from urllib.parse import urlsplit

PUBLIC = Path("site/data")
LOCAL = Path("data")
FROZEN = "0b752e9312ad184e970318f409e0fc588a737cf908e1d10f894318e1a9978344"
GENEALOGY = {"gen.kp.figure": "figure", "gen.li23": "li23"}
DIRECT = {"ma10": 6, "ma07": 6, "h0": 1, "figure": 244, "li23": 5}
VIEWS = {
    "g25work",
    "g25strict",
    "g24work",
    "g24strict",
    "working",
    "challenged",
    "replicated",
    "published",
    "genetic",
    "both",
    "local",
    "candidate",
    "g11loci",
    "g11original",
    "joint",
    "stable",
    "tested",
    "kew4",
    "nuclear",
    "chen",
    "onekp",
    "ch18",
    "dates",
    "pa70",
    "ma07",
    "ma10",
    "pa14",
    "figure",
    "li23",
    "h0",
    "h1",
    "h2",
}


def require(ok, *context):
    if not ok:
        raise ValueError(" | ".join(map(str, context)))


def index(rows, field="id"):
    d = {r[field]: r for r in rows}
    require(len(d) == len(rows) and all(d), "Missing or duplicate key", field)
    return d


def source_json(name):
    return json.loads((LOCAL / (name + ".json")).read_bytes())


def table(name):
    with (LOCAL / name).open("r", encoding="utf-8-sig", newline="") as inp:
        return list(csv.DictReader(inp, delimiter="\t"))


def data(name):
    return json.loads(gzip.decompress((PUBLIC / (name + ".json.gz")).read_bytes()))


def hashes():
    lines = (PUBLIC / "SHA256SUMS").read_text().splitlines()
    names = set()
    for line in lines:
        digest, name = line.split()
        require(name not in names and Path(name).name == name, "manifest key", name)
        names.add(name)
        raw = (
            (PUBLIC / name).read_bytes()
            if name.endswith(".tsv")
            else gzip.decompress((PUBLIC / (name + ".gz")).read_bytes())
        )
        require(hashlib.sha256(raw).hexdigest() == digest, "hash mismatch", name)
    require(
        names
        >= {
            "papers.json",
            "review.json",
            "regions.json",
            "atlas25.json",
            "g23.json",
            "g11.json",
            "joint.json",
            "catalog.json",
            "onekp.json",
            "dates.json",
            "nuclear.json",
            "chen.json",
            "kew4.json",
        },
        "incomplete data manifest",
    )
    print("Verified uncompressed SHA-256 entries", len(names))


def check_sources(d, idx):
    sources, evidence = idx["sources"], idx["evidence"]
    kinds = Counter()
    for key, r in sources.items():
        url = r["url"]
        u = urlsplit(url)
        require(
            r["license"] and r["title"] and r["locator"] and not re.search(r"\s", url), "source", key
        )
        if u.scheme == "https":
            require(u.hostname and u.path and not u.username and not u.password, "source URL", key)
            if u.hostname == "doi.org":
                require(
                    u.path == "/" + r["locator"] and re.fullmatch(r"10\.[0-9]+/\S+", r["locator"]),
                    "DOI",
                    key,
                )
                kinds["DOI"] += 1
            else:
                require(url == r["locator"], "source locator", key)
                kinds["other HTTPS"] += 1
        else:
            require(url.startswith("urn:tibo:") and url == r["locator"], "internal locator", key)
            kinds["internal URN"] += 1
        require(set(r.get("dependsOn", [])) <= sources.keys(), "source dependency", key)
    for key in sources:

        def trace(at, path):
            require(at not in path, "circular source dependencies", path, at)
            for nxt in sources[at].get("dependsOn", []):
                trace(nxt, path + [at])

        trace(key, [])
    for k, r in evidence.items():
        require(
            r["source"] in sources
            and r["where"].strip()
            and all(r["note"].get(a) for a in ("zh", "en")),
            "evidence source",
            k,
        )
    refs = Counter()

    def visit(item):
        if isinstance(item, list):
            for r in item:
                visit(r)
        elif isinstance(item, dict):
            for k, v in item.items():
                if k == "evidence":
                    require(
                        v and len(v) == len(set(v)) and set(v) <= evidence.keys(),
                        "missing evidence",
                        item.get("id"),
                        v,
                    )
                    refs.update(v)
                else:
                    visit(v)

    for k, v in d.items():
        if k != "evidence":
            visit(v)
    require(set(d["conflicts"].values()) <= evidence.keys(), "dangling conflict citation")
    refs.update(d["conflicts"].values())
    print(
        "Source locators",
        dict(kinds),
        "evidence records",
        len(evidence),
        "linked by exported fields",
        len(refs),
        "references",
        sum(refs.values()),
    )
    print(
        "Unused evidence records in subset",
        len(set(evidence) - refs.keys()),
        "(archive contains other research)",
    )


def check_links(d, idx):
    e = idx["events"]
    require(
        len(e) == 285 and Counter(x["knowledge"] for x in e.values()) == {"A": 19, "B": 265, "C": 1},
        "event counts",
    )
    for k, r in e.items():
        require(
            all(r[field][lang].strip() for field in ("title", "gap", "claim") for lang in ("en", "zh")),
            "incomplete event",
            k,
        )
        require(r["evidence"] and 0 <= r["level"] <= 4, "event metadata", k)
        for key in ("taxa", "changes", "observations"):
            require(set(r.get(key, [])) <= idx[key].keys(), "dangling event reference", k, key)
        for o in r.get("observations", []):
            o = idx["observations"][o]
            require(o["taxon"] in r["taxa"], "wrong observation taxon", k)
            if "material" in o:
                require(o["material"] in r["organisms"], "wrong material", k)
        if r.get("source"):
            require(
                r["source"] in {idx["evidence"][v]["source"] for v in r["evidence"]}, "event source", k
            )
        require((r["knowledge"] == "A") == bool(r.get("changes")), "knowledge vs change", k)
    for k, r in idx["relations"].items():
        require(r["from"] != r["to"] and {r["from"], r["to"]} <= e.keys(), "event relation", k)
    for k, r in idx["observations"].items():
        require(r["taxon"] in idx["taxa"], "observation taxon", k)
    for k, r in idx["changes"].items():
        ref = idx["references"][r["reference"]]
        require(
            r["system"] == "0-based-half-open"
            and r["orientation"] == "+"
            and ref["length"]
            and 0 <= r["start"] < r["end"] <= ref["length"]
            and r["end"] == r["start"] + 1
            and r["before"] != r["after"]
            and all(r[a]["type"] == "literal" for a in ("before", "after")),
            "delta scope",
            k,
        )
    counts = Counter(x for r in e.values() for x in r.get("changes", []))
    require(
        set(counts) == {k for k, r in idx["changes"].items() if r["meaning"] == "inferred"}
        and set(counts.values()) == {1}
        and idx["changes"].keys() - set(counts) == {"ath.delta.815", "ath.delta.816"},
        "do not turn adjacent observations into two events",
    )
    for k, r in idx["structures"].items():
        require(
            set(r["references"]) <= idx["references"].keys()
            and set(r.get("events", [])) <= e.keys()
            and set(r.get("observations", [])) <= idx["observations"].keys(),
            "structure links",
            k,
        )
        if "nestedIn" in r:
            require(r["nestedIn"] in idx["structures"], "nesting", k)
        if "reportedPoint" in r:
            require(r["reportedPoint"]["reference"] in r["references"], "point", k)
    require(idx["references"]["willow.ref"]["length"] is None, "unknown length must not be zero")
    require(
        {k for k, r in idx["states"].items() if r["value"]["type"] == "unknown"}
        == {"state.fama.13", "state.fama.16"},
        "unknown FAMA state",
    )
    for k, r in idx["states"].items():
        require(set(r.get("observations", [])) <= idx["observations"].keys(), "state observations", k)
        if "reconstruction" in r:
            m = idx["reconstructions"][r["reconstruction"]]
            require(
                idx["nodes"][r["subject"]]["tree"] == m["tree"]
                and set(r["value"]["values"]) <= set(m["states"]),
                "model scope",
                k,
            )
    for k, r in idx["metrics"].items():
        require(r["target"] in idx["nodes"] and r["method"] and r["definition"], "metric", k)
    for r in d["reticulations"]:
        require(
            all(idx["nodes"][r[x]]["tree"] == r["tree"] for x in ("donor", "recipient"))
            and 0 < r["gamma"] < 1,
            "network",
            r["id"],
        )
    print(
        "Verified event references and scope",
        len(e),
        "events,",
        len(idx["relations"]),
        "relations,",
        len(counts),
        "mapped changes, 2 observation-only differences",
    )


def topology(records, label):
    parents, samples, children = {}, {}, defaultdict(list)
    for node, parent, sample in records:
        require(node not in parents and (not parent or parent in parents), "tree order", label, node)
        parents[node] = parent
        if sample:
            samples[node] = sample
        if parent:
            children[parent].append(node)
    require(
        len(set(samples.values())) == len(samples)
        and set(samples) == parents.keys() - children.keys()
        and sum(not v for v in parents.values()) == 1,
        "tree consistency",
        label,
    )

    @lru_cache(None)
    def tips(node):
        if node in samples:
            return frozenset([samples[node]])
        return frozenset().union(*(tips(s) for s in children[node]))

    return parents, {node: tips(node) for node in parents}


def matrix(rows):
    for i, (p, key, sample, *_) in enumerate(rows):
        require(-1 <= p < i, "parent index", key)
        yield key, rows[p][1] if p >= 0 else None, sample


def check_positions(d, idx):
    trees = {}
    for key in idx["trees"]:
        rows = ((r["id"], r["parent"], r.get("taxon")) for r in d["nodes"] if r["tree"] == key)
        parents, desc = topology(rows, key)
        require(set().union(*desc.values()) <= idx["taxa"].keys(), "tree taxa", key)
        trees[key] = parents, desc
    for key, metadata in (("figure", "figureSamples"), ("li23", "liSamples")):
        parents, desc = topology(matrix(d[key]), key)
        require(set().union(*desc.values()) == d[metadata].keys(), "figure sample ID set", key)
        trees[key] = parents, desc
    other = topology(matrix(data("onekp")["rows"]), "onekp")[1]
    crown = trees["figure"][1]["fig8-n0760"]
    require(
        len(crown) == 692
        and len(other) == 1383
        and Counter(other.values()) == Counter(t for t in trees["figure"][1].values() if t <= crown),
        "OneKP nuclear vs original figure clades",
    )
    loc = defaultdict(list)
    for p in d["placements"]:
        require(p["event"] in idx["events"], "placement", p["id"])
        for node in p["nodes"]:
            key = p["tree"]
            require(trees[key][0][node], "placement has no parent", node)
            loc[key].append((node, p["event"]))
            scope = trees[key][1][node]
            declared = set(idx["events"][p["event"]]["taxa"])
            allowed = {"s05", "s07", "s08"} if p["id"] == "p.ma10.e05" else set()
            require(
                scope - declared == allowed and not declared - scope,
                "illustrated vs claimed taxa",
                p["id"],
                scope,
                declared,
            )
            if allowed:
                print("Illustration exceeds author scope", p["id"], sorted(allowed))
    require(
        len(d["conflicts"]) == 3
        and set(d["conflicts"].values()) == {"ev.li23-inv6", "ev.li23-inv7", "ev.li23-inv8"},
        "Li conflicts",
    )
    for node, proof in d["conflicts"].items():
        require(
            node in trees["li23"][0]
            and node in idx["evidence"][proof]["note"]["en"]
            and proof[3:] not in idx["events"],
            "conflict is outside event count",
            node,
        )
    seen = set()
    for e in d["events"]:
        if "lineage" not in e:
            continue
        lin = idx["lineages"][e["lineage"]]
        key = GENEALOGY[lin["genealogy"]]
        anchor = lin["anchor"]
        require(e["location"] == "incoming" and trees[key][0][anchor], "figure incoming edge", e["id"])
        require(sorted(trees[key][1][anchor]) == sorted(d["scope"][anchor]), "descendant set", e["id"])
        loc[key].append((anchor, e["id"]))
        seen.add(lin["id"])
    require(
        seen == idx["lineages"].keys()
        and set(d["scope"]) == {r["anchor"] for r in idx["lineages"].values()},
        "unused or missing lineage scope",
    )
    require({k: len(v) for k, v in loc.items()} == DIRECT, "placements by view")
    require(sum(len({a for a, b in v}) for v in loc.values()) == 256, "placement nodes")
    print(
        "Direct event occurrences by source tree",
        DIRECT,
        "distinct events",
        len({e for a in loc.values() for _, e in a}),
    )
    print(
        "Checked 1,383 one-to-one nuclear clade memberships against 692 flowering-plant tips in original OneKP figure"
    )
    excluded = set(VIEWS) - set(trees)
    for view in ("g23", "g11", "joint", "kew4", "nuclear", "onekp", "chen", "dates"):
        raw = data(view)
        rows = raw if view == "joint" else raw["nodes"] if view in ("g23", "g11") else raw["rows"]
        ids = {row[1] for row in rows}
        require(
            not ids.intersection({a for x in loc.values() for a, _ in x}), "event ID leaks into", view
        )
    require(
        excluded
        == {
            "g25work",
            "g25strict",
            "g24work",
            "g24strict",
            "working",
            "challenged",
            "replicated",
            "published",
            "genetic",
            "both",
            "local",
            "candidate",
            "g11loci",
            "g11original",
            "joint",
            "stable",
            "tested",
            "kew4",
            "nuclear",
            "chen",
            "onekp",
            "dates",
        },
        "missing view",
    )
    print(
        "No direct event node IDs leak to", len(excluded), "other views, including all filtered subsets"
    )
    return trees


def check_original(d, idx, trees):
    backup = LOCAL / "history/r20261226.20.tel.json.gz"
    raw = gzip.decompress(backup.read_bytes())
    require(hashlib.sha256(raw).hexdigest() == FROZEN, "unexpected frozen edition")
    tel = json.loads(raw)
    build = Path("build/research/current.tel.json")
    if build.exists():
        current = json.loads(build.read_bytes())
        if current.get("release") == "r20261227.21":
            for key in ("sources", "evidence"):
                current[key] = current[key][:len(tel[key])]
            current = {k: current[k] for k in tel}
            current.update(release=tel["release"], tel=tel["tel"])
        require(current == tel, "build does not preserve frozen data")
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
    ):
        require(d[k] == tel[k], "frozen records changed", k)
    for k, subset in (
        (
            "lineages",
            [r for r in tel["lineages"] if r["id"] in {e.get("lineage") for e in tel["events"]}],
        ),
        ("metrics", [r for r in tel["metrics"] if r["target"] in idx["nodes"]]),
        ("reconstructions", [r for r in tel["reconstructions"] if "tree" in r]),
        (
            "evidence",
            [{field: v for field, v in r.items() if field != "records"} for r in tel["evidence"]],
        ),
    ):
        require(subset == d[k], "frozen subset", k)
    organisms = index(tel["organisms"])
    for o in d["observations"]:
        if "material" in o:
            require(organisms[o["material"]]["taxon"] == o["taxon"], "material taxon", o["id"])
    traits = index(tel["traits"])
    for s in d["states"]:
        require(
            s["subject"] in (idx["nodes"].keys() | idx["taxa"].keys() | organisms.keys())
            and s["trait"] in traits,
            "unresolved frozen subject/trait",
            s["id"],
        )
    for g in tel["genealogies"]:
        if g["id"] not in GENEALOGY:
            continue
        for kind in ("tree", "sample"):
            require(
                hashlib.sha256(Path(g[kind + "File"]).read_bytes()).hexdigest() == g[kind + "Digest"],
                "frozen file digest",
                g["id"],
                kind,
            )
    print(
        "Frozen TEL",
        tel["release"],
        "verified",
        FROZEN,
        "current build",
        "matched" if build.exists() else "absent",
    )
    for group, rows in source_json("claims").items():
        for r in rows:
            require(idx[group][r["id"]] == r, "original claims", group, r["id"])
    for group, rows in source_json("sources").items():
        for r in rows:
            # The TEL generation adds a dependency to zuntini and expands zenodo scope.
            original = idx[group][r["id"]]
            changes = {k for k in set(original) | set(r) if original.get(k) != r.get(k)}
            allowed = {"zuntini": {"dependsOn"}, "zenodo": {"scope"}}.get(r["id"], set())
            require(changes <= allowed, "original source metadata", r["id"], changes)
    for tree in source_json("trees"):
        key = tree["id"]

        def walk(v, parent=None, key=key):
            name, kids = (v[0], v[1:]) if isinstance(v, list) else (v, [])
            node = key + "." + name
            require(trees[key][0][node] == parent, "source tree parent", node, parent)
            for child in kids:
                walk(child, node)

        if "shape" in tree:
            walk(tree.pop("shape"))
        require(idx["trees"][key] == tree, "tree metadata", key)
    verified = {e["id"] for e in source_json("claims")["events"]}
    for key, file in (("figure", "polyploidy/figure.tsv"), ("li23", "li23/tree.tsv")):
        rows = table(file)
        require(
            topology(((r["id"], r["parent"] or None, r["sample"]) for r in rows), file) == trees[key],
            "incoming edges / descendant sets",
            file,
        )
        if key == "li23":
            for r, site in zip(rows, d[key]):
                require(
                    r["id"] == site[1]
                    and [float(r[k]) if r[k] else None for k in ("bs_part", "pp_part")] == site[3:],
                    "Li support or missingness",
                    r["id"],
                )
    raw = {
        m["sample"]: m["printed"].removesuffix("_" + m["code"]) for m in table("polyploidy/samples.tsv")
    }
    require(raw == d["figureSamples"], "OneKP printed sample names")
    raw = {m["sample"]: [m["scientific_name"], m["accession"]] for m in table("li23/materials.tsv")}
    require(raw == d["liSamples"], "Li sample accessions")
    markers = table("polyploidy/markers.tsv")
    require(
        Counter(m["style"] for m in markers) == {"red": 59, "yellow": 185, "square": 15},
        "marker inventory",
    )
    links = index(table("polyploidy/links.tsv"), "index")
    stars = Counter(m["node"] for m in markers if m["style"] != "square")
    require(Counter(stars.values()) == {1: 232, 2: 6}, "shared figure edges")
    for row in markers:
        if row["style"] == "square":
            continue
        key = "kp19.wgd." + row["index"].zfill(3)
        e = idx["events"][key]
        lin = idx["lineages"][e["lineage"]]
        proof = idx["evidence"]["ev." + key]
        link = links[row["index"]]
        require(
            e["reportedAs"] == row["code"] == link["code"]
            and e["kind"] == "wgd"
            and lin["anchor"] == row["node"]
            and int(row["descendants"]) == len(d["scope"][row["node"]])
            and "ev." + key in e["evidence"]
            and row["node"] in proof["where"]
            and "row " + row["table_row"] + "," in proof["where"],
            "OneKP figure/table",
            key,
        )
        require(
            (stars[row["node"]] > 1) == ("先后顺序未定" in e["gap"]["zh"]), "unordered markers", key
        )
        require((row["style"] == "red") == ("红星" in proof["note"]["zh"]), "WGD marker color", key)
        verified.add(key)
    withheld = []
    for row in table("li23/events.tsv"):
        key = row["id"]
        node = row["child"]
        proof = idx["evidence"]["ev." + key]
        tips = {f"li23-s{n:02d}" for n in range(int(row["start"]), int(row["end"]) + 1)}
        require(
            trees["li23"][0][node] == row["parent"]
            and trees["li23"][1][node] == tips
            and node in proof["note"]["en"]
            and "Text " + row["text_type"] + ", legend " + row["legend_type"] + "."
            in proof["note"]["en"],
            "Li text/legend reference",
            key,
        )
        if row["status"] == "type_conflict":
            require(
                row["text_type"] != row["legend_type"] and key not in idx["events"],
                "unresolved Li case",
                key,
            )
            require(d["conflicts"][node] == "ev." + key, "wrong conflict anchor", key)
            withheld.append(key)
            continue
        e = idx["events"][key]
        require(
            row["text_type"] == row["legend_type"]
            and idx["lineages"][e["lineage"]]["anchor"] == node
            and e["kind"] == "inversion"
            and "ev." + key in e["evidence"],
            "Li event",
            key,
        )
        verified.add(key)
    require(len(withheld) == 3, "Li conflict count")
    print("Checked 259 OneKP symbols, including 15 non-WGD squares and 6 unordered double edges")
    print("Checked all 8 Li markers, withheld conflicting types", withheld)
    for row in table("pedigrees.tsv"):
        suffix = "" if row["s1_row"] == "238" else "." + row["s1_row"]
        delta = idx["changes"]["ath.delta" + suffix]
        obs = idx["observations"]["ath.obs" + suffix]
        ref = idx["references"][delta["reference"]]
        key = "ath.change" + suffix
        require(
            (delta["start"], delta["end"], delta["before"]["value"], delta["after"]["value"])
            == (int(row["start"]), int(row["end"]), row["ref"], row["alt"])
            and delta["end"] == int(row["pos"])
            and ref["length"] == int(row["contig_length"])
            and ref["accession"].endswith("#S2/" + row["chrom"])
            and delta["external"] == "S1 line " + row["s1_row"] + ", S2 line " + row["s2_line"]
            and obs["material"] == "ath.ma" + row["ma_line"]
            and obs["value"] == "alt." + row["alt"].lower(),
            "original pedigree difference",
            key,
        )
        if row["disposition"] == "linked_pair":
            require(
                key not in idx["events"] and delta["meaning"] == "observed", "paired observation", key
            )
        else:
            e = idx["events"][key]
            require(
                e["changes"] == [delta["id"]] and e["observations"] == [obs["id"]],
                "pedigree association",
                key,
            )
            verified.add(key)
    natural = source_json("natural_marker")
    ref = idx["references"]["willow.ref"]
    structure = idx["structures"]["willow.report"]
    require(
        all(ref[k] == natural["reference"][k] for k in ("length", "assembly", "version"))
        and ref["region"] == natural["reference"]["chromosome"]
        and structure["reportedPoint"]["position"] == natural["reference"]["position_as_published"]
        and structure["stateBefore"]["value"] == natural["hypothesis"]["before"]
        and structure["stateAfter"]["value"] == natural["hypothesis"]["after"]
        and structure["events"] == ["willow.change"]
        and not natural["tel_change"],
        "willow scope",
    )
    verified.add("willow.change")
    architecture = source_json("inversion")["architecture"]
    require(
        idx["structures"]["inv.map1"]["size"]["value"] == architecture["large"]["reported_length_bp"]
        and idx["structures"]["inv.map2"]["size"]
        == {
            "value": architecture["small"]["approximate_length_kb"],
            "precision": "approximate",
            "unit": "kb",
        }
        and idx["structures"]["inv.map2"]["nestedIn"] == "inv.map1"
        and {r["to"] for r in d["relations"] if r["from"] == "inv0" and r["predicate"] == "includes"}
        == {"inv1", "inv2"},
        "nested inversion interpretation",
    )
    verified.update(["inv0", "inv1", "inv2"])
    require(verified == idx["events"].keys(), "event accounting", idx["events"].keys() - verified)
    print(
        "Matched all 285 event IDs to local extracts, all 21 pedigree differences and willow/nested inversion records"
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--local", action="store_true", help="include frozen data and local extracts")
    parser.add_argument(
        "--models", action="store_true", help="include actual JS model and link checks via Node"
    )
    args = parser.parse_args()
    hashes()
    d = data("papers")
    idx = {
        k: index(rows)
        for k, rows in d.items()
        if isinstance(rows, list) and rows and isinstance(rows[0], dict)
    }
    require(d["release"] == "r20261226.20" and d["tel"] == "0.15.0", "unsupported edition")
    check_sources(d, idx)
    check_links(d, idx)
    trees = check_positions(d, idx)
    if args.local:
        check_original(d, idx, trees)
    if args.models:
        print("Checking site JavaScript models and HTML fragments", flush=True)
        subprocess.run(["node", str(Path(__file__).with_suffix(".mjs"))], check=True)
    print("PASS. Offline only. No requests to external URLs or inference from primary biological data.")


if __name__ == "__main__":
    main()
