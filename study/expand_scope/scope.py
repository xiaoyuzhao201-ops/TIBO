"""G28 optional-member coverage. Numeric loci enter only as unordered tip sets."""

import argparse
import csv
import gzip
import io
import json
import re
from collections import Counter, defaultdict
from contextlib import contextmanager
from hashlib import sha256
from pathlib import Path

FOCUS = "i10-n00065"
PEERS = {"nuclear": "z24-loci", "onekp": "onekp-loci", "chen": "chen-loci"}
LAYERS = ("working", "strict")


def require(ok, text):
    if not ok:
        raise ValueError(text)


def signature(values):
    return sha256("\0".join(sorted(values)).encode("ascii")).hexdigest()[:20]


def rows(path):
    with gzip.open(path, "rt", encoding="ascii", newline="") as stream:
        yield from csv.DictReader(stream, delimiter="\t")


@contextmanager
def write_table(path, fields):
    with (
        path.open("wb") as file,
        gzip.GzipFile(filename="", fileobj=file, mode="wb", mtime=0) as raw,
        io.TextIOWrapper(raw, encoding="ascii", newline="") as text,
    ):
        writer = csv.writer(text, delimiter="\t", lineterminator="\n")
        writer.writerow(fields.split())
        yield writer.writerow


def read_panel(folder, panel, source, n):
    """No parsing of nested parentheses. Remove order immediately."""
    base = folder / panel
    manifest = (base / "manifest.tsv").read_bytes()
    require(sha256(manifest).hexdigest() == source["manifest_sha256"], "manifest changed")
    index = csv.DictReader(manifest.decode("ascii").splitlines(), delimiter="\t")
    digest, unordered = sha256(), sha256()
    masks = [0] * (n + 1)
    ids = []
    with gzip.open(base / "topologies.tsv.gz", "rb") as f:
        header = f.readline()
        digest.update(header)
        require(header == b"locus\ttree\n", "numeric table header")
        for i, (line, r) in enumerate(zip(f, index, strict=True)):
            digest.update(line)
            locus, text = line.split(b"\t")
            leaves = sorted(map(int, re.findall(rb"[0-9]+", text)))
            require(
                locus.decode("ascii") == r["locus"]
                and min(leaves) > 0
                and len(leaves) == len(set(leaves)) == int(r["tips"]),
                "bad leaf count",
            )
            registered = [a for a in leaves if a <= n]
            require(len(registered) == int(r["reference"]), "reference tip count")
            for a in registered:
                masks[a] |= 1 << i
            unordered.update(locus + b"\t" + ",".join(map(str, leaves)).encode("ascii") + b"\n")
            ids.append(locus.decode("ascii"))
    require(
        digest.hexdigest() == source["numeric_sha256"] and len(ids) == source["loci"],
        "numeric checksum",
    )
    return ids, masks, unordered.hexdigest()


def incidence(study):
    incidence = {r["record"]: r for r in rows(study / "voucher2/incidence.tsv.gz")}
    belonging = {}
    extras = {}
    blocks = {}
    anchor = {}
    registered = defaultdict(dict)
    for r in rows(study / "g28/results/units.tsv.gz"):
        unit = r["unit"]
        members = r["records"].split(",")
        require(unit == "tbu" + signature(members), "unit checksum")
        by_study = {}
        for record in members:
            s = incidence[record]["study"]
            tip = int(incidence[record]["tip"])
            require(
                s not in by_study and record not in belonging and tip not in registered[s],
                "unit, record or tip repeated",
            )
            registered[s][tip] = record
            belonging[record] = unit
            by_study[s] = tip
        if r["anchor"]:
            left = by_study.pop("kew4")
            require(registered["kew4"][left] == r["anchor"], "wrong anchor")
            anchor[left] = by_study
        else:
            require("kew4" not in by_study and r["block"], "wrong extra")
            extras[unit] = by_study
            blocks[unit] = r["block"]
    require(
        len(incidence) == 30770
        and incidence.keys() == belonging.keys()
        and len(extras) == 1530
        and len(anchor) == 20475,
        "population",
    )
    for s, d in registered.items():
        require(set(d) == set(range(1, len(d) + 1)), "noncontiguous tip codes")
    edges = defaultdict(dict)
    for r in rows(study / "g27/g23/inputs/matching.tsv.gz"):
        s, p = r["peer"], r["policy"]
        if p not in ("literal_runs", "same_unit"):
            continue
        left, tip = int(r["left"]), int(r["right"])
        require(
            anchor[left][s] == tip
            and left not in edges[s, p]
            and incidence[registered[s][tip]]["sample"] == r["peer_sample"],
            "G27 edge",
        )
        edges[s, p][left] = tip
    for s in PEERS:
        require({k: v[s] for k, v in anchor.items() if s in v} == edges[s, "same_unit"], "G27 coverage")
    return registered, belonging, extras, blocks, edges


def bands(row, sets, blocks, block_sizes):
    """Check the exact single-target chain, including all nontrivial dependencies."""
    chain = [tuple(sets[k] for k in x.split("/")) for x in row["bands"].split(",")]
    first, last = chain[0][0], chain[-1][1]
    ways = 1
    steps = []
    for i, (low, high) in enumerate(chain):
        require(low <= high and (not i or low == chain[i - 1][1]), "non-contiguous bands")
        floating = high - low
        ids = {blocks[u] for u in floating}
        require(sum(block_sizes[b] for b in ids) == len(floating), "partial floating block")
        ways += (1 << len(ids)) - 1
        if ids:
            steps.append(len(ids))
    require(ways == int(row["ways"]) and first < last, "G28 solution count")
    require((ways < 1 << sum(steps)) == (len(steps) > 1), "G28 dependency flag")
    return first, last, steps


def scope(study, registered, belonging, blocks):
    tree = list(rows(study / "g27/g23/inputs/scaffold.tsv.gz"))
    child = defaultdict(list)
    for r in tree:
        if r["sample"]:
            require(registered["kew4"][int(r["left"])] == r["id"], "G10 mismatch")
        if r["parent"]:
            child[r["parent"]].append(r["node"])
    require(len(tree) == 40949 and all(len(x) == 2 for x in child.values()), "G10 scaffold")
    focus = set()
    units = set()
    for r in tree:
        node = r["node"]
        if node == FOCUS or r["parent"] in focus:
            focus.add(node)
            if r["sample"]:
                units.add(belonging[r["id"]])
    selected = {
        r["unit"]
        for r in rows(study / "g29/trees/nodes.tsv.gz")
        if r["view"] == "g28_working" and r["unit"]
    }
    require(len(units) == 301 and len(selected) == 362 and units <= selected, "frozen study subset")
    retained = {
        layer: {
            r["source"]: r["id"]
            for r in rows(study / f"g33/results/{layer}.tsv.gz")
            if r["parent"] and not r["sample"]
        }
        for layer in LAYERS
    }
    sets = {}
    for r in rows(study / "g28/results/sets.tsv.gz"):
        u = set(filter(None, r["units"].split(",")))
        require(len(u) == int(r["n"]) and u <= blocks.keys(), "extra set")
        sets[r["key"]] = u
    targets = {}
    steps_by_target = {}
    block_sizes = Counter(blocks.values())
    for r in rows(study / "g28/results/claims.tsv.gz"):
        if r["status"] != "many":
            continue
        layer, node = r["layer"], r["node"]
        low, high, steps = bands(r, sets, blocks, block_sizes)
        steps_by_target[layer, node] = steps
        optional = high - low
        require(
            low < high and len(optional) == int(r["max_units"]) - int(r["min_units"]), "G28 interval"
        )
        if node == FOCUS:
            require(low | units == selected and r["low"] == "tbg9001cf3c9c7a34b7321b", "G29 low")
            require(int(r["ways"]) == 1 << len({blocks[u] for u in optional}), "focal blocks")
        kept = retained[layer].get(node)
        if kept:
            require(kept == r["target"], "G33 target")
        targets[layer, node] = (int(bool(kept)), int(node in focus), optional)
    return tree, child, targets, steps_by_target


def combine(left, right):
    """Registered count, mask with >=1 visible, mask with >=2 visible."""
    n, a, b = left
    m, c, d = right
    return n + m, a | c, b | d | (a & c)


def zones(tree, child, references, masks):
    zero = (0, 0, 0)
    down = {}
    split = {}
    for r in reversed(tree):
        node = r["node"]
        if r["sample"]:
            tip = references.get(int(r["left"]))
            down[node] = (1, masks[tip], 0) if tip else zero
        else:
            down[node] = combine(*(down[k] for k in child[node]))
            observed = [k for k in child[node] if down[k][0]]
            if down[node][0] >= 2:
                split[node] = node if len(observed) == 2 else split[observed[0]]
    up = {tree[0]["node"]: zero}
    rings = {tree[0]["node"]: []}
    for r in tree:
        node = r["node"]
        if r["sample"]:
            continue
        left, right = child[node]
        for v, s in ((left, right), (right, left)):
            up[v] = combine(up[node], down[s])
            rings[v] = ([s] + rings[node][:1]) if down[s][0] else rings[node]
        p = r["parent"]
        if not p:
            continue
        a, b = down[left], down[right]
        c = down[next(s for s in child[p] if s != node)]
        d = up[p]
        n1, n2 = (rings[node] + ["", ""])[:2]
        first, second = down.get(n1, zero), down.get(n2, zero)
        ingroup, exterior = down[node], up[node]
        inside = ingroup[2] & exterior[1]
        outside = ingroup[1] & exterior[2]
        direct_in = a[1] & b[1] & c[1]
        direct_out = ingroup[1] & c[1] & d[1]
        near_in = a[1] & b[1] & first[1]
        near_out = ingroup[1] & first[1] & second[1]
        projected_in = 0
        if node in split:
            lo, hi = child[split[node]]
            projected_in = down[lo][1] & down[hi][1] & c[1]
        require(
            (direct_in | near_in | projected_in) & ~inside == 0
            and direct_in & ~projected_in == 0
            and (direct_out | near_out) & ~outside == 0,
            "impossible projected coverage",
        )
        yield (
            node,
            (left, right, a[0], b[0], c[0], d[0], n1, n2, first[0], second[0], split.get(node, "")),
            (
                inside,
                outside,
                direct_in,
                direct_out,
                near_in,
                near_out,
                direct_in & direct_out,
                near_in & near_out,
                direct_out & near_out,
                projected_in,
                projected_in & direct_out,
            ),
        )


def count_panel(
    key,
    peer,
    occupancy,
    tree,
    child,
    targets,
    extras,
    blocks,
    registered,
    refs,
    put,
    profile,
    rollup,
    focus,
):
    loci, masks, _ = occupancy
    even = sum(1 << i for i in range(0, len(loci), 2))
    for node, region, tests in zones(tree, child, refs, masks):
        needed = False
        for layer in LAYERS:
            if (layer, node) not in targets:
                continue
            keep, local, optional = targets[layer, node]
            if not needed:
                profile((node, key, *region))
                needed = True
            flags = Counter()
            for unit in sorted(optional):
                ref = extras[unit].get(peer)
                if ref is None:
                    continue
                seen = masks[ref]
                observed = [(seen & mask).bit_count() for mask in tests]
                direct = seen & tests[3]
                near = seen & tests[5]
                shared = seen & tests[8]
                even_count = (shared & even).bit_count()
                row = (
                    layer,
                    node,
                    keep,
                    local,
                    unit,
                    blocks[unit],
                    key,
                    registered[peer][ref],
                    ref,
                    seen.bit_count(),
                    *observed,
                    even_count,
                    shared.bit_count() - even_count,
                )
                put(row)
                if node == FOCUS:
                    focus(row)
                if key != PEERS[peer]:
                    continue
                flags["rows"] += 1
                for name, m in zip(TESTS, observed, strict=True):
                    if m >= 2:
                        rollup[layer, node][name].add(blocks[unit])
                if min(direct.bit_count(), near.bit_count()) >= 2:
                    rollup[layer, node]["paired_out"].add(blocks[unit])
                if min(even_count, shared.bit_count() - even_count) >= 2:
                    rollup[layer, node]["split_out"].add(blocks[unit])
            if key == PEERS[peer]:
                rollup[layer, node]["rows"].update({peer: flags["rows"]})


TESTS = [
    "any_in",
    "any_out",
    "direct_in",
    "direct_out",
    "near_in",
    "near_out",
    "direct_both",
    "near_both",
    "common_out",
    "projected_in",
    "projected_both",
]
METRICS = TESTS + ["paired_out", "split_out"]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--trees", required=True, type=Path)
    parser.add_argument("--root", type=Path, default=Path("."))
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    study = args.root / "study"
    out = args.out
    out.mkdir(parents=True, exist_ok=True)
    source = {
        x["panel"]: x
        for x in map(json.loads, (study / "topologies/sources.jsonl").read_text().splitlines())
    }
    registered, belonging, extras, blocks, edges = incidence(study)
    tree, child, targets, steps_by_target = scope(study, registered, belonging, blocks)
    summary = {}
    rollup = defaultdict(lambda: {**{n: set() for n in METRICS}, "rows": {}})
    fields = (
        "layer node g33 focus unit block panel record tip seen "
        + " ".join(TESTS)
        + " common_out_even common_out_odd"
    )
    with (
        write_table(out / "trials.tsv.gz", fields) as put,
        write_table(out / "focus.tsv.gz", fields) as focus,
        write_table(
            out / "zones.tsv.gz", "node panel L R l r c d Cstar Dstar cstar dstar split"
        ) as profile,
    ):
        for peer, primary in PEERS.items():
            ref = edges[peer, "same_unit"]
            for key in [k for k in source if k.split("-")[0] == primary.split("-")[0]]:
                data = read_panel(args.trees, key, source[key], len(registered[peer]))
                summary[key] = {
                    "loci": len(data[0]),
                    "unordered_sha256": data[2],
                    "anchors": len(ref),
                    "extras": len(registered[peer]) - len(ref),
                    "anchor_seen": sum(bool(data[1][i]) for i in ref.values()),
                    "extra_seen": sum(bool(data[1][m[peer]]) for m in extras.values() if peer in m),
                }
                if key in (primary, "z24-raw"):
                    count_panel(
                        key,
                        peer,
                        data,
                        tree,
                        child,
                        targets,
                        extras,
                        blocks,
                        registered,
                        ref,
                        put,
                        profile,
                        rollup,
                        focus,
                    )
                if key == primary and peer == "nuclear":
                    count_panel(
                        "z24-literal",
                        peer,
                        data,
                        tree,
                        child,
                        targets,
                        extras,
                        blocks,
                        registered,
                        edges[peer, "literal_runs"],
                        put,
                        profile,
                        rollup,
                        focus,
                    )
    with write_table(
        out / "groups.tsv.gz",
        "layer node g33 focus units blocks steps nuclear onekp chen " + " ".join(METRICS),
    ) as put:
        for (layer, node), (keep, local, optional) in sorted(targets.items()):
            status = rollup[layer, node]
            require(
                sum(status["rows"].values()) == sum(len(extras[u]) for u in optional), "source totals"
            )
            put(
                (
                    layer,
                    node,
                    keep,
                    local,
                    len(optional),
                    len({blocks[u] for u in optional}),
                    ",".join(map(str, steps_by_target[layer, node])),
                    *(status["rows"][peer] for peer in PEERS),
                    *(len(status[k]) for k in METRICS),
                )
            )
    (out / "summary.json").write_text(
        json.dumps(summary, sort_keys=True, indent=2) + "\n", encoding="ascii"
    )


if __name__ == "__main__":
    main()
