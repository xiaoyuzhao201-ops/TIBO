"""Build G27–G37 browser layers from public site indexes and frozen result tables.

Run from the repository root. No TIBO imports, private archives or network.
"""
import argparse
import csv
import gzip
import json
from collections import defaultdict
from hashlib import sha256
from pathlib import Path

DATA = Path("site/data")
STUDY = Path("study")
LAYERS = ("working", "strict")
REG = {25: "g25", 27: "g27/g25", 28: "g28", 31: "g31", 33: "g33", 37: "g37"}


def check(ok, why):
    if not ok:
        raise ValueError(why)


def rows(stem):
    with gzip.open(STUDY / (stem + ".tsv.gz"), "rt", encoding="utf-8") as f:
        yield from csv.DictReader(f, delimiter="\t")


def table(v, key):
    return rows(REG[v] + "/results/" + key)


def raw(name):
    with gzip.open(DATA / (name + ".json.gz"), "rb") as f:
        return json.load(f)


def ident(prefix, ids):
    return prefix + sha256("\0".join(sorted(ids)).encode("ascii")).hexdigest()[:20]


def label(i):
    return f"i10-n{i:05d}" if i else ""


def number(code):
    return int(code[5:]) if code else 0


def registry():
    catalog = {r[0]: r[1:4] for r in raw("catalog")["rows"]}
    for r in rows("registry/inputs/records"):
        check(catalog[r["record"]] == [r["sample"], r["expanded"], r["study"]], r["record"])
    units, edits, all_records = {}, {}, set()
    for r in table(28, "units"):
        key, records = r["unit"], set(r["records"].split(","))
        check(key == ident("tbu", records) and not records & all_records, key)
        anchors = {i for i in records if catalog[i][2] == "kew4"}
        check(anchors == ({r["anchor"]} if r["anchor"] else set()), key)
        for i in records:
            if catalog[i][1] != key:
                edits[i] = key
        units[key] = records
        all_records.update(records)
    check(all_records == catalog.keys() and len(catalog) == 30770 and len(units) == 22005, "registry")
    check(set(edits) == {"tbm009489", "tbm019281"} and len(set(edits.values())) == 1, "G27 update")
    return catalog, units, edits


def contract(base, keep):
    """Promote children through any series of removed branches, keeping order."""
    above, result = {"": ""}, []
    for r in base:
        k = r["id"]
        parent = above[r["parent"]]
        if not r["parent"] or r["sample"] or r["source"] in keep:
            above[k] = k
            result.append(dict(r, parent=parent))
        else:
            above[k] = parent
    return result


def prove(tree, leaves, prefix, projected=None):
    """Check identities using the actual original records, including roots."""
    tips, parents, active = set(), {}, set()
    for r in tree:
        k, p = r["id"], r["parent"]
        check(k not in active and (p in active if active else not p), (k, p))
        if r["sample"]:
            check(r["sample"] == k and k in leaves, k)
            tips.add(k)
        if p:
            parents.setdefault(p, []).append(k)
        active.add(k)
    check(tips == leaves.keys() and parents.keys() == active - tips, "terminal set")
    pool = dict(leaves)
    for r in reversed(tree):
        k = r["id"]
        if k in tips:
            continue
        children = parents[k]
        records = set().union(*(pool.pop(c) for c in children))
        check(len(children) > 1 and ident(prefix, records) == k, k)
        if projected and r["source"]:
            anchor = records & projected
            check(ident("tbc", anchor) == r["target"], (k, "anchor projection"))
        pool[k] = records
    check(len(pool) == 1, "disconnected hierarchy")


def scaffold(catalog):
    data = raw("g23")
    update = raw("atlas25")
    base, targets, old, outside = [], {}, [set(), set()], {}
    metrics = {r["node"]: r for r in rows("g27/g23/inputs/candidates")}
    masks = iter(update["masks"])
    for i, (r, row) in enumerate(zip(rows("g27/g23/inputs/scaffold"), data["nodes"], strict=True), 1):
        k, code = r["id"], label(i)
        check([r["node"], r["parent"], k, int(r["left"] or 0)] ==
              [code, label(row[0]+1), row[1], row[2]], code)
        if r["sample"]:
            check(catalog[k][0] == r["sample"] and catalog[k][2] == "kew4", k)
        elif i > 1:
            targets[code] = k
            bits = int(next(masks), 16)
            for j, layer in enumerate(("g25work", "g25strict")):
                if bits & (1 << update["views"].index(layer)):
                    old[j].add(code)
            c = metrics.pop(code)
            check(c["id"] == k and row[4:12] == [
                data["gates"].index(c["gate"]), int(c["original_genes"]),
                *[float(c[f]) if c[f] else None for f in ("q1", "gcf", "min_without_one", "pooled_q_ab")],
                int(c["forced"]), int(c["passing_starts"])
            ], code)
            value = "".join(str(data["votes"].index(c[f])) for f in data["tests"])
            if value != row[12]:
                outside[i] = value
        base.append(dict(id=k, parent=base[row[0]]["id"] if i>1 else "",
                         sample=k if r["sample"] else "", source=code))
    check(next(masks, None) is None and not metrics and set(outside) == {40169}, "source screens")
    anchors = {k: {k} for k, v in catalog.items() if v[2] == "kew4"}
    prove(base, anchors, "tbc")
    for j, key in enumerate(LAYERS):
        check(contract(base, old[j]) == list(table(25, key)), "G25 display mask")
    return base, targets, old, outside, set(anchors)


def anchor_views(base, targets, old):
    flags, disputes, retained = defaultdict(int), {}, {}
    prior_nodes = {r["node"] for r in table(27, "disputed")}
    for n, (v, stem, vote) in enumerate(((27, "", ""), (31, "N_", "N_"), (33, "", "MN_"), (37, "", ""))):
        decisions = {r["node"]: r for r in table(v, "decisions")}
        check(decisions.keys() == (targets.keys() if v < 33 else retained[31,0]), (v,"decisions"))
        for code, r in decisions.items():
            check(r["id"] == targets[code], code)
            prior = code in prior_nodes
            if v != 27:
                check(prior == (r["earlier_dispute" if v == 37 else "disputed"] == "1"), code)
            if v == 37:
                check((r["k3_status"] == "crossing") == bool(disputes.get(number(code), 0) & 2), code)
            if v == 27 and prior:
                disputes[number(code)] = 1
            elif v == 33 and r["status"] == "crossing":
                disputes[number(code)] = disputes.get(number(code), 0) | 2
        for j, layer in enumerate(LAYERS):
            keep = {k for k, r in decisions.items() if r[vote + layer] == "1"}
            retained[v,j] = keep
            check(contract(base, keep) == list(table(v, stem+layer)), (v, layer, "contraction"))
            if v == 27 and not j:
                check(keep == old[0], "G25 and G27 working")
            for code in keep:
                flags[number(code)] |= 1 << (2*n+j)
        check(retained[v,1] <= retained[v,0], (v, "strict"))
    check(sum(bool(x & 1) for x in disputes.values()) == 469 and
          sum(bool(x & 2) for x in disputes.values()) == 248, "published crossings")
    return retained, "".join(f"{flags[i]:02x}" for i in range(1,len(base)+1)), disputes


def whole_views(units, targets, anchors, retained):
    info, views = {}, []
    counts = {}
    for j, layer in enumerate(LAYERS):
        claims = {r["node"]: r for r in table(28, "claims") if r["layer"] == layer}
        check(set(claims) == retained[27,j], (layer, "claims"))
        unique = {k for k,r in claims.items() if r["status"] == "one"}
        base = list(table(28, layer))
        prove(base, units, "tbg", anchors)
        check({r["source"] for r in base if r["source"]} == unique, layer)
        numbers = {r["id"]:number(r["source"]) for r in base if not r["sample"]}
        branches, owner = [], {}
        for r in base[1:]:
            parent = numbers[r["parent"]]
            if r["sample"]:
                owner[r["id"]] = parent
                continue
            code, k = r["source"], r["id"]
            claim = claims[code]
            check(r["target"] == targets[code] == claim["target"] and
                  r["shown"] == claim["shown"] and claim["low"] == claim["high"] == k, k)
            ordinal = number(code)
            value = [k, int(r["shown"])]
            check(info.setdefault(ordinal, value) == value, ("different shared group", code))
            branches.append((ordinal, parent))
        # The DFS of nested forks followed by sorted direct units must reproduce
        # the exact sibling order. G31 N and G33 preserve this order on contraction.
        children = defaultdict(list)
        for i, p in branches:
            children[p].append(info[i][0])
        for k in sorted(units):
            children[owner[k]].append(k)
        def walk(k):
            yield k
            if k in numbers:
                for child in children[numbers[k]]:
                    yield from walk(child)
        check(list(walk(base[0]["id"])) == [r["id"] for r in base], "G28 order")
        for v, prefix in ((28, ""), (31, "N_whole_"), (33, "whole_"), (37, "whole_")):
            keep = retained[27 if v==28 else v,j]
            check(contract(base, keep) == list(table(v,prefix+layer)), (v, layer, "all units"))
            counts[f"{v}/{layer}"] = len(keep & unique)
        views.append(dict(root=base[0]["id"], forks=branches,
                          owners=[owner[k] for k in sorted(units)],
                          none=sorted(number(k) for k,r in claims.items() if r["status"] == "none")))
    return info, views, counts


def export():
    catalog, units, edits = registry()
    base, targets, old, outside, anchors = scaffold(catalog)
    retained, masks, disputes = anchor_views(base, targets, old)
    info, views, counts = whole_views(units, targets, anchors, retained)
    doc = dict(format=2, edits=edits, outside=outside, masks=masks, disputes=disputes,
                groups=info, whole=views, counts=counts)
    # Canonicalize integer keys once, so tools.export_site.emit gets the same bytes.
    return json.loads(json.dumps(doc, sort_keys=True))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=DATA)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    doc = export()
    content = (json.dumps(doc, separators=(",",":"))+"\n").encode("ascii")
    path = args.output / "layers.json.gz"
    if args.check:
        check(gzip.decompress(path.read_bytes()) == content, path)
    else:
        path.parent.mkdir(parents=True, exist_ok=True)
        blob = gzip.compress(content, mtime=0, compresslevel=7)
        path.write_bytes(blob[:9] + b"\xff" + blob[10:])
    print(sha256(content).hexdigest(), " layers.json")
    print(path.stat().st_size, "bytes", doc["counts"])


if __name__ == "__main__":
    main()
