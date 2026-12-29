"""G40 two-window digest audit, independent of the classification and primary counters."""

import argparse
import csv
import gzip
import io
import json
import struct
import subprocess
import tempfile
from collections import Counter, defaultdict
from contextlib import contextmanager
from hashlib import sha256
from pathlib import Path

PANELS = {"z24-loci": "nuclear", "onekp-loci": "onekp", "chen-loci": "chen"}
QUESTIONS = ("O", "I")
CELL = struct.Struct("<4H4Q")
FOCUS = "i10-n00065"


def require(ok, label):
    if not ok:
        raise ValueError(label)


def rows(path):
    with gzip.open(path, "rt", encoding="ascii", newline="") as f:
        yield from csv.DictReader(f, delimiter="\t")


@contextmanager
def writer(path, header):
    with (
        path.open("wb") as file,
        gzip.GzipFile(filename="", fileobj=file, mtime=0, mode="wb") as raw,
        io.TextIOWrapper(raw, encoding="ascii", newline="") as f,
    ):
        stream = csv.writer(f, delimiter="\t", lineterminator="\n")
        stream.writerow(header.split())
        yield stream.writerow


def signature(raw):
    return sha256("\0".join(sorted(raw)).encode("ascii")).hexdigest()[:20]


def registration(study):
    units = {}
    extras = defaultdict(dict)
    anchors = defaultdict(dict)
    tips = {
        r["record"]: (r["study"], int(r["tip"])) for r in rows(study / "voucher2/incidence.tsv.gz")
    }
    require(len(tips) == 30770 and len(set(tips.values())) == len(tips), "tip registration")
    anchor_record = {}
    for r in rows(study / "g28/results/units.tsv.gz"):
        u = r["unit"]
        records = r["records"].split(",")
        require(u == "tbu" + signature(records) and u not in units, "G28 unit")
        units[u] = r["block"]
        by_study = dict(tips[k] for k in records)
        require(len(by_study) == len(records), "repeated record in one study")
        if r["anchor"]:
            left = by_study.pop("kew4")
            require(tips[r["anchor"]] == ("kew4", left) and left not in anchor_record, "anchor tip")
            anchor_record[left] = r["anchor"]
            for s, i in by_study.items():
                anchors[s][left] = i
        else:
            require(r["block"] and "kew4" not in by_study, "extra block")
            for s, i in by_study.items():
                extras[s][u] = i
    require(len(units) == 22005 and len(anchor_record) == 20475, "material partition")
    matching = defaultdict(dict)
    for r in rows(study / "g27/g23/inputs/matching.tsv.gz"):
        if r["policy"] == "same_unit":
            matching[r["peer"]][int(r["left"])] = int(r["right"])
    require(anchors == matching, "G27 same-unit map")
    return units, anchor_record, extras, anchors


def roles(study, units):
    layers = ("working", "strict")
    sets = {
        r["key"]: set(filter(None, r["units"].split(",")))
        for r in rows(study / "g28/results/sets.tsv.gz")
    }
    surviving = {
        layer: {
            r["source"]: r["id"]
            for r in rows(study / f"g37/results/{layer}.tsv.gz")
            if r["parent"] and not r["sample"]
        }
        for layer in layers
    }
    chosen = defaultdict(dict)
    totals = {layer: Counter() for layer in layers}
    for r in rows(study / "g28/results/claims.tsv.gz"):
        layer, node = r["layer"], r["node"]
        old = surviving[layer].pop(node, None)
        if old is None:
            totals[layer]["dropped_" + r["status"]] += 1
            continue
        require(old == r["target"], "G37 target identity")
        totals[layer][r["status"]] += 1
        if r["status"] == "many":
            low, high = sets[r["bands"].split("/")[0]], sets[r["bands"].split("/")[-1]]
            possible = high - low
            require(
                low < high
                and len(possible) == int(r["max_units"]) - int(r["min_units"])
                and all(units[u] for u in possible),
                "optional membership",
            )
            chosen[node][layer] = possible
    require(not any(surviving.values()), "new anchor group")
    require(len(chosen) == 5995, "G37 G28 group union")
    return {k: chosen[k] for k in sorted(chosen)}, totals


def tree(study, anchor_record):
    source = list(rows(study / "g27/g23/inputs/scaffold.tsv.gz"))
    children = defaultdict(list)
    parent = {}
    for r in source:
        n = r["node"]
        if r["sample"]:
            require(anchor_record[int(r["left"])] == r["id"], "G10 numbering")
        parent[n] = r["parent"]
        children[r["parent"]].append(n)
    require(all(len(v) == 2 for k, v in children.items() if k), "G10 branches")
    return source, children, parent


def sides(scaffold, ref):
    source, children, parent = scaffold
    down = {}
    for r in reversed(source):
        node = r["node"]
        if r["sample"]:
            tip = ref.get(int(r["left"]))
            down[node] = [tip] if tip else []
        else:
            left, right = children[node]
            down[node] = down[left] + down[right]
    for node in children:
        if node and parent[node]:
            left, right = children[node]
            sibling = next(k for k in children[parent[node]] if k != node)
            yield node, (down[left], down[right], down[sibling])


def prepare(chosen, extra, ref, scaffold, metadata, panel, context):
    query = dict(sides(scaffold, ref))
    counts = Counter()
    cases = {}
    for node, layers in chosen.items():
        a, b = layers.get("working", set()), layers.get("strict", set())
        w = a & extra.keys()
        s = b & extra.keys()
        available = sorted(w | s)
        for name, group in (("working", a), ("strict", b), ("both", a & b), ("union", a | b)):
            counts[name + "_roles"] += len(group)
            counts[name + "_registered"] += len(group & extra.keys())
            counts[name + "_groups"] += bool(group)
        counts["empty_groups"] += not available
        counts["empty_group_digests"] += 2 * int(not available)
        l, r, c = query[node]
        d = len(ref) - len(l) - len(r) - len(c)
        if available:
            counts["outside_absent"] += not d
            counts["O_without_side"] += not (l + r and c and d)
            counts["I_without_side"] += not (l and r and c)
        context(
            (
                node,
                panel,
                len(a),
                len(b),
                len(w),
                len(s),
                len(w & s),
                len(available),
                len(l),
                len(r),
                len(c),
                d,
                ",".join(available),
            )
        )
        cases[node] = (l, r, c, available)
    counts["union_unregistered"] = counts["union_roles"] - counts["union_registered"]
    counts["cells"] = counts["union_registered"] * metadata["loci"] * 2
    return cases, counts


def feed(f, meta, file, ref, cases, extra):
    active = [v for v in cases.values() if v[-1]]
    print(len(ref), *sorted(ref.values()), file=f)
    print(len(active), file=f)
    for l, r, c, units in active:
        for group in (l, r, c, [extra[u] for u in units]):
            print(len(group), *group, file=f)
    digest = sha256()
    ids = []
    with gzip.open(file, "rb") as trees:
        header = trees.readline()
        require(header == b"locus\ttree\n", "numeric trees")
        digest.update(header)
        for line in trees:
            digest.update(line)
            locus, text = line.decode("ascii").rstrip().split("\t")
            print(locus, text, file=f)
            ids.append(locus)
    require(
        digest.hexdigest() == meta["numeric_sha256"] and len(ids) == meta["loci"],
        "numeric panel hash",
    )
    f.seek(0)
    return ids


def previous(g39):
    check = defaultdict(dict)
    if g39 is None:
        return check
    for r in rows(g39):
        p, q = r["panel"], r["question"]
        if p in PANELS and q in QUESTIONS:
            key = (p, q, r["locus"])
            require(r["unit"] not in check[key] and r["node"] == FOCUS, "incorrect G39 reference")
            check[key][r["unit"]] = CELL.pack(
                *(int(r[k]) for k in ["x", "z", "y", "d", "xz", "xy", "yz", "u"])
            )
    require(sum(map(len, check.values())) == 117108, "G39 primary reference")
    return check


def read_batches(stream, loci, cases, panel, reference):
    """Update each target/question separately; no full panel is buffered or written."""
    digests = {(node, q): sha256() for node in cases for q in QUESTIONS}
    columns = []
    offset = 0
    for node, (_, _, _, units) in cases.items():
        if not units:
            continue
        width = CELL.size * len(units)
        for q in QUESTIONS:
            columns.append((digests[node, q], offset, offset + width))
            if node == FOCUS:
                for locus in loci:
                    key = panel, q, locus
                    require(set(reference[key]) == set(units), "different G39 unit set")
            offset += width
    focus = [(q, a, b) for h, a, b in columns for q in QUESTIONS if h is digests[FOCUS, q]]
    matched = 0
    for marker in loci:
        require(stream.readline() == (marker + "\n").encode("ascii"), "binary marker order")
        payload = memoryview(stream.read(offset))
        require(len(payload) == offset, "short G40 integer stream")
        for h, a, b in columns:
            h.update(payload[a:b])
        for q, a, b in focus:
            key = panel, q, marker
            old = reference.pop(key)
            require(payload[a:b] == b"".join(old[u] for u in sorted(old)), f"G39 mismatch {key}")
            matched += len(old)
    require(not stream.read(1), "trailing G40 bytes")
    return {key: digest.hexdigest() for key, digest in digests.items()}, matched


def run(study, trees, counter, out):
    units, records, extras, refs = registration(study)
    chosen, totals = roles(study, units)
    scaffold = tree(study, records)
    metadata = {
        r["panel"]: r
        for r in map(json.loads, (study / "topologies/sources.jsonl").read_text().splitlines())
    }
    previous_cells = previous(study / "g39/counts/primary.tsv.gz")
    summary = {"layers": totals, "nodes": len(chosen), "panels": {}}
    ledger = {}
    out.mkdir(parents=True, exist_ok=False)
    columns = "node panel working strict w_registered s_registered shared registered L R C D units"
    with writer(out / "context.tsv.gz", columns) as context:
        for panel, peer in PANELS.items():
            meta = metadata[panel]
            cases, counts = prepare(
                chosen, extras[peer], refs[peer], scaffold, meta, panel, context
            )
            folder = trees / panel
            manifest = (folder / "manifest.tsv").read_bytes()
            require(sha256(manifest).hexdigest() == meta["manifest_sha256"], "manifest mismatch")
            with tempfile.TemporaryFile(mode="w+t", encoding="ascii") as src:
                loci = feed(
                    src, meta, folder / "topologies.tsv.gz", refs[peer], cases, extras[peer]
                )
                ordered = [
                    r["locus"]
                    for r in csv.DictReader(manifest.decode("ascii").splitlines(), delimiter="\t")
                ]
                require(loci == ordered and len(set(loci)) == len(loci), "marker manifest order")
                with subprocess.Popen(
                    [str(counter.resolve())], stdin=src, stdout=subprocess.PIPE
                ) as job:
                    try:
                        digests, matched = read_batches(
                            job.stdout, loci, cases, panel, previous_cells
                        )
                    except BaseException:
                        job.terminate()
                        raise
                    require(job.wait() == 0, f"worker failed {panel}")
            counts["G39_matched"] = matched
            summary["panels"][panel] = counts
            for (node, q), h in digests.items():
                ledger[node, panel, q] = (len(cases[node][-1]), len(loci), h)
            print(panel, counts["cells"], matched, flush=True)
    require(
        not previous_cells and sum(r["G39_matched"] for r in summary["panels"].values()) == 117108,
        "G39 coverage",
    )
    summary["cells"] = sum(r["cells"] for r in summary["panels"].values())
    require(summary["cells"] == 118061648 and len(ledger) == 35970, "scope drift")
    with writer(out / "ledger.tsv.gz", "node panel question units loci sha256") as put:
        for node in chosen:
            for panel in PANELS:
                for q in QUESTIONS:
                    put((node, panel, q, *ledger[node, panel, q]))
    (out / "summary.json").write_text(
        json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="ascii"
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--study", type=Path, default=Path("study"))
    parser.add_argument("--trees", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as temp:
        counter = Path(temp) / "median"
        subprocess.run(
            [
                "c++",
                "-std=c++17",
                "-O3",
                "-Wall",
                "-Wextra",
                "-pedantic",
                str(Path(__file__).with_name("ledger.cpp")),
                "-o",
                str(counter),
            ],
            check=True,
        )
        run(args.study, args.trees, counter, args.out)


if __name__ == "__main__":
    main()
