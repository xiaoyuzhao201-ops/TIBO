"""G30 independent split audit. Only published topology, project statistics and accession metadata."""

import argparse
import csv
import gzip
import hashlib
import io
import json
import re
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product
from math import prod
from pathlib import Path
from xml.etree import ElementTree as ET
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent
FILES = {
    "raw": "2_Sapindaceae_gene_trees.nwk",
    "astral": "3_Sapindaceae_astral_species_tree.nwk",
    "raxml": "4_Sapindaceae_RAxML_species_tree.nwk",
}
FIXED = {
    ("i10-n12952", "z24-2292368346099ab7"): (10952, 10990, 10942, 11045),
    ("i10-n12972", "z24-2292368346099ab7"): (10964, 10990, 10942, 11045),
    ("i10-n12972", "z24-6e8fa5106f638c01"): (10964, 10990, 10959, 10952),
    ("i10-n12972", "z24-bf1ad70055b7bf08"): (10964, 10990, 10952, 10942),
}
DIRECTIONS = ("xz", "xy", "yz", "unresolved")
COUNT_HEADER = (
    "node branch policy zone source row x z y d missing xz xy yz unresolved total"
)
K_DIGEST = "972b0fa4c4bd1ee3206167565ec697a3e765971a53014bd4208e2b249eaa7eb5"


def need(ok, key):
    if not ok:
        raise ValueError(key)


def rows(p):
    with (gzip.open if p.suffix == ".gz" else open)(p, "rt", encoding="utf-8") as f:
        yield from csv.DictReader(f, delimiter="\t")


def emit(p, header, table, write):
    s = io.StringIO()
    w = csv.writer(s, delimiter="\t", lineterminator="\n")
    w.writerow(header.split())
    w.writerows(table)
    data = s.getvalue().encode()
    if write:
        p.write_bytes(gzip.compress(data, mtime=0) if p.suffix == ".gz" else data)
    else:
        need(
            (gzip.decompress(p.read_bytes()) if p.suffix == ".gz" else p.read_bytes())
            == data,
            p.name,
        )
    print(p.name, len(table))


def ids(text):
    return {int(v) for v in text.split(",") if v}


def join(tips):
    return ",".join(map(str, sorted(tips)))


def unique(pairs):
    table = defaultdict(list)
    for k, v in pairs:
        table[k].append(v)
    return {k: vals[0] for k, vals in table.items() if len(vals) == 1}


def author_rows(p):
    with ZipFile(p) as book:
        strings = [
            "".join(e.itertext())
            for e in ET.fromstring(book.read("xl/sharedStrings.xml"))
        ]
        for row in ET.fromstring(book.read("xl/worksheets/sheet1.xml")).iterfind(
            ".//{*}row"
        ):
            data = {}
            for cell in row.findall("{*}c"):
                col = cell.attrib["r"].rstrip("0123456789")
                val = cell.findtext("{*}v")
                if val and col in ("A", "B", "D"):
                    data[col] = (
                        strings[int(val)] if cell.attrib.get("t") == "s" else val
                    )
            if "A" in data and "B" in data:
                yield data["A"] + "_" + data["B"], data.get("D", "")


def materials(args, master):
    refs = list(rows(args.root / "study/holdout_survey/files.tsv"))
    ena = []
    for r in refs:
        file = r["file"]
        if file.startswith("PRJEB"):
            p = args.inputs / file
            data = ("\n".join(sorted(p.read_text().splitlines())) + "\n").encode()
            ena.extend(rows(p))
        elif file in FILES.values() or file == "sapPMC1.xlsx":
            data = (args.inputs / file).read_bytes()
        else:
            continue
        need(hashlib.sha256(data).hexdigest() == r["sha256"], file)
    authors = list(author_rows(args.inputs / "sapPMC1.xlsx"))
    erx = unique((r["experiment_accession"], r["run_accession"]) for r in ena)
    owner = unique((exp, tag) for tag, exp in authors)
    table = unique(authors)
    need(hashlib.sha256(args.manifest.read_bytes()).hexdigest() == K_DIGEST, "Kew 4.0")
    with gzip.open(args.root / "site/data/catalog.json.gz", "rt") as f:
        catalog = json.load(f)["rows"]
    accessions = [(r[10], int(r[1][4:])) for r in catalog if r[3] == "kew4"]
    active = unique(accessions)
    manifest = list(rows(args.manifest))
    occupied = defaultdict(list)
    for j, r in enumerate(manifest, 2):
        for run in set(
            re.findall(
                r"(?<![A-Za-z0-9])[ESD]RR[0-9]+(?![A-Za-z0-9])", r["Sequence_ID"]
            )
        ):
            occupied[run].append(j)
    need(len(accessions) == 20475 and len(manifest) == 20485, "Kew counts")
    hits = {}
    for t in sorted(master):
        e = table.get(t)
        if owner.get(e) != t or not re.fullmatch(r"ERX\d+", e):
            continue
        run = erx.get(e)
        if run in active:
            hits[t] = (run, active[run])
    need(len(hits) == 114, "survey matches")
    bound = {}
    log = []
    for t, (run, ktip) in hits.items():
        found = occupied[run]
        ok = len(found) == 1 and manifest[found[0] - 2]["Sequence_ID"] == run
        if ok:
            bound[t] = ktip
        log.append((ktip, run, len(found), join(found), int(ok)))
    need(len(set(bound.values())) == len(bound), "repeated match")
    emit(
        HERE / "matching.tsv",
        "kew_tip run n_manifest rows admitted",
        sorted(log),
        args.write,
    )
    return bound


def parse(s):
    """Recursive descent for these unquoted Newicks. The root label is not an edge."""
    tokens = re.findall(r"[,();:]|[^(),:;\s]+", s)
    i = 0
    edges = []
    seen = set()

    def subtree():
        nonlocal i
        children = 0
        label = ""
        if tokens[i] == "(":
            i += 1
            below = set(subtree())
            children = 1
            while tokens[i] == ",":
                i += 1
                below.update(subtree())
                children += 1
            need(tokens[i] == ")" and children >= 2, "node")
            i += 1
            if tokens[i] not in (",", ")", ":", ";"):
                label = tokens[i]
                i += 1
            edges.append((below, label, children))
        else:
            name = tokens[i]
            i += 1
            need(
                name not in seen and re.fullmatch(r"[a-zA-Z0-9_.-]+", name), "terminal"
            )
            seen.add(name)
            below = {name}
        if tokens[i] == ":":
            need(re.fullmatch(r"[0-9eE+.-]+", tokens[i + 1]), "length")
            i += 2
        return below

    leaves = subtree()
    need(tokens[i:] == [";"] and leaves == seen == edges[-1][0], "newick")
    root = edges.pop()
    return leaves, edges, root


def partitions(args, allowed):
    def read(q):
        return rows(args.root / "study/g27/g25/inputs" / (q + ".tsv.gz"))

    domains = defaultdict(set)
    for r in read("matching"):
        if r["peer"] == "nuclear":
            domains[r["policy"]].add(int(r["left"]))
    contexts = [r for r in read("contexts") if (r["node"], r["branch"]) in FIXED]
    wanted = {r[k] for r in contexts for k in ("base", "a", "b", "common")}
    matrices = {r["test"]: r for r in read("matrix") if r["test"] in wanted}
    need(
        len(contexts) == 8
        and len(domains["same_unit"]) == 8124
        and len(domains["literal_runs"]) == 7273,
        "G27",
    )
    panels = {}
    detail = []
    for r in contexts:
        node, branch, policy = r["node"], r["branch"], r["policy"]
        domain = domains[policy]
        need(
            r["peer"] == "nuclear" and policy in ("same_unit", "literal_runs"), "policy"
        )
        fields = {}
        x, z, y = (ids(matrices[r["base"]][k]) for k in ("x", "z", "y"))
        for role in ("base", "a", "b", "common"):
            m = matrices[r[role]]
            focal = [ids(m[k]) for k in ("x", "z", "y")]
            need(focal == [x, z, y], "changed XZY")
            free = domain - x - z - y
            need(m["mode"] in ("include", "exclude"), "mode")
            fields[role] = ids(m["d"]) if m["mode"] == "include" else free - ids(m["d"])
            need(fields[role] <= free, role)
        need(
            fields["base"] == free and fields["common"] == fields["a"] & fields["b"],
            "external scope",
        )
        need(
            [len(fields[k]) for k in ("base", "a", "b", "common")]
            == [int(r[k]) for k in ("d", "da", "db", "overlap")],
            "scope size",
        )
        need(
            x | z | y <= domain
            and z == {10990}
            and sum(map(len, (x, z, y))) == len(x | z | y),
            "focal scope",
        )
        g = {
            "X": x,
            "Z": z,
            "Y": y,
            "C": fields["common"],
            "DA": fields["a"],
            "DB": fields["b"],
            "D": free,
            "D114": allowed - x - z - y,
        }
        for side, p in g.items():
            detail.append(
                (
                    node,
                    branch,
                    policy,
                    side,
                    len(p),
                    len(p & allowed),
                    len(p - allowed),
                    join(p & allowed),
                    join(p - allowed),
                )
            )
        for region in ("C", "DA", "DB", "D", "fixed", "D114"):
            key = node, branch, policy, region
            panel = [x, z, y, g[region if region != "fixed" else "C"]]
            if region == "fixed":
                q = FIXED[node, branch]
                need(
                    all(leaf in group for leaf, group in zip(q, panel, strict=True)),
                    "fixed",
                )
                panel = [{j} for j in q]
            need(key not in panels, "duplicate")
            panels[key] = tuple(s & allowed for s in panel)
    need(len(panels) == 48, "panels")
    emit(
        HERE / "regions.tsv.gz",
        "node branch policy side original matched omitted matched_ids omitted_ids",
        sorted(detail),
        args.write,
    )
    return dict(sorted(panels.items()))


def bit(i):
    return 1 << (i - 10000)


def mask(indices):
    return sum(bit(i) for i in indices)


def vote_function(leaves, edges, link, collapse):
    # Orient only the split sets so the common singleton Z is outside each set.
    present = {link[name] for name in leaves if name in link}
    clusters = set()
    if 10990 in present:
        for desc, label, _ in edges:
            if collapse and label and int(label) < 10:
                continue
            if len(leaves) - len(desc) < 2:
                continue
            inside = {link[name] for name in desc if name in link}
            part = present - inside if 10990 in inside else inside
            if 2 <= len(part) <= len(present) - 2:
                clusters.add(mask(part))
    visible = mask(present)
    memo = {}

    def options(x, y):
        if (x, y) not in memo:
            bx, by = bit(x), bit(y)
            xz = xy = yz = 0
            for v in clusters:
                if v & bx and v & by:
                    xy |= visible ^ v
                elif v & by:
                    xz |= v
                elif v & bx:
                    yz |= v
            need(not (xz & xy or xz & yz or xy & yz), "conflicting splits")
            memo[x, y] = xz, xy, yz, visible ^ (xz | xy | yz)
        return memo[x, y]

    return present, options


def count(groups, present, options):
    x, z, y, d = (p & present for p in groups)
    sizes = tuple(map(len, (x, z, y, d)))
    available = prod(sizes)
    absent = "".join(k for k, n in zip("xzyd", sizes, strict=True) if not n)
    tally = [0] * 4
    if available:
        dm = mask(d)
        for u, v in product(x, y):
            for j, bits in enumerate(options(u, v)):
                tally[j] += (bits & dm).bit_count()
    need(sum(tally) == available, "denominator")
    return (*sizes, absent, *tally, available)


def support_record(source, num, leaves, edges, root):
    values = [Fraction(l) for _, l, _ in edges if l]
    root_label = root[1]
    small = eq = ""
    if source == "raw":
        need(
            len(values) == len(edges)
            and all(f.denominator == 1 and 0 <= f <= 100 for f in values),
            "gene supports",
        )
        small = sum(v < 10 for v in values)
        eq = values.count(10)
    return (
        source,
        num,
        len(leaves),
        len(edges),
        len(edges) - len(values),
        str(min(values)),
        str(max(values)),
        small,
        eq,
        root[2],
        root_label,
    )


def count_all(args):
    lines = {
        s: [l for l in (args.inputs / name).read_text().splitlines() if l.strip()]
        for s, name in FILES.items()
    }
    need([len(lines[k]) for k in FILES] == [343, 1, 1], "archive counts")
    tips = parse(lines["astral"][0])[0]
    need(len(tips) == 137 and parse(lines["raxml"][0])[0] == tips, "summary labels")
    link = materials(args, tips)
    panels = partitions(args, set(link.values()))
    table, keys = quartet_sets(panels)
    output = []
    metadata = []
    observed = set()
    traces = []
    for source, ls in lines.items():
        for j, s in enumerate(ls, 1):
            leaves, edges, root = parse(s)
            need(leaves <= tips, "tip outside aggregate")
            if source == "raw":
                observed |= leaves
            metadata.append(support_record(source, j, leaves, edges, root))
            for mode in ("raw", "lt10") if source == "raw" else (source,):
                present, options = vote_function(leaves, edges, link, mode == "lt10")
                if mode == "raw":
                    update_quartets(table, present, options)
                    if 10990 in present:
                        traces.append((j, present, options))
                for k, region in panels.items():
                    output.append((*k, mode, j, *count(region, present, options)))
    need(observed == tips, "incomplete union")
    emit(
        HERE / "support.tsv",
        "source row tips internal unlabeled minimum maximum lt10 eq10 root_degree root_label",
        metadata,
        args.write,
    )
    emit(HERE / "counts.tsv.gz", COUNT_HEADER, sorted(output), args.write)
    distributions(table, keys, args)
    scope_controls(args, panels, table, keys, traces)


def quartet_sets(panels):
    # Keep one accumulator per distinct projection, including combinations with zero observed rows.
    unique_sets = {}
    keys = {}
    for key, groups in panels.items():
        sig = tuple(tuple(sorted(g)) for g in groups)
        if sig not in unique_sets:
            unique_sets[sig] = [
                (x, z, y, d, [0, 0, 0, 0]) for x, z, y, d in product(*sig)
            ]
        keys[key] = sig
    return unique_sets, keys


def update_quartets(table, present, options):
    if 10990 not in present:
        return
    for values in table.values():
        for x, _, y, d, bins in values:
            if x in present and y in present and d in present:
                q = bit(d)
                for k, mask_k in enumerate(options(x, y)):
                    if q & mask_k:
                        bins[k] += 1
                        break
                else:
                    raise ValueError("quartet not covered")


def distributions(table, keys, args):
    shape = {s: i for i, s in enumerate(sorted(table), 1)}
    details = []
    hist = []
    index = []
    for s, n in shape.items():
        freq = Counter()
        for x, z, y, d, bins in table[s]:
            freq[tuple(bins)] += 1
            if args.details:
                details.append((n, x, z, y, d, *bins, sum(bins)))
        hist.extend((n, *vote, count) for vote, count in sorted(freq.items()))
    for key, s in keys.items():
        index.append((*key, shape[s], len(table[s])))
    if args.details:
        emit(args.details, "set x z y d xz xy yz unresolved total", details, True)
    emit(
        HERE / "distribution.tsv.gz", "set xz xy yz unresolved copies", hist, args.write
    )
    emit(HERE / "sets.tsv", "node branch policy zone set quartets", index, args.write)


def robust(v):
    n = sum(v)
    return next(
        (d for i, d in enumerate(DIRECTIONS[:3]) if n >= 2 and 2 * (v[i] - 1) > n - 1),
        "mixed" if n >= 2 else "insufficient",
    )


def scope_controls(args, panels, table, keys, traces):
    # Only 225 quartets use exactly the same X,Z,Y,D in both questions with the same original opponent.
    shared = "z24-2292368346099ab7"
    large, small = "i10-n12952", "i10-n12972"
    policy = "same_unit"
    chosen = [(n, shared, policy, "C") for n in (large, small)]
    overlap = {}
    detail = []
    trajectories = defaultdict(dict)
    for key in chosen:
        paths = {}
        for x, z, y, d, v in table[keys[key]]:
            obs = []
            for j, present, options in traces:
                if {x, z, y, d} <= present:
                    (code,) = [
                        n for n, bits in enumerate(options(x, y)) if bit(d) & bits
                    ]
                    obs.append((j, code))
            need(
                [sum(label == k for _, label in obs) for k in range(4)] == v,
                "individual counts",
            )
            paths[x, z, y, d] = tuple(obs)
            trajectories[key[0], x][y] = tuple(obs)
            detail.append(
                (
                    key[0],
                    x,
                    z,
                    y,
                    d,
                    *v,
                    len(obs),
                    robust(v),
                    *[join(j for j, c in obs if c == k) for k in range(4)],
                )
            )
        overlap[key[0]] = paths
    common = set(overlap[large]) & set(overlap[small])
    need(
        len(common) == 225
        and all(overlap[large][q] == overlap[small][q] for q in common),
        "shared rows",
    )
    emit(
        HERE / "common.tsv.gz",
        "node x z y d xz xy yz unresolved total verdict xz_rows xy_rows yz_rows unresolved_rows",
        detail,
        args.write,
    )
    roles = []
    xlarge = panels[chosen[0]][0]
    xsmall = panels[chosen[1]][0]
    need(xsmall < xlarge and len(xlarge - xsmall) == 7, "nested X")
    for x in sorted(xlarge):
        block = [r for r in detail if r[0] == large and r[1] == x]
        profiles = {tuple(Fraction(n, r[9]) for n in r[5:9]) for r in block}
        rates = {v[0] for v in profiles}
        sides = []
        for n, b in FIXED:
            (which,) = [
                label
                for label, s in zip("XZYC", panels[n, b, policy, "C"], strict=True)
                if x in s
            ]
            sides.append(which)
        identical = {
            w
            for w in xlarge
            if w != x and trajectories[large, w] == trajectories[large, x]
        }
        hit = sum(r[10] == "xz" for r in block)
        roles.append(
            (
                x,
                *sides,
                len(block),
                hit,
                len(block) - hit,
                len(profiles),
                len(rates),
                min(rates),
                max(rates),
                join(identical),
            )
        )
    emit(
        HERE / "roles.tsv",
        "x outer_2292 inner_2292 inner_6e8f inner_bf1a quartets xz other profiles xz_rates min_xz max_xz same_all_rows",
        roles,
        args.write,
    )
    # A deliberate failure mode. Raw ASTRAL and RAxML summaries are never added as further genes.
    records = {
        r["id"]: int(r["left"])
        for r in rows(args.root / "study/g27/g23/inputs/scaffold.tsv.gz")
        if r["left"]
    }
    members = defaultdict(set)
    targets = {}
    for r in reversed(list(rows(args.root / "study/g27/g25/results/strict.tsv.gz"))):
        if r["sample"]:
            members[r["id"]].add(records[r["sample"]])
        if r["source"] in (large, small):
            targets[r["source"]] = members[r["id"]]
        members[r["parent"]].update(members[r["id"]])
    need([len(targets[n]) for n in (large, small)] == [51, 41], "original anchors")
    controls = []
    for n, b in FIXED:
        outer = panels[n, b, policy, "D"][3]
        broken = (n, b, policy, "D114")
        additions = panels[broken][3] - outer
        need(
            not targets[n] & outer
            and additions == {11001, 11002}
            and additions <= targets[n],
            "D eligibility",
        )
        for leaf in sorted(additions):
            diag = Counter(
                robust(v) for x, z, y, d, v in table[keys[broken]] if d == leaf
            )
            controls.append(
                (
                    n,
                    b,
                    leaf,
                    len(targets[n]),
                    *[diag[c] for c in ("xz", "xy", "yz", "mixed", "insufficient")],
                )
            )
    emit(
        HERE / "invalid.tsv",
        "node branch interior_tip full_anchor xz xy yz mixed insufficient",
        controls,
        args.write,
    )


def check_profile_tables(args, tallies):
    # Check memberships and occurrence lists even without the external files.
    links = {
        int(r["kew_tip"]) for r in rows(HERE / "matching.tsv") if r["admitted"] == "1"
    }
    need(len(links) == 114, "run multiplicity")
    if not args.inputs:
        panels = partitions(args, links)
        for n, b in FIXED:
            for z in ("C", "DA", "DB", "D", "fixed", "D114"):
                need(
                    panels[n, b, "same_unit", z] == panels[n, b, "literal_runs", z],
                    "equal projections",
                )
    support = [r for r in rows(HERE / "support.tsv") if r["source"] == "raw"]
    need(
        len(support) == 343
        and all(r["lt10"] == r["unlabeled"] == "0" for r in support),
        "nonroot supports",
    )
    need(
        sum(int(r["internal"]) for r in support) == 33861
        and sum(int(r["eq10"]) for r in support) == 399,
        "edge labels",
    )
    need(
        sum(not r["root_label"] for r in support) == 115
        and sum(bool(r["root_label"]) and int(r["root_label"]) < 10 for r in support)
        == 41,
        "root labels",
    )
    shared = "z24-2292368346099ab7"
    facts = defaultdict(Counter)
    seen = set()
    for r in rows(HERE / "common.tsv.gz"):
        identity = tuple(r[q] for q in ("node", "x", "z", "y", "d"))
        need(identity not in seen, "repeated quartet")
        seen.add(identity)
        bins = tuple(int(r[k]) for k in DIRECTIONS)
        need(
            sum(bins) == int(r["total"]) and robust(bins) == r["verdict"],
            "quartet verdict",
        )
        observed = set()
        for k in DIRECTIONS:
            lines = ids(r[k + "_rows"])
            need(
                len(lines) == int(r[k])
                and not observed & lines
                and lines <= set(range(1, 344)),
                "row references",
            )
            observed |= lines
            for i in lines:
                facts[r["node"], i][k] += 1
    need(len(seen) == 688, "common rows")
    for n in ("i10-n12952", "i10-n12972"):
        for i, (_, expected) in enumerate(
            tallies[n, shared, "same_unit", "C", "raw"], 1
        ):
            need(
                tuple(facts[n, i][k] for k in DIRECTIONS) == expected,
                "common row tallies",
            )


def check_saved(args):
    def tab(name):
        return rows(HERE / name)

    tallies = defaultdict(list)
    for r in tab("counts.tsv.gz"):
        key = tuple(r[k] for k in ("node", "branch", "policy", "zone", "source"))
        sizes = [int(r[c]) for c in "xzyd"]
        counts = tuple(int(r[k]) for k in DIRECTIONS)
        missing = "".join(k for k, n in zip("xzyd", sizes, strict=True) if not n)
        need(
            r["missing"] == missing and sum(counts) == prod(sizes) == int(r["total"]),
            key,
        )
        need(int(r["row"]) == len(tallies[key]) + 1, "row")
        tallies[key].append((tuple(sizes), counts))
    need(len(tallies) == 192, "matrix shape")
    sums = []
    check_profile_tables(args, tallies)
    for key, data in tallies.items():
        source = key[-1]
        need(len(data) == (343 if source in ("raw", "lt10") else 1), "rows")
        if source == "lt10":
            need(data == tallies[(*key[:-1], "raw")], "unexpected collapse change")
        seen = [q for _, q in data if sum(q)]
        n = len(seen)
        points = [tuple(Fraction(c, sum(q)) for c in q) for q in seen]
        means = [sum(a[i] for a in points) / n for i in range(4)]
        low = [""] * 4
        verdict = "summary"
        if source in ("raw", "lt10"):
            verdict = "insufficient"
            if n >= 2:
                low = [
                    (means[i] * n - max(a[i] for a in points)) / (n - 1)
                    for i in range(4)
                ]
                verdict = next(
                    (DIRECTIONS[i] for i in range(3) if 2 * low[i] > 1), "mixed"
                )
        sums.append(
            (
                *key,
                n,
                len(data) - n,
                *[sum(q[i] for q in seen) for i in range(4)],
                *means,
                *low,
                verdict,
            )
        )
    emit(
        HERE / "rows.tsv",
        "node branch policy zone source usable missing xz xy yz unresolved mean_xz mean_xy mean_yz mean_unresolved min_xz min_xy min_yz min_unresolved verdict",
        sums,
        args.write,
    )
    hist = defaultdict(Counter)
    for r in tab("distribution.tsv.gz"):
        vote = tuple(int(r[d]) for d in DIRECTIONS)
        need(vote not in hist[r["set"]] and sum(vote) <= 343, "quartet histogram")
        hist[r["set"]][vote] = int(r["copies"])
    out = []
    for r in tab("sets.tsv"):
        k = tuple(r[c] for c in ("node", "branch", "policy", "zone"))
        h = hist[r["set"]]
        total = int(r["quartets"])
        empty = h.get((0, 0, 0, 0), 0)
        n = total - empty
        need(total == sum(h.values()) and n > 0, k)
        raw = tallies[(*k, "raw")]
        need(
            all(
                sum(v[i] * freq for v, freq in h.items()) == sum(v[i] for _, v in raw)
                for i in range(4)
            ),
            "quartet/row counts",
        )
        mean = [
            sum(Fraction(v[i] * freq, sum(v)) for v, freq in h.items() if sum(v)) / n
            for i in range(4)
        ]
        outcomes = Counter()
        for v, freq in h.items():
            if not sum(v):
                continue
            outcome = robust(v)
            outcomes[outcome] += freq
        out.append(
            (
                *k,
                total,
                n,
                empty,
                *mean,
                *[outcomes[q] for q in ("xz", "xy", "yz", "mixed", "insufficient")],
            )
        )
    emit(
        HERE / "quartets.tsv",
        "node branch policy zone total usable missing mean_xz mean_xy mean_yz mean_unresolved robust_xz robust_xy robust_yz mixed insufficient",
        out,
        args.write,
    )


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--root", type=Path, default=Path("."))
    p.add_argument("--inputs", type=Path)
    p.add_argument("--manifest", type=Path)
    p.add_argument("--write", action="store_true")
    p.add_argument("--details", type=Path)
    args = p.parse_args()
    need(
        bool(args.inputs) == bool(args.manifest)
        and (not (args.details or args.write) or args.inputs),
        "source arguments",
    )
    if args.inputs:
        count_all(args)
    check_saved(args)


if __name__ == "__main__":
    main()
