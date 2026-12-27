"""Independent integer audit of G31 observation windows. Python 3.10+."""
import argparse
import csv
import gzip
import hashlib
import io
import json
import math
import struct
import tempfile
from collections import Counter, defaultdict
from contextlib import ExitStack
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
CELL = struct.Struct("<4H4Q")
FACES = ("left", "right")
AXES = ("xz", "xy", "yz", "unresolved")
PARTS = ("vote", "half0", "half1")
POLICIES = {"same_unit": (8124, 4541), "literal_runs": (7273, 1975)}
STATES = ("xz", "xy", "yz", "mixed", "single", "missing")
CHANGES = ("MS", "SN", "MN")
VIEWS = "MSNE"
ROLES = ("base", "a", "b", "common", "fresh_a", "fresh_b")
# Post hoc examples from the full run. These do not enter the decision rule.
EXAMPLES = {
    "g25-1810b448aad5ca657192", "g25-4e6bafad5e8c318a0585", "g25-8a424c8cb9f543fcf0cd",
    "g25-b7acd4b939102bd1ec09", "g25-2b3797ba7e5d9aec5840", "g25-1ea8e87eaa9055bd130a",
    "g25-5ab5685cdd375db8686c", "g25-b71bb7a577f27f25f1d3", "g25-dab4411bddbf3fa2f621",
}


def require(ok, item):
    if not ok:
        raise ValueError(item)


def rows(folder, name):
    with gzip.open(folder / (name + ".tsv.gz"), "rt", encoding="utf-8") as f:
        yield from csv.DictReader(f, delimiter="\t")


def tsv(header, data):
    out = io.StringIO()
    w = csv.writer(out, delimiter="\t", lineterminator="\n")
    w.writerow(header.split())
    w.writerows(data)
    return out.getvalue().encode()


def ids(text):
    # Encode a set with one bit per Kew terminal, including the upper extreme.
    b = bytearray(2560)
    for item in text.split(",") if text else ():
        n = int(item)
        b[n // 8] |= 1 << (n % 8)
    mask = int.from_bytes(b, "little")
    require(mask.bit_count() == (text.count(",") + 1 if text else 0), "duplicate member")
    return mask


def queries(base, policy):
    root = base / "inputs"
    pairs = [(r["left"], r["right"]) for r in rows(root, "matching")
             if r["peer"] == "nuclear" and r["policy"] == policy]
    total, n = POLICIES[policy]
    dom = ids(",".join(k for k, _ in pairs))
    require(total == len(pairs) == len({r for _, r in pairs}), "domain")
    lookup, groups = {}, {}
    for r, d in zip(rows(root, "comparisons"), rows(root, "matrix"), strict=True):
        if r["peer"] != "nuclear" or r["policy"] != policy:
            continue
        key = r["test"]
        require(d["test"] == key and d["mode"] in ("include", "exclude"), key)
        x, z, y, extra = (ids(d[k]) for k in "xzyd")
        union = x | z | y | extra
        require((union & ~dom) == 0 and union.bit_count() ==
                sum(m.bit_count() for m in (x, z, y, extra)), key)
        dset = extra if d["mode"] == "include" else dom ^ union
        arms = (x, z, y, dset)
        sizes = tuple(m.bit_count() for m in arms)
        require(total == int(r["n"]) and sizes == tuple(int(r[k]) for k in "xzyd"), key)
        require(key not in lookup, key)
        lookup[key] = sizes
        groups[key] = arms
    contexts = [r for r in rows(root, "contexts") if r["peer"] == "nuclear" and r["policy"] == policy]
    require(len(lookup) == n and {r[k] for k in ROLES for r in contexts} == lookup.keys(), policy)
    for r in contexts:
        question = [groups[r[k]] for k in ROLES]
        require(all(q[:3] == question[0][:3] for q in question), r["test"])
        d, a, b, c, f, g = (q[3] for q in question)
        require(a & b == c and (a | b | f | g) & ~d == 0, r["test"])
        require([q.bit_count() for q in (d, a, b, c)] ==
                [int(r[q]) for q in ("d", "da", "db", "overlap")], r["test"])
    return lookup, contexts


def trial(info, folder, mode, policy, keys, stack):
    entries = [r for r in info["trials"] if r["peer"] == "nuclear" and
               r["policy"] == policy and r["profile"] == "main" and r["side"] == mode]
    (meta,) = entries
    name = f"nuclear-{policy}-main-{mode}.bin.gz"
    width = CELL.size * (2 if mode == "pair" else 1)
    require(meta["file"] == name and meta["tests"] == list(keys), name)
    require(meta["bytes"] == width * len(keys) * 353, name)
    tmp = stack.enter_context(tempfile.TemporaryFile())
    h = hashlib.sha256()
    with gzip.open(folder / name, "rb") as f:
        while block := f.read(524288):
            tmp.write(block)
            h.update(block)
    require(h.hexdigest() == meta["sha256"] and tmp.tell() == meta["bytes"], name)
    return tmp, meta["loci"]


def sparse_counts(files, keys, block=128):
    # Tape order is locus, question, left/right. Seek only once per block per locus.
    for start in range(0, len(keys), block):
        n = min(block, len(keys) - start)
        buffers = []
        for f, step in zip(files, (80, 40, 40)):
            columns = []
            for j in range(353):
                f.seek((j * len(keys) + start) * step)
                columns.append(f.read(n * step))
            buffers.append(columns)
        pair, left, right = buffers
        u = CELL.unpack_from
        for i in range(n):
            off = CELL.size * i
            yield [(u(a, off * 2), u(a, off * 2 + 40), u(b, off), u(c, off))
                   for a, b, c in zip(pair, left, right)]


def outside_checks(files, keys, contexts):
    # Same X/Z/Y in every scope. For each tuple, the contribution is additive in D.
    loc = {k: i for i, k in enumerate(keys)}
    groups = {tuple(loc[r[q]] for q in ROLES) for r in contexts}
    for f in files:
        f.seek(0)
    for j in range(353):
        pair, left, right = [list(CELL.iter_unpack(f.read(w * len(keys))))
                             for f, w in zip(files, (80, 40, 40))]
        for table in (pair[::2], pair[1::2], left, right):
            for ix in groups:
                d, a, b, c, p, q = (table[i] for i in ix)
                tri = d[:3]
                if not (tri == a[:3] == b[:3] == c[:3] == p[:3] == q[:3]):
                    raise ValueError((j, ix, "XYZ"))
                for k in (3, 4, 5, 6, 7):
                    if not (c[k] <= a[k] and c[k] <= b[k] and a[k] + b[k] - c[k] <= d[k]
                            and p[k] <= d[k] and q[k] <= d[k]):
                        raise ValueError((j, ix, "D partition", k))


def windows(cells, cap):
    views = [{k: [] for k in VIEWS} for _ in FACES]
    availability = [0] * 5
    for j, (a, b, p, q) in enumerate(cells):
        if a[:4] != b[:4]:
            raise ValueError("M masks differ")
        for i in (0, 1, 2, 3):
            if not (p[i] + q[i] - a[i] <= cap[i] and a[i] <= p[i] and a[i] <= q[i]):
                raise ValueError(("intersection", i, j))
        for i in (4, 5, 6, 7):
            if a[i] > p[i] or b[i] > q[i]:
                raise ValueError(("added observations cut counts", i, j))
        x, y, z = sum(a[4:]), sum(p[4:]), sum(q[4:])
        if not (x == sum(b[4:]) == math.prod(a[:4]) and y == math.prod(p[:4]) and z == math.prod(q[:4])):
            raise ValueError(("denominator", j))
        which = 0 if x else 1 if y and z else 2 if y else 3 if z else 4
        availability[which] += 1
        for v, original, own, den in ((views[0], a, p, y), (views[1], b, q, z)):
            if den:
                record = (j, den, own[4:])
                v["N"].append(record)
                v["S" if x else "E"].append(record)
            if x:
                v["M"].append((j, x, original[4:]))
    return availability, views


def summarize(items):
    # Use a common integer scale for all four responses, whole panel and both splits.
    scale = math.lcm(*(n for _, n, _ in items))
    count, totals = [0, 0], [0, 0, 0, 0]
    sums = [[0] * 4 for _ in range(2)]
    high = [[0] * 3 for _ in range(2)]
    first = [[-1] * 3 for _ in range(2)]
    for i, den, cells in items:
        half, weight = i % 2, scale // den
        count[half] += 1
        total, top = sums[half], high[half]
        for k, value in enumerate(cells):
            totals[k] += value
            term = value * weight
            total[k] += term
            if k < 3 and term > top[k]:
                top[k] = term
                first[half][k] = i
    n = len(items)
    full = [x + y for x, y in zip(*sums)]
    require(sum(full) == n * scale, "scale")
    parts = []
    for h, size in enumerate((n, *count)):
        if size < 2:
            parts.append(("single" if size else "missing", size, (), 0, ()))
            continue
        kept = full if not h else sums[h - 1]
        pos = [h - 1] * 3 if h else [int(y > x) for x, y in zip(*high)]
        least = [kept[k] - high[pos[k]][k] for k in range(3)]
        remove = [first[pos[k]][k] for k in range(3)]
        divisor = (size - 1) * scale
        direction = next((AXES[k] for k in range(3) if 2 * least[k] > divisor), "mixed")
        parts.append((direction, size, least, divisor, remove))
    return scale, full, totals, parts


def compare_old(key, side, result, row):
    scale, nums, counts, parts = result
    n = parts[0][1]
    require((row["test"], row["side"], row["profile"], row["loci"]) ==
            (key, side, "main", "353"), key)
    for (vote, usable, *_), kind, length in zip(parts, PARTS, ("usable", "n0", "n1")):
        require((vote, usable) == (row[kind], int(row[length])), (key, side, kind, vote, row[kind]))
    for i, name in enumerate(AXES):
        require(counts[i] == int(row["count_" + name]), key)
        def near(col, num, den):
            if den:
                # G27 stores 15 significant figures. Rounding is never used in a vote.
                require(abs(float(row[col]) - num / den) < 1e-15, (key, col))
            else:
                require(row[col] == "", (key, col))
        near(name, nums[i], n * scale)
        if i < 3:
            near("min_" + name, parts[0][2][i] if n > 1 else 0, parts[0][3])


def recover(stats):
    (a, b, c, d) = (stats[k] for k in VIEWS)
    require(a[3][0][1] == b[3][0][1] and b[3][0][1] + d[3][0][1] == c[3][0][1], "partitions")
    for i in range(4):
        require(b[2][i] + d[2][i] == c[2][i], "raw N")
        require((b[1][i] * d[0] + d[1][i] * b[0]) * c[0] == c[1][i] * b[0] * d[0], "weighted N")


def numbers(stats):
    scale, nums, counts, parts = stats
    n = parts[0][1]
    means = [format(x / (n * scale), ".17g") for x in nums] if n else [""] * 4
    least = [format(x / parts[0][3], ".17g") for x in parts[0][2]] if n >= 2 else [""] * 3
    return [n, parts[0][0], *parts[1][:2], *parts[2][:2], *means, *counts, *least]


def explicit(items, result):
    # For the selected examples, check every deletion without using the maximum.
    scale, nums, totals, parts = result
    for group, (vote, size, least, den, _) in zip((items, [q for q in items if q[0] % 2 == 0],
                                                      [q for q in items if q[0] % 2]), parts):
        require(len(group) == size, "half selection")
        if not size:
            continue
        for i in range(4):
            terms = [Fraction(row[i], d) for _, d, row in group]
            total = sum(terms)
            if group is items:
                require(total == Fraction(nums[i], scale), "sum")
                require(totals[i] == sum(row[i] for _, _, row in items), "counts")
            if i < 3 and size >= 2:
                require(min((total - t) / (size - 1) for t in terms) == Fraction(least[i], den), "delete")


def audit_one(policy, key, loc, cells, cap, old, votes, counts, edges, output, examples):
    visibility, faces = windows(cells, cap)
    if output:
        output[1].writerow((key, *visibility))
    for i, x in enumerate(visibility):
        counts["availability", policy, i] += x
    counts["visibility", policy, int(bool(visibility[0])), int(bool(visibility[1]))] += 1
    for side, face in zip(FACES, faces):
        windows_by_key = {k: summarize(z) for k, z in face.items()}
        recover(windows_by_key)
        compare_old(key, side, windows_by_key["M"], next(old))
        for view, stats in windows_by_key.items():
            if output:
                output[0].writerow((key, side, view, *numbers(stats)))
            if key in EXAMPLES and side == "right":
                explicit(face[view], stats)
                examples.append([key, policy, side, view, *visibility, *numbers(stats)])
            parts = stats[-1]
            votes[key, side, view] = parts[0][0]
            for kind, (vote, usable, nums, den, drop) in zip(PARTS, parts):
                counts["vote", policy, side, view, kind, vote] += 1
                counts["used", policy, side, view, kind] += usable
                if usable < 2:
                    continue
                # For each part, one closest witness on each side and one exact tie.
                for k, v in enumerate(nums):
                    delta = 2 * v - den
                    relation = "+" if delta > 0 else "-" if delta < 0 else "="
                    tag = view, kind, relation
                    if not delta:
                        counts["tie", policy, side, view, kind, AXES[k]] += 1
                        require(vote == "mixed", (key, kind))
                    if tag not in edges or abs(delta) * edges[tag][1] < den * edges[tag][0]:
                        # Every selected witness has at least one nonzero contribution.
                        locus = loc[drop[k]] if drop[k] >= 0 else ""
                        edges[tag] = (abs(delta), den, policy, key, side, usable, AXES[k], locus, vote, v)
        for u, v in CHANGES:
            counts["transition", policy, side, u + v, votes[key, side, u], votes[key, side, v]] += 1


def classes(root, contexts, votes):
    base = root / "study/g27/g25/results"
    disputed = {r["node"]: r for r in rows(base, "disputed")}
    total = Counter()
    for r in rows(base, "decisions"):
        if r["node"] in disputed:
            require(disputed[r["node"]] == r, r["node"])
        for field in ("working", "strict"):
            total[field] += int(r[field])
    require(total == {"working": 11782, "strict": 2795} and len(disputed) == 469, "G27")
    g28 = {}
    for level in total:
        for r in rows(root / "study/g28/independent", "all18-2-" + level):
            if r["node"] in disputed:
                require(r["target"] == disputed[r["node"]]["id"], r["node"])
                g28[r["node"], level] = r["status"]
    relevant = defaultdict(list)
    for r in contexts:
        relevant[r["node"]].append(r)
    require(len(relevant) == 338 and relevant.keys() <= disputed.keys(), "contexts")
    table, causes = [], []
    for node, original in sorted(disputed.items()):
        items = relevant.get(node, ())
        w, t = (int(original[k]) for k in ("working", "strict"))
        scopes = sorted({r[role] for r in items for role in ROLES[:3]})
        states = []
        for view in "MSN":
            panels = [(test, side, votes[test, side, view]) for test in scopes for side in FACES]
            negatives = [p for p in panels if p[-1] in ("xy", "yz")]
            nonpositive = [p for p in panels if p[-1] != "xz"]
            label = ("untested" if not panels else "reverse" if negatives else
                     "incomplete" if nonpositive else "all_xz")
            keep_w, keep_t = w * int(not negatives), t * int(not nonpositive)
            require(keep_t <= keep_w, node)
            if view == "M":
                require((keep_w, keep_t) == (w, t), node)
            states.extend((label, keep_w, keep_t))
            for level, blockers in (("working", negatives if w else []), ("strict", nonpositive if t else [])):
                if blockers:
                    total[view + "_" + level] += 1
                    for test, side, vote in blockers:
                        causes.append([node, view, level, test, side, vote])
        require((int((node, "working") in g28), int((node, "strict") in g28)) == (w, t), node)
        table.append([node, original["id"], len(items), len(scopes), original["g11"],
                      original["g11_pass"], g28.get((node, "working"), ""),
                      g28.get((node, "strict"), ""), *states])
    return table, causes


def results(counts, edges, candidates, causes, tape):
    panels, changes, limits, coverage = [], [], [], []
    for policy in POLICIES:
        coverage.append([policy, *(counts["availability", policy, i] for i in range(5)),
                         counts["visibility", policy, 0, 0] + counts["visibility", policy, 0, 1],
                         counts["visibility", policy, 0, 1] + counts["visibility", policy, 1, 1]])
        for side in FACES:
            for view in VIEWS:
                for kind in PARTS:
                    key = (policy, side, view, kind)
                    panels.append([*key, counts[("used", *key)], *(counts[("vote", *key, s)] for s in STATES),
                                   *(counts[("tie", *key, a)] for a in AXES[:3])])
            for change in CHANGES:
                for before in STATES:
                    changes.append([policy, side, change, before,
                                    *(counts["transition", policy, side, change, before, after] for after in STATES)])
    for (view, kind, relation), (_, den, policy, key, side, used, axis, locus, vote, num) in sorted(edges.items()):
        f = Fraction(num, den)
        limits.append([view, kind, relation, policy, key, side, used, axis, locus,
                       vote, f.numerator, f.denominator, format(float(f), ".17g")])
    return {
        "candidates.tsv": tsv("node id contexts distinct g11 g11_pass g28_working g28_strict "
                              "M M_working M_strict S S_working S_strict N N_working N_strict", candidates),
        "blockers.tsv": tsv("node window level test side vote", causes),
        "availability.tsv": tsv("policy shared separate left right neither no_shared any_separate", coverage),
        "panels.tsv": tsv("policy side window part usable xz xy yz mixed single missing tie_xz tie_xy tie_yz", panels),
        "changes.tsv": tsv("policy side change before xz xy yz mixed single missing", changes),
        "limits.tsv": tsv("window part relation policy test side usable axis drop_locus vote numerator denominator shown", limits),
        "tapes.tsv": tsv("file bytes sha256 order", tape),
    }


def run(args, stack):
    root = args.root
    base = root / "study/g27/g25"
    archive = json.loads((base.parent / "transcripts.json").read_text(encoding="utf-8"))
    require(hashlib.sha256((args.paired / "trials.json").read_bytes()).hexdigest() ==
            archive["g25"]["new"], "paired transcript")
    for folder, include in (("inputs", ("matching", "contexts", "matrix", "comparisons")),
                            ("results", ("decisions", "disputed", "evidence"))):
        meta = json.loads((base / folder / "manifest.json").read_bytes())
        for name in include:
            file = name + ".tsv.gz"
            sha = hashlib.sha256()
            with gzip.open(base / folder / file, "rb") as f:
                while block := f.read(524288):
                    sha.update(block)
            require(meta[file]["sha256"] == sha.hexdigest(), file)
    old, new = [json.loads((f / "trials.json").read_bytes()) for f in (args.paired, args.own)]
    require(old["inputs"] == new["inputs"] ==
            hashlib.sha256((base / "inputs/manifest.json").read_bytes()).hexdigest(), "inputs")
    for name in ("loci", "z24-loci"):
        require(new["panels"][name] == old["panels"][name], name)
    output = []
    if args.dump:
        args.dump.mkdir(parents=True, exist_ok=True)
        for name, header in (
            ("panels", "test side window usable vote half0 n0 half1 n1 xz xy yz unresolved "
             "count_xz count_xy count_yz count_unresolved min_xz min_xy min_yz"),
            ("coverage", "test shared separate left right neither")
        ):
            f = stack.enter_context(gzip.open(args.dump / (name + ".tsv.gz"), "wt", encoding="utf-8", newline=""))
            output.append(csv.writer(f, delimiter="\t", lineterminator="\n"))
            output[-1].writerow(header.split())
    votes, counts, edges, all_ctx, tape, examples = {}, Counter(), {}, [], [], []
    loci = None
    for policy in POLICIES:
        keys, ctx = queries(base, policy)
        all_ctx.extend(ctx)
        evidence = (r for r in rows(base / "results", "evidence") if r["test"] in keys)
        with ExitStack() as cache:
            files = []
            for record, folder, mode in ((old, args.paired, "pair"), (new, args.own, "left"), (new, args.own, "right")):
                f, loc = trial(record, folder, mode, policy, keys, cache)
                files.append(f)
                if loci is None:
                    loci = loc
                require(loci == loc and len(set(loc)) == len(loc) == 353, "loci")
                name = f"nuclear-{policy}-main-{mode}.bin.gz"
                meta, = [entry for entry in record["trials"] if entry["file"] == name]
                order = hashlib.sha256("\n".join(loc + list(keys)).encode()).hexdigest()
                tape.append([name, meta["bytes"], meta["sha256"], order])
            outside_checks(files, keys, ctx)
            for (key, cap), cells in zip(keys.items(), sparse_counts(files, keys), strict=True):
                audit_one(policy, key, loci, cells, cap, evidence, votes, counts, edges, output, examples)
            require(next(evidence, None) is None, "trailing evidence")
            print(policy, len(keys), len(ctx), flush=True)
    candidates, causes = classes(root, all_ctx, votes)
    print("blocked nodes", dict(sorted(Counter((v, level) for _, v, level in {tuple(r[:3]) for r in causes}).items())))
    data = results(counts, edges, candidates, causes, tape)
    require(len(examples) == len(EXAMPLES) * len(VIEWS), "examples")
    data["examples.tsv"] = tsv("test policy side window shared separate left right neither usable "
                               "vote half0 n0 half1 n1 xz xy yz unresolved count_xz count_xy "
                               "count_yz count_unresolved min_xz min_xy min_yz", examples)
    return data


def summary(root):
    """Internal consistency of the small tables only, with no count packages."""
    def data(name):
        with (HERE / (name + ".tsv")).open(encoding="utf-8") as f:
            return list(csv.DictReader(f, delimiter="\t"))

    panels = {(r["policy"], r["side"], r["window"], r["part"]): r for r in data("panels")}
    require(len(panels) == 48, "panels")
    for (p, side, window, part), r in panels.items():
        require(sum(int(r[q]) for q in STATES) == POLICIES[p][1], "panels")
        if part == "vote":
            halves = [panels[p, side, window, k] for k in PARTS[1:]]
            require(sum(int(q["usable"]) for q in halves) == int(r["usable"]), "split counts")
    for r in data("availability"):
        p = r["policy"]
        m, joint, l, t, neither = (int(r[k]) for k in ("shared", "separate", "left", "right", "neither"))
        require(m + joint + l + t + neither == POLICIES[p][1] * 353, p)
        for side, own in zip(FACES, (l, t)):
            for view, n in zip(VIEWS, (m, m, m + joint + own, joint + own)):
                require(int(panels[p, side, view, "vote"]["usable"]) == n, (p, side, view))
    changed = Counter()
    for r in data("changes"):
        p, side, change, before = (r[k] for k in ("policy", "side", "change", "before"))
        u, v = change
        require(sum(int(r[k]) for k in STATES) == int(panels[p, side, u, "vote"][before]), change)
        for k in STATES:
            changed[p, side, change, k] += int(r[k])
    for p in POLICIES:
        for side in FACES:
            for change in CHANGES:
                for k in STATES:
                    require(changed[p, side, change, k] == int(panels[p, side, change[1], "vote"][k]), k)
    for r in data("limits"):
        delta = 2 * int(r["numerator"]) - int(r["denominator"])
        require(r["relation"] == ("+" if delta > 0 else "-" if delta < 0 else "="), r["test"])
    g = root / "study/g27/g25"
    scope = defaultdict(set)
    uses = Counter()
    for r in rows(g / "inputs", "contexts"):
        if r["peer"] == "nuclear":
            scope[r["node"]].update(r[k] for k in ROLES[:3])
            uses[r["node"]] += 1
    failures = set()
    for r in data("blockers"):
        require(r["test"] in scope[r["node"]] and r["side"] in FACES, r["test"])
        require(r["vote"] in (("xy", "yz") if r["level"] == "working" else STATES[1:]), r["vote"])
        failures.add((r["node"], r["window"], r["level"]))
    prior = {r["node"]: r for r in rows(g / "results", "disputed")}
    seen = set()
    for r in data("candidates"):
        n = r["node"]
        require(n not in seen and r["id"] == prior[n]["id"], n)
        seen.add(n)
        require(int(r["contexts"]) == uses[n] and int(r["distinct"]) == len(scope[n]), n)
        for kind in ("working", "strict"):
            for window in "MSN":
                keep = prior[n][kind] == "1" and (n, window, kind) not in failures
                require(keep == (r[window + "_" + kind] == "1"), n)
    require(seen == prior.keys(), "disputed")
    for k in ("working", "strict"):
        projections = {r["node"]: r for r in rows(root / "study/g28/independent", "all18-2-" + k)}
        for r in data("candidates"):
            n = r["node"]
            require(r["g28_" + k] == projections.get(n, {}).get("status", ""), n)
            require((r["g11"], r["g11_pass"]) == (prior[n]["g11"], prior[n]["g11_pass"]), n)
    print("small tables and G27/G28 scope agree (no binary counts read)")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path("."))
    parser.add_argument("--paired", type=Path)
    parser.add_argument("--own", type=Path)
    parser.add_argument("--dump", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if not (args.own or args.paired or args.dump or args.write):
        summary(args.root)
        return
    if not (args.own and args.paired):
        parser.error("fresh counts require --paired and --own")
    with ExitStack() as stack:
        files = run(args, stack)
    for name, data in files.items():
        if args.write:
            (HERE / name).write_bytes(data)
        require((HERE / name).read_bytes() == data, name)
    print("all checks passed")


if __name__ == "__main__":
    main()
