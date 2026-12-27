"""Independent G35 four-point count. Input trees have only numeric G10 leaf IDs."""

import argparse
import csv
import gzip
import io
import json
import re
import subprocess
from collections import Counter, defaultdict
from hashlib import sha256
from itertools import product
from math import prod
from pathlib import Path
from tempfile import TemporaryDirectory

STUDY = Path("study")
G33 = STUDY / "g33"
PANELS = ("main", "strict", "reduced")
OUTER = ("base", "a", "b", "common")
HEADER = "panel gene test x z y d xz xy yz unresolved".split()


def need(ok, message):
    if not ok:
        raise ValueError(message)


def rows(path):
    with (gzip.open(path, "rt", encoding="ascii") if path.suffix == ".gz" else
          path.open(encoding="ascii")) as f:
        yield from csv.DictReader(f, delimiter="\t")


def g33(name):
    return rows(G33 / "inputs" / (name + ".tsv.gz"))


def digest(text):
    return sha256(text.encode("ascii")).hexdigest()


def listed(items):
    return ",".join(map(str, sorted(items)))


def grammar(text):
    # Numeric labels only. Reject internal labels, repeated leaves, empty
    # subtrees, unbalanced parentheses and trailing material.
    need(text and text.endswith(";"), "missing tree terminator")
    tokens = re.findall(r"[(),;]|[1-9][0-9]*", text)
    need("".join(tokens) == text, "not a numeric Newick")
    seen, depth, child = set(), 0, True
    for j, tok in enumerate(tokens):
        if tok == "(":
            need(child, ("unexpected open", j))
            depth += 1
        elif tok == ")":
            need(depth and not child, ("unexpected close", j))
            depth -= 1
        elif tok == ",":
            need(depth and not child, ("unexpected separator", j))
            child = True
        elif tok == ";":
            need(not child and not depth and j == len(tokens)-1, "incomplete tree")
        else:
            need(child and tok not in seen, ("duplicate or misplaced label", tok))
            child = False
            seen.add(tok)
            tok = int(tok)
        yield tok


def original_trees(universe, to_left):
    # Rebuild projected G10 and Kew 3.0 ancestor memberships from the
    # uncontracted public hierarchies. No G33 or G35 counter is imported.
    parent, tips, ids = {}, {}, {}
    for r in rows(STUDY / "g27/g23/inputs/scaffold.tsv.gz"):
        k, p = r["node"], r["parent"]
        need(k not in parent and (p in parent if parent else not p), k)
        parent[k], ids[k] = p, r["id"]
        a = int(r["left"] or 0)
        tips[k] = {a} if a in universe else set()
    for k in reversed(parent):
        if parent[k]:
            tips[parent[k]].update(tips[k])
    source = STUDY / "kew3/numeric/topologies.tsv.gz"
    with gzip.open(source, "rt", encoding="ascii") as f:
        need(f.readline().strip() == "locus\ttree", source)
        tag, tree = f.readline().strip().split("\t")
    need(tag == "species", source)
    stack, serial = [], 0
    copies = defaultdict(list)
    for tok in grammar(tree):
        if tok == "(":
            serial += 1
            k = f"r3-n{serial:05d}"
            parent[k], tips[k] = stack[-1] if stack else "", set()
            stack.append(k)
        elif tok == ")":
            k = stack.pop()
            if stack:
                tips[stack[-1]].update(tips[k])
                if len(tips[k]) > 1:
                    copies[frozenset(tips[k])].append(k)
        elif tok in to_left:
            tips[stack[-1]].add(to_left[tok])
    need(tips["i10-n00001"] == tips["r3-n00001"] == universe, "projected roots")
    return parent, tips, ids, copies


def nearest(k, d, parent, tips):
    while k:
        if selected := d.intersection(tips[k]):
            return k, selected
        k = parent[k]
    raise ValueError("no exterior")


def recover():
    pairs = list(rows(STUDY / "kew3_pair/pairs.tsv.gz"))
    links = {int(r["k3_row"]): int(r["left"]) for r in pairs}
    universe = set(links.values())
    need(len(pairs) == len(links) == len(universe) == 7239, "registry uniqueness")
    expected = json.loads((G33 / "inputs/summary.json").read_bytes())
    need(digest(listed(universe)) == expected["universe"], "G33 universe")
    parent, tips, ids, copies = original_trees(universe, links)
    # Read compact G33 arms without materializing a full D copy per test.
    compact = {}
    for r in g33("matrix"):
        need(r["test"] not in compact and r["mode"] in ("include", "exclude"), r["test"])
        q = [{int(x) for x in r[k].split(",") if x} for k in "xzyd"]
        need(set.union(*q) <= universe, r["test"])
        need(len(set.union(*q)) == sum(map(len, q)), r["test"])
        compact[r["test"]] = (r["mode"], q)
    tests = {r["test"]: r for r in g33("tests")}
    original = json.loads((G33 / "counts/index.json").read_bytes())
    need(list(compact) == list(tests) == original["tests"] and len(tests) == 2837, "G33 order")
    cases, checked = {}, set()
    for r in g33("cases"):
        node = r["node"]
        published = r["published"].split(",")
        a, b = tips[node], tips[published[0]]
        key = (node, r["b_sha256"])
        need(key not in cases and r["id"] == ids[node], key)
        need(r["a_sha256"] == digest(listed(a)) and r["b_sha256"] == digest(listed(b)), key)
        need(sorted(published) == sorted(copies[frozenset(b)]), ("published copies", key))
        x, z, y, d = a & b, a - b, b - a, universe - a - b
        pa, da = nearest(node, d, parent, tips)
        pb, db = nearest(published[0], d, parent, tips)
        need(pa == r["a_ancestor"] and pb == r["b_ancestor"], key)
        for branch in published[1:]:
            need(nearest(branch, d, parent, tips) == (pb, db), (branch, key))
        c = da & db
        sizes = [len(v) for v in (x, z, y, d, da, db, c, d-da-db)]
        need(sizes == [int(r[k]) for k in "x z y d da db c rest".split()], key)
        for zone, exterior in zip(OUTER, (d, da, db, c), strict=True):
            test = r[zone]
            if not exterior:
                need(zone == "common" and not test, key)
                continue
            mode, q = compact[test]
            arms = [x, z, y, exterior]
            stored = q[3] if mode == "include" else universe.difference(*q)
            need(q[:3] + [stored] == arms, (test, key))
            if test not in checked:
                sig = digest("|".join(map(listed, arms)))
                summary = tests[test]
                need(sig == summary["sha256"] and test == "g33-" + sig[:20], test)
                for name, arm in zip("xzyd", arms, strict=True):
                    need(len(arm) == int(summary[name]) and min(arm) == int(summary["min_"+name]), test)
                checked.add(test)
        cases[key] = r
    need(len(cases) == 1064 and len({k for k, _ in cases}) == 248 and checked == tests.keys(),
         "missing G33 cases")
    need(sum(len(r["published"].split(",")) for r in cases.values()) == 1176, "G33 original branches")
    need(sum(not r["common"] for r in cases.values()) == 428, "G33 empty C")
    return universe, compact, cases, original["loci"]


def restrict(compact, visible):
    for test, (mode, q) in compact.items():
        arms = [v & visible for v in q]
        if mode == "exclude":
            arms[3] = visible.difference(*arms)
        if all(arms):
            yield test, tuple(tuple(sorted(region)) for region in arms)


def distances(text):
    # Give each nonterminal node its own bit. A tip's parent path is
    # the set of internal nodes encountered before the terminal edge.
    path, new, current, ancestors = {}, 1, 0, []
    for tok in grammar(text):
        if tok == "(":
            ancestors.append(current)
            current |= new
            new <<= 1
        elif tok == ")":
            current = ancestors.pop()
        elif isinstance(tok, int):
            path[tok] = current
    return path


def tally(paths, query):
    visible = [[paths[k] for k in region if k in paths] for region in query]
    sizes = tuple(map(len, visible))
    counts = [0, 0, 0, 0]
    if min(sizes):
        # XOR counts nonshared internal edges. The two terminal edges
        # would add the same constant to all three distance sums.
        for x, z, y in product(*visible[:3]):
            xz, xy, yz = (x ^ z).bit_count(), (x ^ y).bit_count(), (y ^ z).bit_count()
            for d in visible[3]:
                a = xz + (y ^ d).bit_count()
                b = xy + (z ^ d).bit_count()
                c = yz + (x ^ d).bit_count()
                if a == b == c:
                    counts[3] += 1
                elif a < b == c:
                    counts[0] += 1
                elif b < a == c:
                    counts[1] += 1
                elif c < a == b:
                    counts[2] += 1
                else:
                    raise ValueError("four-point metric violated")
    need(sum(counts) == prod(sizes), "quartet denominator")
    return sizes + tuple(counts)


def observed(scope):
    roster = list(rows(scope / "pairs.tsv"))
    ids = sorted(int(r["left"]) for r in roster)
    need(len(ids) == len(set(ids)) == 442, "GPWG roster")
    leaves = {
        (name, "species"): {int(r["left"]) for r in roster if r[f"s{i}"] == "1"}
        for i, name in enumerate(PANELS, 1)
    }
    for r in rows(scope / "genes.tsv.gz"):
        p = PANELS[int(r["dataset"])-1]
        key = (p, r["tag"])
        bits = int(r["exact"], 16)
        visible = {k for i, k in enumerate(ids) if bits & (1 << i)}
        need(key not in leaves and len(visible) == bits.bit_count() == int(r["n_exact"]), key)
        need(visible <= leaves[p, "species"], key)
        leaves[key] = visible
    return leaves


def load(path, scope, universe, genes):
    with (gzip.open(path, "rb") if path.suffix == ".gz" else path.open("rb")) as f:
        h = sha256(f.read()).hexdigest()
    need(h == "5ac3d4a098b2520944a6accb4be300fd3cb120cfa81edc3d3ff990365bd0f05b", path)
    source, expected, union = {}, observed(scope), set()
    for r in rows(path):
        key = (r["panel"], r["gene"])
        need(key not in source and key in expected, key)
        if key[1] != "species":
            need(key[1][:4] in genes, key)
        desc = distances(r["tree"])
        need(desc.keys() == expected.pop(key) and desc.keys() <= universe, key)
        union.update(desc)
        source[key] = r["tree"]
    need(not expected and len(source) == 980 and len(union) == 429, "tree inventory")
    return source, union, h


def run(src, queries, work, cxx):
    exe = work / "points"
    transcript = work / "counts"
    subprocess.run([cxx, "-O3", "-std=c++17", str(Path(__file__).with_name("points.cpp")),
                    "-o", str(exe)], check=True)
    with transcript.open("wb") as f, subprocess.Popen([exe], stdin=subprocess.PIPE,
                                                     stdout=f, text=True) as worker:
        with worker.stdin as stream:
            print(len(queries), len(src), file=stream)
            for q in queries.values():
                for zone in q:
                    print(len(zone), *zone, file=stream)
            for tree in src.values():
                print(tree, file=stream)
        need(worker.wait() == 0, "four-point worker")
    return transcript


def check_output(transcript, src, queries):
    with transcript.open(encoding="ascii") as f:
        for (panel, gene), tree in src.items():
            path = distances(tree)
            for test, q in queries.items():
                data = tuple(map(int, next(f).split()))
                key = (panel, gene, test)
                size = tuple(sum(k in path for k in arm) for arm in q)
                need(len(data) == 8 and min(data) >= 0 and data[:4] == size, key)
                need(sum(data[4:]) == prod(size), key)
                # Cross-check all small cells by XOR of internal path sets.
                if 0 < prod(size) <= 1000:
                    need(tally(path, q) == data, key)
                yield (*key, *data)
        need(not f.read(), "trailing counts")


def tsv(header, data):
    buf = io.StringIO()
    writer = csv.writer(buf, delimiter="\t", lineterminator="\n")
    writer.writerow(header)
    writer.writerows(data)
    return buf.getvalue().encode("ascii")


def summary(data, cases, src, queries):
    split = Counter((p, g[:4]) for p, g in src if g != "species")
    blocks = {}
    for p in PANELS:
        blocks[p] = {}
        for name in ("species", "single", "split"):
            chosen = [r for r in data if r[0] == p and
                      ("species" if r[1] == "species" else
                       "single" if split[p, r[1][:4]] == 1 else "split") == name]
            live = [r for r in chosen if min(r[3:7])]
            covered = {r[2] for r in live}
            blocks[p][name] = dict(
                trees=len(chosen)//len(queries), rows=len(chosen), measured=len(live),
                tests=len(covered), missing=len(chosen)-len(live),
                cases=sum(r["base"] in covered for r in cases.values()),
                nodes=len({r["node"] for r in cases.values() if r["base"] in covered}),
                quartets=sum(sum(r[7:]) for r in live), unresolved=sum(r[-1] for r in live),
                xor_checks=sum(prod(r[3:7]) <= 1000 for r in live),
            )
    return blocks


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--trees", type=Path, default=STUDY / "g35/inputs/trees.tsv.gz")
    parser.add_argument("--scope", type=Path, default=STUDY / "grass_scope")
    parser.add_argument("--out", type=Path, help="optional directory for all regenerated tables")
    parser.add_argument("--cxx", default="c++")
    args = parser.parse_args()
    universe, compact, cases, genes = recover()
    src, union, h = load(args.trees, args.scope, universe, genes)
    queries = dict(restrict(compact, union))
    need(len(queries) == 64 and queries["g33-aa83cf93a13161247c7c"] ==
         ((4193,), (4196,), (4130,), (4202,)), "coverage")
    if args.out is not None:
        args.out.mkdir(parents=True, exist_ok=True)
        for name in ("counts.tsv.gz", "tests.tsv", "summary.json"):
            need(not (args.out / name).exists(), f"choose an empty directory for {name}")
    with TemporaryDirectory(dir=args.out) as temp:
        transcript = run(src, queries, Path(temp), args.cxx)
        data = list(check_output(transcript, src, queries))
    tests = tsv(["test"], ((q,) for q in queries))
    counts = tsv(HEADER, data)
    doc = dict(trees_sha256=h, tests_sha256=sha256(tests).hexdigest(),
               counts_sha256=sha256(counts).hexdigest(), tests=len(queries), rows=len(data),
               panels=summary(data, cases, src, queries))
    text = json.dumps(doc, indent=2) + "\n"
    expected = json.loads(Path(__file__).with_name("summary.json").read_bytes())
    need(expected == doc, "result differs from independent G35 summary")
    if args.out is not None:
        blob = gzip.compress(counts, compresslevel=7, mtime=0)
        (args.out / "counts.tsv.gz").write_bytes(blob[:9] + b"\xff" + blob[10:])
        (args.out / "tests.tsv").write_bytes(tests)
        (args.out / "summary.json").write_text(text, encoding="ascii")
    print(doc["tests"], "tests,", doc["rows"], "rows, all scopes and counts verified")
    print(doc["counts_sha256"], " counts.tsv")


if __name__ == "__main__":
    main()
