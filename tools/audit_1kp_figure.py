"""Read the content stream of the 2019 OneKP supplementary figure with pypdf.
No PyMuPDF, name-based topology or imported graphic assignments are used.
"""

import argparse
import csv
import gzip
import re
from collections import Counter, defaultdict
from hashlib import sha256
from io import StringIO
from pathlib import Path

import openpyxl
from pypdf import PdfReader


def drawing(p):
    cmap = {}
    for name in ("/C2_0", "/C2_1"):
        font = p["/Resources"]["/Font"][name].get_object()
        widths = font["/DescendantFonts"][0].get_object()["/W"][1]
        cmap[name] = {
            int(a, 16): (chr(int(b, 16)), widths[int(a, 16)] / 1000)
            for a, b in re.findall(
                rb"<([0-9a-fA-F]{4})> <([0-9a-fA-F]{4})>", font["/ToUnicode"].get_data()
            )
        }
    edges, arcs, marks, labels, tips = {}, {}, {}, {}, {}
    texts = []
    index = -1
    # Each graphic has a separate non-nested q/cm/.../Q context on this page.
    for args, op in p.get_contents().operations:
        if op == b"q":
            index += 1
            points = []
            dash = False
        if op == b"cm":
            a, b, c, d, x, y = args
        if op == b"rg":
            color = tuple(args)
        if op == b"d":
            dash = True
        if op in (b"m", b"l", b"c"):
            u, v = args[-2:]
            points.append(complex(x + a * u + c * v, y + b * u + d * v))
        if op == b"S":
            if dash:
                leader = points
            else:
                edges[index] = points[:2]
                if len(points) > 2:
                    arcs[index] = points[2], points[-1]
        if op == b"B":
            style = {(1, 0, 0): "red", (1, 0.549, 0): "yellow", (0, 0, 1): "square"}[
                color
            ]
            assert len(points) == (4 if style == "square" else 10)
            marks[index] = (sum(points) / len(points), style)
        if op == b"Tf":
            font = args[0]
        if op == b"Tm":
            a, b, c, d, x, y = args
            origin, along, up = complex(x, y), complex(a, b), complex(c, d)
        if op in (b"TJ", b"Tj") and font in cmap:
            seq = args[0] if op == b"TJ" else args
            run = []
            pos = 0
            for token in seq:
                if isinstance(token, str):
                    for char in token:
                        glyph, w = cmap[font][ord(char)]
                        run.append((glyph, pos, pos + w))
                        pos += w
                else:
                    pos -= token / 1000
            word = "".join(g for g, _, _ in run)
            # Each sample label follows its own dashed leader.
            if font == "/C2_0":
                tips[word] = leader[1]
            else:
                texts.append(word.split())
                for r in re.finditer(r"\S+", word):
                    start, end = run[r.start()][1], run[r.end() - 1][2]
                    labels[r.group()] = (origin + along * (start + end) / 2, along, up)
    return edges, arcs, marks, labels, tips, texts


def dist(p, t):
    a, b = t
    return abs(p - a - (b - a) * max(0, min(1, ((p - a) / (b - a)).real)))


def read(p):
    with gzip.open(p, "rt") if str(p).endswith(".gz") else open(p) as f:
        return list(csv.DictReader(f, delimiter="\t"))


def sample_id(text):
    if text == "'Cyame v1.0'":
        return "Cyame_v1.0"
    return (
        text.rsplit("_", 1)[1]
        if re.search("_[A-Z]{4}$", text)
        else "_".join(text.rsplit("_", 2)[1:])
    )


def reconstruct(pdf):
    edges, arcs, marks, labels, words, texts = drawing(PdfReader(pdf).pages[19])

    # Match touching line endpoints, never a tip label or a biological name.
    def index(items):
        grid = defaultdict(list)
        for k, z in items:
            grid[round(z.real * 100), round(z.imag * 100)].append((k, z))

        def lookup(z):
            x, y = round(z.real * 100), round(z.imag * 100)
            hits = [
                k
                for dx in (-1, 0, 1)
                for dy in (-1, 0, 1)
                for k, w in grid.get((x + dx, y + dy), ())
                if abs(w - z) < 0.002
            ]
            assert len(hits) == 1, (z, hits)
            return hits[0]

        return lookup

    inner = index((k, t[1]) for k, t in edges.items())
    outer = index((k, t[0]) for k, t in edges.items())
    leaf = {outer(z): sample_id(w) for w, z in words.items()}
    kids = {k: [inner(z) for z in points] for k, points in arcs.items()}
    parent = {c: k for k, children in kids.items() for c in children}
    assert len(parent) == 2 * len(kids) and len(leaf) == len(words)
    assert leaf.keys() == edges.keys() - kids.keys()
    (root,) = edges.keys() - parent.keys()
    pos = defaultdict(list)
    for k, (z, color) in marks.items():
        pair = sorted((dist(z, u), e) for e, u in edges.items())[:2]
        assert pair[0][0] < 0.05 and pair[1][0] > 10, pair
        pos[pair[0][1]].append(k)
    byedge = {}
    # A paired inscription is ONE text object. Match its centre to a line midpoint.
    for group in texts:
        z = sum(labels[c][0] - 0.26 * labels[c][2] for c in group) / len(group)
        pair = sorted((abs(z - sum(t) / 2), k) for k, t in edges.items())[:2]
        assert pair[0][0] < 3 and pair[1][0] > 10, (group, pair)
        k = pair[0][1]
        assert len(group) == len(pos[k]) and k not in byedge, (group, k, pos[k])
        byedge[k] = group
    assert set(byedge) == set(pos)
    return edges, marks, labels, words, leaf, kids, parent, root, pos, byedge


BASE = Path(__file__).resolve().parents[1]


def descendants(kids, leaf, root):
    sets = {}

    def visit(n):
        assert n not in sets
        sets[n] = (
            frozenset([leaf[n]])
            if n in leaf
            else frozenset.union(*(visit(c) for c in kids[n]))
        )
        return sets[n]

    visit(root)
    assert len(sets) == len(kids) + len(leaf)
    return sets


def worksheet(path):
    book = openpyxl.load_workbook(path, read_only=True)
    try:
        return [
            (n, r) for n, r in enumerate(book.active.values, 1) if n > 1 and r and r[1]
        ]
    finally:
        book.close()


def string(v):
    if v is None:
        return ""
    if hasattr(v, "year"):
        # Preserve the original Excel serial, never infer a range from a calendar date.
        v = openpyxl.utils.datetime.to_excel(v)
    if isinstance(v, float) and v.is_integer():
        return str(int(v))
    return str(v).strip()


def output(suffix, entries, check):
    path = BASE / "docs/research" / ("87-" + suffix + ".tsv")
    buf = StringIO()
    writer = csv.DictWriter(buf, list(entries[0]), delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerows(entries)
    if check:
        assert path.read_text(encoding="utf-8") == buf.getvalue(), path
    else:
        path.write_text(buf.getvalue(), encoding="utf-8")
    print(path.name, len(entries))


def run(src, trial, check):
    paths = []
    for n, digest in [
        (1, "3efd7490e5b5df7cbfda94f8633432ba8f3a720878ec63ddd13cbf31541e3878"),
        (3, "f884322ba5861aa4c51a6e58e40ccb92ef38dd32c03be8f0f29c18adce177335"),
        (4, "bd0f06fd0322cb920d0b99a2fcb3b5401ebe24567c71e1234e63c79bf507bf43"),
    ]:
        (path,) = src.glob(f"41586_2019_1693_MOESM{n}_ESM.*")
        assert sha256(path.read_bytes()).hexdigest() == digest
        paths.append(path)
    edges, marks, labels, words, leaf, kids, parent, root, pos, byedge = reconstruct(
        paths[0]
    )
    fs = descendants(kids, leaf, root)
    tree = read(BASE / "data/genetic/onekp.tsv.gz")
    children = defaultdict(list)
    tips = {}
    for r in tree:
        if r["parent"]:
            children[r["parent"]].append(r["id"])
        else:
            crown = r["id"]
        if r["sample"]:
            tips[r["id"]] = r["sample"].removeprefix("1kp-")
    sets = descendants(children, tips, crown)
    lookup = {s: k for k, s in sets.items()}
    assert len(lookup) == 1383 and set(lookup) <= set(fs.values())
    assert {r["sample"] for r in read(BASE / "data/genetic/onekp_samples.tsv.gz")} == {
        "1kp-" + s for s in sets[crown]
    }
    samples = worksheet(paths[1])
    codes = {r[1]: (n, r[2]) for n, r in samples}
    printed = {sample_id(w): w for w in words}
    assert len(printed) == len(samples) == len(codes) == len(leaf) == 1178
    assert set(codes) == set(printed) == set(leaf.values())
    discrepancies = []
    for code, (n, name) in codes.items():
        text = printed[code]
        if text.removesuffix("_" + code).replace("_", " ") != name.strip():
            discrepancies.append(
                {
                    "code": code,
                    "figure": text,
                    "sheet3_row": n,
                    "table_name": name,
                    "angiosperm": int(code in sets[crown]),
                }
            )
    tab = worksheet(paths[2])
    stars = {r[1]: (n, r) for n, r in tab}
    assert len(stars) == len(tab) == 244

    # Check independent results against the exported graphic, without sibling-order assumptions.
    def key(k):
        return f"fig8-n{k:04d}"

    fig = read(trial / "figure.tsv")
    assert len(fig) == len(edges) and {int(r["graphic"]) for r in fig} == set(edges)
    for r in fig:
        n = int(r["graphic"])
        assert r["id"] == key(n) and r["parent"] == (
            key(parent[n]) if n in parent else ""
        )
        assert r["sample"] == ("1kp-" + leaf[n] if n in leaf else "")
    exported = read(trial / "samples.tsv")
    assert len(exported) == len(leaf)
    assert {(r["sample"], r["code"], r["printed"]) for r in exported} == {
        ("1kp-" + k, k, v) for k, v in printed.items()
    }
    rows = read(trial / "markers.tsv")
    marked = {r["code"]: r for r in rows}
    assert (
        len(rows) == len(marked) == len(marks) == 259 and labels.keys() == marked.keys()
    )
    counts = Counter()
    groups = []
    for edge, codes in sorted(byedge.items()):
        desc = fs[edge]
        scope = (
            "within"
            if desc <= sets[crown]
            else "ancestral"
            if sets[crown] < desc
            else "external"
        )
        if scope == "external":
            assert not desc & sets[crown]
        symbols = sorted(pos[edge])
        (style,) = {marks[i][1] for i in symbols}
        projection = lookup.get(desc, "")
        assert bool(projection) == (scope == "within")
        group = ",".join(map(str, symbols))
        assert set(symbols) == {int(marked[c]["marker"]) for c in codes}
        table_rows = []
        maps = []
        for c in codes:
            r = marked[c]
            counts[scope, style] += 1
            assert (
                r["node"],
                r["style"],
                r["scope"],
                r["descendants"],
                r["one_kp"],
            ) == (
                key(edge),
                style,
                scope,
                str(len(desc)),
                projection,
            )
            if "symbol_group" in r:
                assert r["symbol_group"] == group
                assert r["label_mode"] == (
                    "single" if len(codes) == 1 else "paired_unordered"
                )
            assert (c in stars) == (style != "square")
            if c in stars:
                n, s = stars[c]
                table_rows.append(str(n))
                maps.append(string(s[4]))
                actual = [
                    r[x]
                    for x in (
                        "table_row",
                        "index",
                        "mixture",
                        "orthopipe",
                        "maps",
                        "prior",
                        "starred",
                    )
                ]
                expected = [
                    str(n),
                    string(s[0]),
                    *(string(v) for v in s[2:5]),
                    "new" if str(s[5]).startswith("New") else "cited",
                    str(int("*" in s[5])),
                ]
                assert actual == expected, (c, actual, expected)
        outer, inner = edges[edge]

        def fraction(z, inner=inner, outer=outer):
            return ((z - inner) / (outer - inner)).real

        center = sum(labels[c][0] - 0.26 * labels[c][2] for c in codes) / len(codes)
        groups.append(
            {
                "edge": key(edge),
                "scope": scope,
                "tips": len(desc),
                "one_kp": projection,
                "leaves_if_small": ",".join(sorted(desc)) if len(desc) <= 5 else "",
                "graphic_set": group,
                "style": style,
                "inscription": " ".join(codes),
                "table_rows": "|".join(table_rows),
                "maps": "|".join(maps),
                "yellow_with_maps": int(style == "yellow" and any(maps)),
                "symbol_fraction": ",".join(
                    f"{fraction(marks[k][0]):.3f}" for k in symbols
                ),
                "text_fraction": ",".join(
                    f"{fraction(labels[c][0]):.3f}" for c in codes
                ),
                "max_symbol_error_pt": f"{max(dist(marks[i][0], edges[edge]) for i in symbols):.4f}",
                "inscription_error_pt": f"{abs(center - (outer + inner) / 2):.4f}",
            }
        )
    assert set(stars) == {k for k, r in marked.items() if r["style"] != "square"}
    output("inscriptions", groups, check)
    output("leaf-names", discrepancies, check)
    print("Root:", root, "clades:", len(lookup), "symbol counts:", counts)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable Python assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--source", type=Path, default=BASE / ".work/onekp-wgd")
    parser.add_argument("--trial", type=Path, default=BASE / "data/polyploidy")
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    run(args.source, args.trial, args.check)
