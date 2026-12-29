"""Compare G42 tables and re-score named placement witnesses and both fixed controls."""

import argparse
import re
from collections import Counter, defaultdict
from functools import lru_cache
from hashlib import sha256
from pathlib import Path

from study.g40.constraints.history import check, read
from study.g40.constraints.storage import digest

from .positions import HERE, labels

CASE = ["panel", "layer", "policy"]
OUTCOME = CASE + ["treatment", "root", "cost", "score", "optima"]


def key(row, fields):
    return tuple(row[x] for x in fields)


def unique(rows, fields):
    out = {}
    for row in rows:
        k = key(row, fields)
        check(k not in out, ("duplicate row", fields, k))
        out[k] = row
    return out


def parse(text):
    """Rebuild the parent map from a labeled, branch-length-free Newick."""
    tokens = re.findall(r"[a-zA-Z0-9-]+|[(),;]", text.strip())
    check("".join(tokens) == text.strip(), "unrecognized Newick field")
    stack = []
    parent = {}
    for i, token in enumerate(tokens):
        if token == "(":
            stack.append([])
        elif token not in ",);":
            check(stack, "unbalanced Newick")
            if tokens[i - 1] == ")":
                children = stack.pop()
                check(len(children) > 1, "unary node")
                for x in children:
                    check(x not in parent, "duplicate edge")
                    parent[x] = token
            if stack:
                stack[-1].append(token)
            else:
                check(
                    i == len(tokens) - 2 and tokens[-1] == ";" and token not in parent,
                    "bad root",
                )
                parent[token] = ""
    check(not stack and parent, "unclosed Newick")
    return parent


def fixed(parent, obs, cost):
    """Optimize a single fixed cost on every edge, with every tied vector."""
    a, b = map(int, cost.split(":"))
    children = defaultdict(list)
    for k, p in parent.items():
        children[p].append(k)
    (root,) = children[""]
    check(obs.keys() <= parent.keys(), "extraneous observations")

    @lru_cache(None)
    def visit(k, state):
        best = 0
        vectors = {(0, 0)}
        for c in children[k]:
            score = None
            options = set()
            for s in (obs[c],) if c in obs else (0, 1):
                subtotal, ways = visit(c, s)
                g = int(s > state)
                l = int(s < state)
                total = subtotal + g * a + l * b
                if score is None or total < score:
                    options.clear()
                    score = total
                if score == total:
                    options.update((i + g, j + l) for i, j in ways)
            best += score
            vectors = {(i + x, j + y) for i, j in vectors for x, y in options}
        return best, vectors

    answers = {}
    for model, roots in (("0", (0,)), ("1", (1,)), ("free", (0, 1))):
        score = min(visit(root, r)[0] for r in roots)
        ways = [
            (r, g, l)
            for r in roots
            if visit(root, r)[0] == score
            for g, l in visit(root, r)[1]
        ]
        answers[model] = (
            str(score),
            "|".join(f"{r},{g},{l}" for r, g, l in sorted(ways)),
        )
    visit.cache_clear()
    return answers


def run(study, chen=None):
    top = study / "g42/positions"
    primary = study / "g42/results"
    own = HERE / "results"
    source = HERE / "structure"
    for folder in (own, source):
        for row in read(folder / "manifest.tsv"):
            check(digest(folder / row["file"]) == row["sha256"], row)
    for name, other, fields in (
        ("anchors", "anchors", "unit parent"),
        ("targets", "backbone", "node parent"),
    ):
        cols = CASE + fields.split()
        check(
            Counter(key(r, cols) for r in read(source / (name + ".tsv.gz")))
            == Counter(key(r, cols) for r in read(top / (other + ".tsv.gz"))),
            ("structure", name),
        )
    internal = defaultdict(dict)
    for name, col in (("targets", "node"), ("anchors", "unit")):
        for r in read(source / (name + ".tsv.gz")):
            internal[key(r, CASE)][r[col]] = r["parent"]
    domains = defaultdict(dict)
    for r in read(source / "blocks.tsv.gz"):
        domains[key(r, CASE)][r["block"]] = r
    other = unique(read(top / "domains.tsv.gz"), CASE + ["block"])
    for k, dom in domains.items():
        for b, r in dom.items():
            chk = other.pop((*k, b))
            for x, y in (("units", "units"), ("locations", "owners")):
                check(sorted(r[x].split(",")) == sorted(chk[y].split(",")), (k, b, x))
    check(not other, "unused domains")
    expected = unique(read(own / "full.tsv.gz"), OUTCOME)
    main = unique(read(primary / "spectrum.tsv.gz"), OUTCOME)
    examples = unique(read(own / "examples.tsv.gz"), OUTCOME)
    check(
        main.keys() == examples.keys() == expected.keys(), "different outcome classes"
    )
    observations = labels(study, chen) if chen else None
    controls = defaultdict(dict)
    for file in (top / "unique.tsv.gz", study / "g29/trees/nodes.tsv.gz"):
        for r in read(file):
            view = r["view"]
            if file.parent == top or view in ("g28_working", "g28_strict"):
                controls[view][r["id"]] = r["parent"]
    layouts = {}
    trees = {}
    for r in read(own / "layouts.tsv.gz"):
        layouts[r["layout"]] = dict(x.split("=") for x in r["positions"].split(","))
    for r in read(primary / "witnesses.tsv.gz"):
        check(
            sha256(r["tree"].encode("ascii")).hexdigest() == r["sha256"], "Newick hash"
        )
        layouts[r["id"]] = dict(x.split("/") for x in r["owners"].split(","))
        trees[r["id"]] = parse(r["tree"])

    @lru_cache(None)
    def assemble(case, layout):
        dom = domains[case]
        parent = internal[case].copy()
        choices = layouts[layout]
        check(dom.keys() == choices.keys(), "unassigned block")
        for b, k in choices.items():
            check(k in dom[b]["locations"].split(","), ("bad block owner", b, k))
            for unit in dom[b]["units"].split(","):
                check(unit not in parent, "duplicate tip")
                parent[unit] = k
        if layout in trees:
            check(parent == trees[layout], ("wrong Newick", layout))
        return parent

    @lru_cache(None)
    def test(case, layout, treatment, cost):
        parent = assemble(case, layout) if case else controls[layout]
        return fixed(parent, observations[treatment], cost)

    for k, r in expected.items():
        check(r["placements"] == main[k]["placements"], ("weights", k))
        for layout in (main[k]["witness"], examples[k]["layout"]):
            assemble(k[:3], layout)
            if chen:
                check(
                    test(k[:3], layout, r["treatment"], r["cost"])[r["root"]] == k[-2:],
                    ("witness score", k, layout),
                )
    print(
        len(domains),
        "domains tables",
        len(expected),
        "outcomes",
        len(layouts),
        "layouts",
    )
    if chen:
        n = 0
        for r in read(primary / "controls.tsv.gz"):
            for label, name in (
                ("g29", "g28_" + r["layer"]),
                ("unique", r["panel"] + "." + r["layer"] + ".unique"),
            ):
                got = test(None, name, r["treatment"], r["cost"])[r["root"]]
                check(
                    got == (r[label + "_score"], r[label + "_optima"]),
                    ("control", label, r, got),
                )
            n += 1
        print(n, "fixed control pairs verified with labels")
    else:
        print(
            "Only structure, archived distributions and assignments. No trait re-scoring."
        )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--study", type=Path, default=HERE.parents[1])
    p.add_argument("--chen", type=Path)
    args = p.parse_args()
    run(args.study, args.chen)
