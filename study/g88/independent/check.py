"""Independent G88 check using reverse propagation and Bron–Kerbosch on pooled demands."""

from collections import Counter, defaultdict
from pathlib import Path

from study.g40.constraints.audit import Universe, baseline, requests
from study.g40.constraints.history import read
from study.g41.constraints.audit import PANELS
from study.g56.independent.check import maximal

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "g88/results"


def csv(name):
    return read(BASE / (name + ".tsv.gz"))


def main():
    assert __debug__
    u = Universe(ROOT)
    whole, _ = baseline(u, "working")
    frame = whole.frame
    terms = set()
    prior = set()
    for panel in PANELS:
        file = ROOT / (
            "g40/scores/blocks.tsv.gz"
            if panel == "g40"
            else "g41/scores/" + panel + ".blocks.tsv.gz"
        )
        panel_terms = requests(file, "working", frame, {})["split"]
        terms.update(panel_terms)
        prior.update(panel_terms - set().union(*frame.solve(panel_terms).conflicts))
    graph = set(frame.solve(terms).conflicts)
    vertices = set().union(*graph)
    rejected = {frozenset(vertices - h) for h in maximal(vertices, graph)}
    original = frame.solve(prior)
    sources = defaultdict(set)
    block = {m: b for b, units in u.blocks.items() for m in units}
    for path in ("g40", "g41"):
        for r in read(ROOT / path / "scores/profiles.tsv.gz"):
            if r["half1"] == r["half0"] == r["vote"] and r["vote"] in ("B", "C"):
                literal = (
                    r["node"],
                    block[u.unit[r["record"]]],
                    "out" if r["question"] == "O" else "in",
                )
                if literal in terms:
                    sources[literal].add(r["record"])
    assert sources.keys() == terms
    expected = {tuple(r["term"].split("/")): r for r in csv("sources")}
    assert expected.keys() == terms
    units = {}
    for t, records in sources.items():
        ref = expected[t]
        units[t] = {u.unit[x] for x in records}
        assert (
            set(ref["records"].split(",")) == records
            and set(ref["units"].split(",")) == units[t]
        )
        assert int(ref["conflict"]) == (t in vertices) and int(ref["prior"]) == (
            t in prior
        )
    print(len(terms), "demands", len(rejected), "maximal selections", flush=True)
    lookup = {(r["node"], r["block"]): r for r in csv("variables")}
    assert lookup.keys() == set(frame.variables())
    for (n, b), info in lookup.items():
        assert info["prior"] == (
            "I"
            if b in original.lower[n]
            else "O"
            if b not in original.upper[n]
            else "?"
        )
    diffs = {(r["kind"], r["plan"], r["node"]): r for r in csv("changes")}
    proposals = list(csv("options"))
    for mode, scope in (
        ("demand", {t: {"/".join(t)} for t in terms}),
        ("record", sources),
        ("unit", units),
    ):
        offered = [r for r in proposals if r["kind"] == mode]
        implied = {frozenset().union(*(scope[t] for t in old)) for old in rejected}
        family = {x for x in implied if not any(y < x for y in implied)}
        assert {frozenset(r["released"].split(",")) for r in offered} == family and len(
            family
        ) == len(offered)
        low = min(map(len, family))
        yes, no, by, bn = Counter(), Counter(), Counter(), Counter()
        for j, r in enumerate(offered):
            if j % 20 == 0:
                print(mode, j, flush=True)
            taken = set(r["released"].split(","))
            cut = {t for t, m in scope.items() if m <= taken}
            assert {"/".join(t) for t in cut} == set(r["dropped"].split(","))
            assert len(cut - vertices) == int(r["off_graph"])
            state = frame.solve(terms - cut)
            assert not state.conflicts and len(state.active) == int(r["retained"])
            assert sum(state.lower[n] == state.upper[n] for n in frame.targets) == int(
                r["unique"]
            )
            least = len(taken) == low
            assert least == bool(int(r["least"]))
            count_yes = count_no = 0
            for n, choices in frame.choices.items():
                a = choices & state.lower[n]
                z = choices - state.upper[n]
                count_yes += len(a)
                count_no += len(z)
                yes.update((n, b) for b in a)
                no.update((n, b) for b in z)
                if not least:
                    continue
                by.update((n, b) for b in a)
                bn.update((n, b) for b in z)
                if (
                    state.lower[n] == original.lower[n]
                    and state.upper[n] == original.upper[n]
                ):
                    continue
                row = diffs.pop((mode, r["plan"], n))
                for f, x, y in (
                    ("required", state.lower[n], original.lower[n]),
                    ("possible", state.upper[n], original.upper[n]),
                ):
                    for key, items in (("new_", x - y), ("lost_", y - x)):
                        assert set(
                            filter(None, row[key + f].split(","))
                        ) == set().union(*(u.blocks[b] for b in items))
            assert (count_yes, count_no) == (int(r["forced_in"]), int(r["forced_out"]))
        for t, row in lookup.items():
            assert [
                int(row[mode + "_" + field])
                for field in ("yes", "no", "min_yes", "min_no")
            ] == [yes[t], no[t], by[t], bn[t]]
    assert not diffs
    print(len(proposals), "plans checked")


if __name__ == "__main__":
    main()
