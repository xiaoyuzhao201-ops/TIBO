"""G106. Direct deletions, record restrictions, and archive inventory."""

from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path

from study.g40.constraints.audit import Universe, baseline
from study.g40.constraints.history import read

ROOT = Path(__file__).resolve().parents[2]
HERE = ROOT / "g106"
ORDER = ["tbm008561", "tbm006320", "tbm006383", "tbm006456"]


def main():
    assert __debug__
    materials = list(read(HERE / "evidence/materials.tsv"))
    assert (
        len({r["biosample"] for r in materials}) == 4
        and len({r["project"] for r in materials}) == 3
    )
    old = {r["record"]: r for r in read(ROOT / "g67/counts/materials.tsv")}
    for r in materials:
        assert all(
            r[k] == old[r["record"]][k]
            for k in (r.keys() & old[r["record"]].keys()) - {"sample"}
        )
    assert {
        r[k] for r in materials for k in ("accession", "study", "sample", "experiment")
    } == {r["accession"] for r in read(HERE / "evidence/sources.tsv")}
    groups = defaultdict(list)
    for r in read(HERE / "counts/observed.tsv.gz"):
        for cell in r["counts"].split(","):
            raw, n = cell.split("=")
            groups[r["panel"], r["node"]].append((int(r["position"]), raw, int(n)))
    for r in read(HERE / "results/changes.tsv"):
        j = ORDER.index(r["peer"]) * 3
        pairs = Counter()
        for _, s, n in groups[r["panel"], r["node"]]:
            if r["window"] == "four" and "-" in s:
                continue
            p = s[:3] + s[j : j + 3]
            if "-" not in p:
                pairs[p] += n
        assert pairs == {x[:6]: int(x[7:]) for x in r["cells"].split(",")}
        assert all(p[:3] == p[3:] for p in pairs) and not int(r["changed"])
    for r in read(HERE / "results/profiles.tsv.gz"):
        j = ORDER.index(r["record"]) * 3
        data = defaultdict(Counter)
        for i, s, n in groups[r["panel"], r["node"]]:
            if r["window"] == "four" and "-" in s:
                continue
            if r["window"] == "pair" and (
                s[0] == "-" or s[3 * ORDER.index(r["peer"])] == "-"
            ):
                continue
            if s[j] != "-":
                data[i][s[j : j + 3]] += n
        assert len(data) == int(r["n"]) and sum(
            v.total() for v in data.values()
        ) == int(r["observations"])
        for index, col in enumerate(("I", "left", "right", "joint")):
            passed = ""
            for vote in ("BCC", "CCC") if index == 3 else "ABC":
                values = {
                    i: Fraction(
                        sum(
                            c
                            for a, c in group.items()
                            if (a if index == 3 else a[index]) == vote
                        ),
                        group.total(),
                    )
                    for i, group in data.items()
                }
                result = Fraction(1)
                for parity in (None, 0, 1):
                    seq = [
                        v
                        for i, v in values.items()
                        if parity is None or i % 2 == parity
                    ]
                    total = sum(seq)
                    result = min(result, min((total - v) / (len(seq) - 1) for v in seq))
                assert result == Fraction(r[col + "_" + vote])
                if result > Fraction(1, 2):
                    passed = vote
            assert r[col] == passed
    frame = baseline(Universe(ROOT), "working")[0].frame
    src = list(read(ROOT / "g88/results/sources.tsv.gz"))
    fixed = {tuple(r["term"].split("/")) for r in src if r["conflict"] == "0"}
    for r in read(HERE / "results/conditions.tsv"):
        active = {
            tuple(v["term"].split("/"))
            for v in src
            if v["conflict"] == "1"
            and set(v["records"].split(",")) & set(r["kept"].split(","))
        }
        assert {"/".join(t) for t in active} == set(r["active"].split(","))
        state = frame.solve(fixed | active)
        assert int(r["feasible"]) == (not state.conflicts)
        if not state.conflicts:
            assert r["compatible"] == "OO" and all(
                "bec33aea327491eb49449" not in state.upper[n]
                for n in ("i10-n08258", "i10-n08415")
            )
    print("Verified materials, all swaps, deletion bounds, and G40 conditions.")


if __name__ == "__main__":
    main()
