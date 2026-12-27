"""Optional comparison to a local frozen G22 archive. Never needed to obtain the public results."""

import argparse
import json
import struct
import sys
from contextlib import ExitStack
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

from replay import FILES, PAIR, POLICIES, Context, N, binary, check, digest, table


def compare(raw, legacy, results=None):
    ctx = Context()
    metadata = json.loads((raw / "counts.json").read_bytes())
    scores = {}
    if results:
        for row in table(results / "observations.tsv.gz"):
            if row["old_state"] == "absent":
                continue
            scores[row["policy"], row["panel"], row["node"]] = (
                int(row["old_usable"]),
                row["old_vote"],
            )
    total = 0
    for p, cols in [(POLICIES[0], (col,)) for col in FILES] + [
        (p, PAIR) for p in POLICIES
    ]:
        pair = cols == PAIR
        if pair:
            folder = legacy / ("matched" if p == "same_unit" else "runs/matched")
            profile = p + "_paired"
            names = ["cells", "summary"]
        else:
            folder = legacy / "peers" / cols[0]
            profile = cols[0]
            names = ["quartets", "evidence"]
        for info, (locus, _, reference, external) in zip(
            table(folder / "manifest.tsv"), metadata["trace"][profile], strict=True
        ):
            check(
                info["locus"] == locus
                and int(info["shared" if pair else "reference"]) == reference,
                "archive coverage",
            )
            if not pair:
                check(int(info["external"]) == external, "archive external")
        old = ctx.edges(p, "expanded")
        transcripts, old_scores = (table(folder / (name + ".tsv.gz")) for name in names)
        with ExitStack() as stack:
            streams = []
            for col in cols:
                path = raw / binary(p, "expanded", col)
                check(digest(path) == metadata["cells"][path.name], "raw digest")
                streams.append(stack.enter_context(path.open("rb")))
            for k, r, s in zip(old, transcripts, old_scores, strict=True):
                check(
                    r["node"] == s["node"] == k
                    and s["parent"] == old[k].up
                    and int(s["direct"]) == (old[k].state == "direct"),
                    ("archive projection", k),
                )
                cells = [struct.iter_unpack("<4H4Q", f.read(N * 40)) for f in streams]
                if pair:

                    def merge(x, y):
                        check(x[:4] == y[:4] and x[7] == 0, "paired dimensions")
                        return x[:7] + y[4:]

                    lines = (merge(x, y) for x, y in zip(*cells, strict=True))
                else:
                    lines = cells[0]
                fmt = ",".join(["%d"] * (11 if pair else 8))
                check(
                    ";".join(fmt % row for row in lines) == r["ordered_counts"],
                    ("archive integer observations", p, cols, k),
                )
                if results:
                    for col in cols:
                        key = col.removeprefix("paired_") if pair else "robust"
                        check(
                            scores.pop((p, col, k)) == (int(s["decisive"]), s[key]),
                            ("raw vote", p, col, k),
                        )
                total += N * len(cols)
        print(p, *cols, len(old), len(old) * N * len(cols), flush=True)
    check(not scores, "extra old decisions")
    print("Verified old cells", total)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("scratch", type=Path)
    parser.add_argument("legacy", type=Path)
    parser.add_argument("--results", type=Path)
    args = parser.parse_args()
    compare(args.scratch, args.legacy, args.results)
