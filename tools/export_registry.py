"""Extract original record sets from both frozen registrations and their historical trees.

Requires the research collection. See tibo.registry for the public reader.
Only sample identifiers, set memberships and input digests are exported.
"""

import argparse
import gzip
import sys
from collections import defaultdict
from hashlib import sha256
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from tibo.benchmark import deliver
from tibo.systematics import ensure, rows, tsv
from tibo.systematics.compare import signature
from tibo.systematics.stability import MODELS, REGISTERS, path_for
from tibo.systematics.tree import Index


def collect():
    files = []

    def read(path):
        blob = path.read_bytes()
        data = gzip.decompress(blob) if path.suffix == ".gz" else blob
        files.append(
            {
                "path": path.relative_to(ROOT).as_posix(),
                "bytes": len(data),
                "sha256": sha256(data).hexdigest(),
            }
        )
        return rows(path)

    records = {}
    members = {}
    found = defaultdict(list)
    for policy in REGISTERS:
        real = defaultdict(list)
        for r in read(path_for(policy, "extent").with_name("roster.tsv.gz")):
            rid = r["record"]
            rec = records.setdefault(
                rid,
                {"record": rid, "sample": r["sample"], "study": r["genealogy"].removeprefix("gen.")},
            )
            ensure(
                r["sample"] == rec["sample"]
                and r["genealogy"] == "gen." + rec["study"]
                and policy not in rec,
                "registration",
            )
            real[r["unit"]].append(rid)
            rec[policy] = r["unit"]
        ensure(sum(map(len, real.values())) == len(records) == 30770, "incomplete roster")
        ensure(all("tbu" + signature(v) == k for k, v in real.items()), "unit ID")
        for m in (*MODELS, *(("stable", "tested") if policy == "expanded" else ())):
            path = (
                ROOT / "build/atlas" / m / "nodes.tsv"
                if m in ("stable", "tested")
                else path_for(policy, m)
            )
            tree = Index(read(path))
            ensure(tree.leaf.keys() == real.keys(), "inconsistent terminal partition")
            for key in tree.pre:
                if not tree.children[key]:
                    continue
                ids = tuple(sorted(h for u in tree.descendants(key) for h in real[u]))
                ensure(
                    "tbg" + signature(ids) == key and members.setdefault(key, ids) == ids,
                    "branch membership",
                )
                if key != tree.root:
                    found[key].append(f"{policy}_{m}")
            print(policy, m, len(tree.pre) - 1 - len(tree.leaf), flush=True)

    ensure(len(found) == 8843 and len(members) == 8844, "unexpected collection")
    return {
        "records": [records[key] for key in sorted(records)],
        "clades": [
            {
                "id": k,
                "views": ",".join(found[k]),
                "records": ",".join(str(int(x[3:])) for x in members[k]),
            }
            for k in sorted(found)
        ],
        "sources.tsv": tsv(files),
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", type=Path, metavar="NEW_DIRECTORY")
    args = p.parse_args()
    deliver(args.write or ROOT / "study/registry/inputs", collect(), args.write is None)
