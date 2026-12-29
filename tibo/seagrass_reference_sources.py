"""G58. Bound the search for second references in the two archived Kew registers."""

import argparse
import csv
from pathlib import Path

from .benchmark import deliver
from .kew3 import META
from .seagrass_reference import RESULTS
from .seagrass_reference_input import HOME
from .systematics import check_file, ensure, rows

SOURCE = HOME / "sources"


def extract(records):
    links = {(r["release"], int(r["row"])): r for r in rows(META / "audit.tsv.gz")}
    materials = list(rows(RESULTS / "materials.tsv.gz"))
    names = {r["label"].split()[0] for r in materials}
    selected = []
    sources = [r for r in rows(META / "sources.tsv") if r["type"] == "manifest"]
    for item in sources:
        v = item["release"]
        path = records / ("k" + v + ".0-sequence_manifest.txt")
        ensure(check_file(path) == item["sha256"], "unrecognised Kew record file")
        with path.open(encoding="utf-8-sig", newline="") as f:
            data = list(csv.DictReader(f, delimiter="\t", quoting=csv.QUOTE_NONE))
        ensure(len(data) == sum(i == v for i, j in links), "Kew size")
        for i, r in enumerate(data, 1):
            name = r["Species_name"].strip()
            sid = r["Sequence_ID"].strip()
            if name.split()[0] not in names:
                continue
            old = links[v, i]
            ensure(sid == old["identifier"] and old["terminal"] == "unique", "Kew target name")
            records_ = sorted(x["record"] for x in materials if x["k" + v + "_row"] == str(i))
            selected.append(
                {
                    "release": v,
                    "row": i,
                    "source": sid,
                    "type": r["Sequence_type"],
                    "name": name,
                    "records": ",".join(records_),
                    "other_M": int(sid == "ERR4180185"),
                }
            )
    for v in ("3", "4"):
        selected_v = [r for r in selected if r["release"] == v]
        expected = {int(r["k" + v + "_row"]) for r in materials if r["k" + v + "_row"]}
        ensure(
            expected == {r["row"] for r in selected_v if r["records"]}, "old counterparts omitted"
        )
        for name, given in (
            ("Maundia", {"SRR18139173", "ERR4180185"} if v == "3" else {"SRR18139173"}),
            ("Phyllospadix", {"SRR18139167"} if v == "3" else {"SRR18139167", "GCA_050753805.1"}),
        ):
            ensure(
                {r["source"] for r in selected_v if r["name"].split()[0] == name} == given,
                "different same-genus record",
            )
    return {"names": selected, "registers": sources}


def run(records, out=None):
    return deliver(out or SOURCE, extract(records), out is None)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--records", type=Path, required=True)
    p.add_argument("--out", type=Path)
    print(run(**vars(p.parse_args())))
