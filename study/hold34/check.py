"""Coverage from identifiers, without evaluating any new topology."""

import argparse
import csv
import gzip
import hashlib
import io
import json
import re
import subprocess
from collections import Counter
from pathlib import Path
from xml.etree import ElementTree as ET
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent
AM = "i10-n01423"
ON = "i10-n20653"


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def table(path):
    with (
        gzip.open(path, "rt", encoding="utf-8-sig")
        if path.suffix == ".gz"
        else path.open(encoding="utf-8-sig", newline="")
    ) as f:
        return list(csv.DictReader(f, delimiter="\t"))


def save(name, rows, build):
    data = "".join("\t".join(map(str, r)) + "\n" for r in rows).encode()
    path = HERE / name
    if name.endswith(".gz"):
        if build:
            with (
                path.open("wb") as f,
                gzip.GzipFile(filename="", fileobj=f, mode="wb", mtime=0) as z,
            ):
                z.write(data)
        else:
            require(gzip.decompress(path.read_bytes()) == data, name)
    elif build:
        path.write_bytes(data)
    else:
        require(path.read_bytes() == data, name)


def sheet(f):
    with ZipFile(f) as z:
        strings = [
            "".join(q.itertext()) for q in ET.fromstring(z.read("xl/sharedStrings.xml"))
        ]
        for tr in ET.fromstring(z.read("xl/worksheets/sheet1.xml")).findall(
            ".//{*}row"
        ):
            vals = {}
            for c in tr.findall("{*}c"):
                v = c.findtext("{*}v")
                if v is not None:
                    vals[c.get("r").rstrip("0123456789")] = (
                        strings[int(v)] if c.get("t") == "s" else v
                    )
            yield int(tr.get("r")), vals


def runs(x):
    return re.findall(r"(?<![a-zA-Z0-9])[ESD]RR\d+(?![a-zA-Z0-9])", x)


def leaves(raw):
    text = re.sub(r"\[[^]]*\]", "", raw.decode("utf-8"))
    labels = Counter(
        x.strip().strip("'") for x in re.findall(r"(?<=[(,])\s*([^():,;]+)", text)
    )
    require(
        sum(labels.values()) == text.count(",") + 1
        and len(labels) == sum(labels.values())
        and text.count(";") == 1,
        "unquoted tree tips",
    )
    return set(labels)


def file_hashes(folder):
    for r in table(HERE / "sources.tsv"):
        f = folder / r["file"]
        require(hashlib.sha256(f.read_bytes()).hexdigest() == r["sha256"], r["file"])


def snapshot(folder, biosample):
    meta = ET.parse(folder / (biosample + ".xml")).find(".//SAMPLE")
    rows = table(folder / (biosample + ".tsv"))
    require(
        len(rows) == 1
        and meta.get("accession") == biosample == rows[0]["sample_accession"]
        and rows[0]["sample_alias"] == meta.get("alias"),
        biosample,
    )
    return rows[0], {
        s.findtext("TAG"): s.findtext("VALUE") for s in meta.iter("SAMPLE_ATTRIBUTE")
    }


def amaryllis(folder, lookup, build):
    author = [
        (i, t["A"].strip(), t["F"].strip(), t["D"])
        for i, t in sheet(folder / "am.xlsx")
        if i >= 3
    ]
    ena = table(folder / "PRJNA635412.tsv")
    index = {r["sample_alias"]: r for r in ena}
    require(
        len(index) == len(ena) == len(author) == 100
        and set(index) == {t[1] for t in author},
        "sample aliases",
    )
    for k in ["sample_accession", "run_accession"]:
        require(len({q[k] for q in ena}) == 100, k)
    users = Counter(r[2] for r in author)
    agree = set()
    rows = [
        [
            "row",
            "alias",
            "S1_F",
            "ENA_sample",
            "run",
            "same",
            "S1_F_uses",
            "left",
            "eligible",
        ]
    ]
    for i, k, printed, voucher in author:
        metadata = index[k]
        sample = metadata["sample_accession"]
        run = metadata["run_accession"]
        same = sample == printed
        if same and users[printed] == 1:
            agree.add(run)
        if i in [12, 77, 81]:
            check, values = snapshot(folder, sample)
            require(
                check == metadata
                and re.findall(r"[0-9]+", voucher)
                == re.findall(r"[0-9]+", values["specimen_voucher"]),
                i,
            )
        if not same or run in lookup or users[printed] > 1:
            rows.append(
                [
                    i,
                    k,
                    printed,
                    sample,
                    run,
                    int(same),
                    users[printed],
                    lookup.get(run, ""),
                    int(run in agree and run in lookup),
                ]
            )
    require(
        {k: v for k, v in users.items() if v > 1} == {"SAMN15066117": 2},
        "duplicate in table",
    )
    require(len(agree) == 88, "two identifiers and uniqueness")
    save("amaryllis.tsv", rows, build)
    return {x["run_accession"] for x in ena}, agree


def panels(folder, lookup, build):
    possible, checked = amaryllis(folder, lookup, build)
    archive = {"am_project": possible, "am_checked": checked}
    for v in ("1.1", "2.1"):
        manifest = table(folder / f"k{v}-sequence_manifest.txt")
        used = Counter(t for row in manifest for t in runs(row["Sequence_ID"]))
        singles = {
            row["Sequence_ID"].strip()
            for row in manifest
            if row["Sequence_type"] == "Read" and row["Repository_name"] == "INSDC"
        }
        # Version 2.1 contains two repeated non-run tip labels.
        text = (folder / f"k{v}.tree").read_text()
        tips = re.findall(r"(?<=[(,])\s*([^():,;]+)", text)
        require(len(tips) == len(manifest) == text.count(",") + 1, v)
        labels = Counter(t.strip().rsplit("_", 1)[-1] for t in tips)
        archive["kew" + v] = {
            t for t in singles if t in lookup and used[t] == labels[t] == 1
        }
    o = Counter(
        t for i, row in sheet(folder / "orchid.xlsx") for t in runs(row.get("B", ""))
    )
    require(sum(o.values()) == 450 and len(o) == 448, "orchid table")
    archive["orchid_S1"] = {k for k, n in o.items() if n == 1}
    g = table(folder / "PRJNA756291.tsv")
    archive["grass_project"] = {r["run_accession"] for r in g}
    require(len(g) == len(archive["grass_project"]) == 293, "grass project")
    gp = table(folder / "gpwgIII_samples_metadata_taxonomy.tsv")
    ids = Counter(r["analysis_ID"] for r in gp)
    usages = Counter(k for r in gp for k in runs(r["repo_accession"]))
    direct = {
        r["analysis_ID"]: hits[0]
        for r in gp
        if (hits := runs(r["repo_accession"]))
        and len(hits) == 1
        and usages[hits[0]] == 1
        and ids[r["analysis_ID"]] == 1
        and r["analysis_ID"] not in ("NA", "")
    }
    with ZipFile(folder / "astralpro_trees.zip") as z:
        for fn in z.namelist():
            if not fn.endswith(".astralpro"):
                continue
            key = "grass_tree" + re.search("dataset([123])_", fn).group(1)
            tips = leaves(z.read(fn))
            require(tips <= ids.keys(), key)
            archive[key] = {direct[k] for k in tips if k in direct}
    require(len(archive) == 9, "source panels")
    return {k: {lookup[r] for r in v if r in lookup} for k, v in archive.items()}


def readset(s):
    return {int(t) for t in s.split(",") if t}


def serial(values):
    return ",".join(map(str, sorted(values)))


def vector(values):
    return hashlib.sha256(serial(values).encode()).hexdigest()


def inputs(root):
    folder = root / "study/g33"
    selected = [
        r["node"]
        for r in table(folder / "results/retained.tsv")
        if r["status"] == "crossing" and r["disputed"] == "0"
    ]
    require(len(set(selected)) == len(selected) == 18, "retained")
    pairs = table(root / "study/kew3_pair/pairs.tsv.gz")
    roster = {int(r["left"]): r for r in pairs}
    require(len(roster) == len({r["runs"] for r in pairs}) == 7239, "pairs")
    matrix = {r["test"]: r for r in table(folder / "inputs/matrix.tsv.gz")}
    cases = {}
    for c in table(folder / "inputs/cases.tsv.gz"):
        if c["node"] not in selected + [ON]:
            continue
        key = c["node"], c["b_sha256"]
        require(key not in cases, "duplicate cases")
        core = matrix[c["base"]]
        x, z, y = [readset(core[k]) for k in "xzy"]
        outer = set(roster) - (x | y | z)
        require(vector(x | y) == c["b_sha256"] and vector(x | z) == c["a_sha256"], key)
        area = [x, z, y]
        for field, n in [("base", "d"), ("a", "da"), ("b", "db"), ("common", "c")]:
            if not c[field]:
                d = set()
            else:
                t = matrix[c[field]]
                require([readset(t[k]) for k in "xzy"] == area[:3], key)
                used = readset(t["d"])
                d = used if t["mode"] == "include" else outer - used
            require(d <= outer and len(d) == int(c[n]), (key, n))
            area.append(d)
        require(outer == area[3] and area[6] == area[4] & area[5], key)
        cases[key] = area
    require(len(cases) == 114, "case size")
    return selected, roster, cases


def onagraceae(root, roster, cases, folder, build):
    labels = json.loads(
        gzip.decompress((root / "site/data/catalog.json.gz").read_bytes())
    )["rows"]
    key = next(k for k in cases if k[0] == ON)
    _x, z, y, _d, da, db, c = cases[key]
    require(
        z == {6798} and y == {6794} and da == db == c == {6791}, "three singleton roles"
    )
    out = [
        [
            "node",
            "B",
            "left",
            "side",
            "run",
            "biosample",
            "k3_row",
            "k4_row",
            "records",
            "unit",
        ]
    ]
    for idx, part, sample in [
        (6798, "Z", "SAMEA7755948"),
        (6794, "Y", "SAMEA7755419"),
        (6791, "DA_DB_C", "SAMEA7754380"),
    ]:
        r = roster[idx]
        run = r["runs"]
        matched = [s for s in labels if run in runs(s[10])]
        require(
            len(matched) == (1 if idx == 6798 else 2)
            and all(s[10] == run for s in matched),
            "catalog",
        )
        require(
            len({s[2] for s in matched}) == 1
            and r["record"] in {s[0] for s in matched},
            idx,
        )
        out.append(
            [
                *key,
                idx,
                part,
                run,
                sample,
                r["k3_row"],
                r["k4_row"],
                serial(s[0] for s in matched),
                matched[0][2],
            ]
        )
        if folder:
            meta, fields = snapshot(folder, sample)
            require(meta["run_accession"] == run, sample)
            for v in (3, 4):
                a = table(folder / f"k{v}.0-sequence_manifest.txt")
                b = table(folder / f"k{v}.0-specimen_manifest.txt")
                n = int(r[f"k{v}_row"]) - 1
                require(
                    a[n]["Sequence_ID"] == run
                    and a[n]["Species_name"] == b[n]["Species_name"]
                    and sum(t["Species_name"] == a[n]["Species_name"] for t in b) == 1,
                    "species crosscheck",
                )
                item = b[n]
                if idx == 6798:
                    require(
                        item["Specimen_ID"] == fields["bio_material"] == "K001275303"
                        and fields["collectorNo"] == "2519"
                        and fields["collection_date"] == "1936",
                        idx,
                    )
                if idx == 6794:
                    require(
                        "2006-1708" in item["Voucher_information"]
                        and "2006-1708" in fields["isolation_source"]
                        and item["Specimen_ID"] == "-",
                        idx,
                    )
                    if v == 4:
                        require("2006-1708*1" in item["Voucher_information"], idx)
                if idx == 6791:
                    require(
                        "2245" in item["Voucher_information"]
                        and fields["collectorNo"] == "2245"
                        and fields["collection_date"] == "2005",
                        idx,
                    )
                    require(
                        (item["Collection_ID"], item["Specimen_ID"])
                        == (("K", "-") if v == 3 else ("NH", "NH0132060-0")),
                        idx,
                    )
    if folder:
        for rid, code, number, year in [
            (5183509522, "K001275303", "2519", 1936),
            (2005449005, "NH0132060-0", "2245", 2005),
            (3708931081, "PRE0342157-0", "2245", 1937),
        ]:
            rec = json.loads((folder / f"g{rid}.json").read_bytes())
            require(
                (rec["catalogNumber"], rec["recordNumber"], rec["year"])
                == (code, number, year),
                rid,
            )
        for rid, tip, idx in [
            (4527473446, "s04313", 6791),
            (4527471163, "s09165", 6794),
        ]:
            rec = {
                k.split("/")[-1]: v
                for k, v in json.loads((folder / f"v{rid}.json").read_bytes()).items()
            }
            require(
                rec["occurrenceID"] == tip
                and rec["associatedSequences"].endswith("/" + roster[idx]["runs"]),
                rid,
            )
    save("onagraceae.tsv", out, build)


def coverage(selected, cases, groups, build):
    detail = [
        [
            "source",
            "node",
            "B",
            "x",
            "z",
            "y",
            "d",
            "da",
            "db",
            "c",
            "possible_D",
            "possible_DA",
            "possible_DB",
            "possible_C",
        ]
    ]
    totals = [["source", "sample_keys", "node", "cases", "D", "DA", "DB", "C"]]
    for source, visible in sorted(groups.items()):
        for name in selected:
            item = [x for x in cases if x[0] == name]
            count = [0] * 4
            for k in item:
                n = [len(v & visible) for v in cases[k]]
                products = [n[0] * n[1] * n[2] * d for d in n[3:]]
                detail.append([source, *k, *n, *products])
                for i, w in enumerate(products):
                    count[i] += int(w > 0)
            totals.append([source, len(visible), name, len(item), *count])
    save("scope.tsv.gz", detail, build)
    save("coverage.tsv", totals, build)


def zuntini(book):
    require(
        hashlib.sha256(book.read_bytes()).hexdigest()
        == "42786688fa88032e7f30a2e57bf100d83752509b82b0144ba58af044695f3adf",
        "Zenodo v1",
    )
    with ZipFile(book) as a:
        target = io.BytesIO(a.read("Figures_tables_files/Supplementary_Tables.xlsx"))
    hits = {
        i: d
        for i, d in sheet(target)
        if d.get("U") in ["ERR5034437", "ERR5033400", "ERR5034965"]
    }
    require(hits.keys() == {6066, 6069}, "Z24 identifiers")
    for i, tip, run, column, ref in [
        (6066, "s09165", "ERR5034437", "R", "2006-1708"),
        (6069, "s04313", "ERR5033400", "P", "2245"),
    ]:
        r = hits[i]
        require((r["A"], r["Q"], r["U"]) == (tip, "K", run) and ref in r[column], tip)
    print("Z24 metadata OK")


def rar_tips(path, command):
    # List file names and emit each tree to a pipe only. Never write individual files.
    require(
        hashlib.sha256(path.read_bytes()).hexdigest()
        == next(
            t["sha256"] for t in table(HERE / "sources.tsv") if t["file"] == path.name
        ),
        "archive version",
    )
    members = subprocess.check_output([command, "-tf", str(path)]).decode().splitlines()
    require(
        len(members) == 10
        and all(
            m.endswith(".tre") and "/" not in m and not m.startswith("-")
            for m in members
        ),
        "tree list",
    )
    sets = [
        leaves(subprocess.check_output([command, "-xOf", str(path), m]))
        for m in members
    ]
    require(
        all(
            len(t) == 1938 and t == sets[0] and not any(runs(k) for k in t)
            for t in sets
        ),
        "grafted orchid labels",
    )
    print("Orchid unordered tip sets OK")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path("."))
    parser.add_argument("--archive", type=Path)
    parser.add_argument("--z24", type=Path)
    parser.add_argument("--tar", help="Optional bsdtar with RAR support")
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    selected, roster, cases = inputs(args.root)
    if args.z24:
        zuntini(args.z24)
    if args.tar:
        require(args.archive, "supply --archive with --tar")
        rar_tips(args.archive / "orchid_tree.rar", args.tar)
    require(args.archive or not args.write, "archived metadata required to write")
    if args.archive:
        file_hashes(args.archive)
        groups = panels(
            args.archive, {v["runs"]: n for n, v in roster.items()}, args.write
        )
        save(
            "matches.tsv.gz",
            [["source", "left"]] + [[k, serial(v)] for k, v in sorted(groups.items())],
            args.write,
        )
    else:
        groups = {
            r["source"]: readset(r["left"]) for r in table(HERE / "matches.tsv.gz")
        }
    require(
        all(g <= roster.keys() for g in groups.values()) and len(groups) == 9,
        "match panels",
    )
    require(
        groups["am_project"] - groups["am_checked"] == {723}
        and 727 in groups["am_checked"],
        "M740 and M769",
    )
    checked = table(HERE / "amaryllis.tsv")
    require(
        {int(x["left"]) for x in checked if x["eligible"] == "1"}
        == groups["am_checked"],
        "double-checks",
    )
    onagraceae(args.root, roster, cases, args.archive, args.write)
    coverage(selected, cases, groups, args.write)
    print(
        "18 retained candidates, 113 contrasts, 9 source rosters and Onagraceae checked"
    )


if __name__ == "__main__":
    main()
