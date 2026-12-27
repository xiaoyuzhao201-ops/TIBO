"""G28 member conflicts and sample metadata. Python 3.10+, standard library only."""

import argparse
import csv
import gzip
import hashlib
import io
import json
import re
import shutil
import subprocess
import urllib.request
import xml.etree.ElementTree as ET
from collections import defaultdict
from pathlib import Path
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent
csv.field_size_limit(1 << 22)


def require(ok, key):
    if not ok:
        raise ValueError(key)


def rows(path):
    with (gzip.open if path.suffix == ".gz" else open)(
        path, "rt", encoding="utf-8"
    ) as handle:
        yield from csv.DictReader(handle, delimiter="\t")


def join(items):
    return ",".join(sorted(items))


def group(v):
    return set(filter(None, v.split(",")))


def compare(path, header, output, write):
    s = io.StringIO()
    t = csv.writer(s, delimiter="\t", lineterminator="\n")
    t.writerow(header.split())
    t.writerows(output)
    if write:
        path.write_bytes(s.getvalue().encode())
    else:
        require(path.read_bytes() == s.getvalue().encode(), path.name)
    print(path.name, len(output))


def authors(paths, sources):
    def locate(name, digest):
        for root in paths:
            f = root / name
            if f.is_file() and hashlib.sha256(f.read_bytes()).hexdigest() == digest:
                return f
        raise ValueError("missing or mismatched " + name)

    k = list(
        rows(
            locate(
                "sequence_manifest.txt",
                "972b0fa4c4bd1ee3206167565ec697a3e765971a53014bd4208e2b249eaa7eb5",
            )
        )
    )
    spec = list(
        rows(
            locate(
                "specimen_manifest.txt",
                "9836d93eb194cbbfefc413d70e524b666b647cfcf08a65a93a94287184feb4e9",
            )
        )
    )
    archive = locate(
        "Figures_tables_files.zip",
        "42786688fa88032e7f30a2e57bf100d83752509b82b0144ba58af044695f3adf",
    )
    z = {}
    with (
        ZipFile(archive) as arc,
        ZipFile(
            io.BytesIO(arc.read("Figures_tables_files/Supplementary_Tables.xlsx"))
        ) as book,
    ):
        strings = [
            "".join(e.itertext())
            for e in ET.fromstring(book.read("xl/sharedStrings.xml"))
        ]
        for _, row in ET.iterparse(book.open("xl/worksheets/sheet1.xml")):
            if not row.tag.endswith("}row"):
                continue
            fields = {}
            for cell in row.findall("{*}c"):
                key = cell.get("r").rstrip("0123456789")
                val = cell.findtext("{*}v")
                if val and key in ("A", "J", "P", "Q", "U"):
                    fields[key] = (
                        strings[int(val)] if cell.get("t") == "s" else val
                    ).strip()
            z[row.get("r")] = fields
            row.clear()
    for r in sources:
        n = r["k_sample"]
        i = int(r["k_row"]) - 2
        require(
            (k[i]["Species_name"], k[i]["Sequence_ID"]) == (r["label"], r["k_runs"]), n
        )
        v = spec[i]
        require(
            [j for j, w in enumerate(spec) if w["Species_name"] == r["label"]] == [i],
            n + " specimen row",
        )
        require(
            v["Collection_ID"] == r["herb"]
            and v["Specimen_ID"].strip("-") == r["catalog"]
            and v["Voucher_information"].strip().endswith(r["k_voucher"]),
            n + " specimen",
        )
        s = z[r["z_row"]]
        h = r["herb"] + (" (" + r["catalog"] + ")" if r["catalog"] else "")
        require(
            (s["A"], s["J"], s["U"], s["Q"])
            == (r["z_sample"], r["label"], r["z_run"], h),
            n + " Z24",
        )
        v = s.get("P", "").strip("-")
        require(
            v.endswith(r["z_voucher"]) if r["z_voucher"] else not v, n + " Z24 voucher"
        )
        for run in set(r["k_runs"].split("_")) | {r["z_run"]}:
            pat = re.compile(r"(?<![A-Za-z0-9])" + run + r"(?![A-Za-z0-9])")
            require(
                sum(bool(pat.search(t["Sequence_ID"])) for t in k)
                == int(run in r["k_runs"].split("_"))
                and sum(bool(pat.search(t.get("U", ""))) for t in z.values())
                == int(run == r["z_run"]),
                run + " incidence",
            )
    print("original author tables OK")


def archives(sources, cache):
    def get(key, url):
        if cache:
            return (cache / key).read_bytes()
        if shutil.which("curl"):
            return subprocess.check_output(
                ["curl", "-fsSL", "--max-time", "45", "--retry", "1", url]
            )
        with urllib.request.urlopen(url, timeout=45) as response:
            return response.read()

    def xml(k):
        return ET.fromstring(
            get(k + ".xml", "https://www.ebi.ac.uk/ena/browser/api/xml/" + k)
        )

    datasets = {
        "citation": ("4195e042-b632-47ba-9545-32a5e3033ff7", "10.15468/4njn8b"),
        "specimen": ("cd6e21c8-9e8a-493a-8a76-fbf7862069e5", "10.15468/ly60bx"),
    }
    for d, doi in datasets.values():
        m = json.loads(get(d + ".ds", "https://api.gbif.org/v1/dataset/" + d))
        require(m["doi"] == doi and m["license"].endswith("/by/4.0/legalcode"), d)
    project = "PRJEB110779"
    require("4.0" in xml(project).findtext("PROJECT/TITLE"), project)
    for r in sources:
        ac = r["biosample"]
        report = get(
            ac + ".tsv",
            "https://www.ebi.ac.uk/ena/portal/api/filereport?accession="
            + ac
            + "&result=read_run&fields=run_accession,sample_accession,secondary_sample_accession,study_accession,scientific_name,experiment_accession&format=tsv",
        )
        runs = list(csv.DictReader(io.StringIO(report.decode()), delimiter="\t"))
        require(
            len(runs) == 2 and len({f["experiment_accession"] for f in runs}) == 2,
            ac + " records",
        )
        require(
            {f["run_accession"]: f["study_accession"] for f in runs}
            == {r["z_run"]: r["z_project"], r["k_runs"].split("_")[0]: project},
            ac + " projects",
        )
        for f in runs:
            require(
                (
                    f["sample_accession"],
                    f["secondary_sample_accession"],
                    f["scientific_name"],
                )
                == (ac, r["ena_sample"], r["ena_label"]),
                ac + " labels",
            )
        s = xml(ac).find("SAMPLE")
        a = {e.findtext("TAG"): e.findtext("VALUE") for e in s.iter("SAMPLE_ATTRIBUTE")}
        require(
            s.get("accession") == ac
            and s.findtext("SAMPLE_NAME/SCIENTIFIC_NAME") == r["ena_label"],
            ac + " XML",
        )
        require(
            [a.get(k, "") for k in ["bio_material", "collectorNo", "collection_date"]]
            == [r["catalog"], r["z_voucher"], r["ena_year"]],
            ac + " voucher",
        )
        for role, (dataset, _) in datasets.items():
            key = r[role]
            if not key:
                continue
            obj = json.loads(
                get(
                    key + ".verb",
                    "https://api.gbif.org/v1/occurrence/" + key + "/verbatim",
                )
            )
            v = {k.split("/")[-1]: val for k, val in obj.items()}
            require(obj["datasetKey"] == dataset and str(obj["key"]) == key, key)
            target = (
                ["MaterialCitation", r["label"], r["z_voucher"], r["z_sample"]]
                if role == "citation"
                else [
                    "PreservedSpecimen",
                    r["specimen_label"],
                    r["specimen_number"],
                    "http://specimens.kew.org/herbarium/" + r["catalog"],
                ]
            )
            require(
                [
                    v.get(k, "")
                    for k in [
                        "institutionCode",
                        "catalogNumber",
                        "basisOfRecord",
                        "scientificName",
                        "recordNumber",
                        "occurrenceID",
                    ]
                ]
                == [r["herb"], r["catalog"]] + target,
                key + " verbatim",
            )
    searches = [
        ("LCD1", "recordNumber=K%3ALCD-2003-1103%2A1", []),
        ("LCD3", "catalogNumber=K%3ALCD-2003-1103%2A1", []),
        ("Ixiochlamys4", "recordNumber=AU-VII-2015", [4527472807]),
    ]
    for filename, params, want in searches:
        data = json.loads(
            get(
                filename + ".json",
                "https://api.gbif.org/v1/occurrence/search?limit=200&" + params,
            )
        )
        require(
            data["endOfRecords"]
            and data["count"] == len(want)
            and [r["key"] for r in data["results"]] == want,
            params,
        )
    print("ENA / GBIF metadata OK")


def history(args, sources):
    def read(path):
        return rows(args.root / "study" / (path + ".tsv.gz"))

    def independent(file):
        return rows(args.root / "study/g28/independent" / file)

    focus = {r["node"]: r for r in sources if r["role"] == "link"}
    require(len(focus) == 4 and len(sources) == 5, "scope")
    records = {r["record"]: r for r in read("registry/inputs/records")}
    incidence = {r["record"]: r for r in read("voucher2/incidence")}
    require(
        len(records) == 30770 and records.keys() == incidence.keys(), "record universe"
    )

    def tips(study):
        return {k: incidence[k]["tip"] for k in records if records[k]["study"] == study}

    K, Z = tips("kew4"), tips("nuclear")
    reverse = {records[k]["sample"]: k for k in Z}
    units = defaultdict(set)
    for k, r in records.items():
        for col in ("expanded", "previous"):
            units[r[col]].add(k)
    full = {}
    for p in ("g23", "g25"):
        policies = defaultdict(dict)
        for r in read(f"g27/{p}/inputs/matching"):
            if r["peer"] == "nuclear":
                tab = policies[r["policy"]]
                require(
                    r["left"] not in tab and Z[reverse[r["peer_sample"]]] == r["right"],
                    "match",
                )
                tab[r["left"]] = r["right"]
        require(
            len(policies["same_unit"])
            == len(set(policies["same_unit"].values()))
            == 8124,
            "pairs",
        )
        require(not full or full == policies["same_unit"], "same scope")
        full = policies["same_unit"]
        for s in sources:
            k, z = s["k_record"], s["z_record"]
            for rec, prefix in [(k, "k"), (z, "z")]:
                rr = incidence[rec]
                require(
                    rr["tip"] == s[prefix + "_tip"]
                    and rr["sample"] == records[rec]["sample"] == s[prefix + "_sample"],
                    rec,
                )
                require(
                    units[records[rec]["expanded"]] == {k, z}
                    and units[records[rec]["previous"]] == {rec},
                    rec + " units",
                )
            a, b = incidence[k], incidence[z]
            require(
                a["expanded"] == b["expanded"] and len(group(a["expanded"])) == 1,
                k + " registration",
            )
            run = s["k_runs"].split("_")
            require(
                all(re.fullmatch("ERR[0-9]+", r) for r in run + [s["z_run"]]),
                k + " ERR",
            )
            require(
                len(group(a["literal"])) == len(run)
                and len(group(b["literal"])) == 1
                and (group(b["literal"]) <= group(a["literal"])) == (s["z_run"] in run),
                k + " literal",
            )
            require(
                full[K[k]] == Z[z] and K[k] not in policies["literal_runs"],
                k + " matching",
            )
            if s["node"] == "i10-n40515":
                old = next(
                    r
                    for r in rows(args.root / "study/material/trace.tsv")
                    if r["left"] == K[k]
                )
                require(
                    (
                        old["k_accession"],
                        old["z_accession"],
                        old["z"],
                        old["k_name"],
                        old["z_name"],
                    )
                    == (s["k_runs"], s["z_run"], s["z_sample"], s["label"], s["label"]),
                    k + " trace",
                )
    decisions = {
        r["node"]: r for r in read("g27/g25/results/decisions") if r["node"] in focus
    }
    tests = {
        r["test"]: r
        for r in read("g27/g23/results/comparisons")
        if r["node"] in focus and r["primary"] == "1" and r["profile"] == "main"
    }
    targets = {r["branch"] for r in tests.values()}
    with gzip.open(args.root / "site/data/nuclear.json.gz", "rt") as f:
        tree = json.load(f)["rows"]
    leaves = defaultdict(set)
    opponents = {}
    for i, r in reversed(list(enumerate(tree))):
        if r[2]:
            leaves[i].add(reverse[r[2]])
        if r[1] in targets:
            opponents[r[1]] = leaves[i]
        if r[0] >= 0:
            leaves[r[0]].update(leaves[i])
    require(set(opponents) == targets and leaves[0] == Z.keys(), "Z24 clades")
    XZY = {
        r["test"]: [group(r[q]) for q in "xzy"]
        for r in read("g27/g23/inputs/matrix")
        if r["test"] in tests and not r["exclude"]
    }
    ctx = {r["test"]: r for r in read("g27/g25/inputs/contexts") if r["node"] in focus}
    results = {
        r["test"]: r for r in read("g27/g25/results/contexts") if r["node"] in focus
    }
    require(tests.keys() == XZY.keys() == ctx.keys() == results.keys(), "all contests")
    roles = ["base", "a", "b", "common", "fresh_a", "fresh_b"]
    needed = {r[q] for r in ctx.values() for q in roles}
    local = {r["test"]: r for r in read("g27/g25/inputs/matrix") if r["test"] in needed}
    ds = {}
    for t, c in ctx.items():
        x, z, y = XZY[t]
        require(not (x & z or x & y or z & y) and x | z | y <= full.keys(), "regions")
        require(
            tests[t]["policy"] == "same_unit"
            and tests[t]["peer"] == "nuclear"
            and tests[t]["kind"] == "all",
            t,
        )
        require(
            {Z[j] for j in opponents[c["branch"]]} & set(full.values())
            == {full[j] for j in x | y},
            t + " peer",
        )
        d = []
        for role in roles:
            q = local[c[role]]
            require(
                [group(q[k]) for k in "xzy"] == [x, z, y]
                and q["mode"] in ("include", "exclude"),
                t + " local",
            )
            subset = (
                group(q["d"])
                if q["mode"] == "include"
                else full.keys() - x - z - y - group(q["d"])
            )
            require(subset and subset <= full.keys() - x - z - y, t + " fourth region")
            d.append(subset)
        require(
            d[0] == full.keys() - x - z - y
            and d[3] == d[1] & d[2]
            and d[1:3] == d[4:6],
            t + " context",
        )
        ds[t] = list(map(len, d[:4]))
    kept = {}
    catalog = {}
    selected = {}
    for level in ("working", "strict"):
        table = {
            r["node"]: r
            for r in independent("all18-2-" + level + ".tsv.gz")
            if r["node"] in focus
        }
        below = defaultdict(set)
        for r in reversed(list(read("g27/g25/results/" + level))):
            if r["sample"]:
                below[r["id"]].add(r["sample"])
            if r["source"] in focus:
                node = r["source"]
                require(table[node]["target"] == r["id"], node + " id")
                if level == "working":
                    selected[node] = below[r["id"]]
                require(selected[node] == below[r["id"]], node + " anchor")
            below[r["parent"]].update(below[r["id"]])
        require(below[""] == K.keys(), "anchor universe")
        kept[level] = {frozenset(v) for v in below.values()}
        catalog[level] = table
    strict_disputed = {
        r["node"] for r in read("g27/g25/results/disputed") if r["strict"] == "1"
    }
    disputed = defaultdict(set)
    for r in independent("all18-2-strict.tsv.gz"):
        if r["node"] in strict_disputed:
            disputed[r["status"]].add(r["node"])
    require(
        len(strict_disputed) == 31
        and disputed["none"] == {"i10-n40515"}
        and len(disputed["one"]) == 8
        and len(disputed["many"]) == 22,
        "strict disputed",
    )
    # Only the fixed anchor and its required units. No claim that this is a complete solution.
    by_node = {
        n: set.union(*(units[records[k]["expanded"]] for k in A))
        for n, A in selected.items()
    }
    require(
        by_node["i10-n40515"]
        == {
            r[f]
            for r in sources
            if r["node"] == "i10-n40515"
            for f in ("k_record", "z_record")
        },
        "two disjoint units",
    )
    matches = defaultdict(list)
    contradictions = []
    found = defaultdict(set)
    for row in read("registry/inputs/clades"):
        R = {"tbm" + i.zfill(6) for i in row["records"].split(",")}
        for n, minimum in by_node.items():
            if not (R & minimum and R - minimum and minimum - R):
                continue
            A = selected[n]
            s = focus[n]
            k, z = s["k_record"], s["z_record"]
            P = R & K.keys()
            for level, shown in kept.items():
                if n not in catalog[level] or (P and frozenset(P) not in shown):
                    continue
                if A < P and k in A and z not in R:
                    reason = "larger"
                elif P and P < A and z in R and k not in A:
                    reason = "smaller"
                else:
                    require(n != "i10-n40515", "unexpected crossed clade")
                    continue
                require(
                    all(
                        view.startswith("previous_") for view in row["views"].split(",")
                    ),
                    row["id"],
                )
                branch = [b for b, S in opponents.items() if S == R & Z.keys()]
                for b in branch:
                    (test,) = [
                        t
                        for t, m in tests.items()
                        if m["node"] == n and m["branch"] == b
                    ]
                    x, zz, y = XZY[test]
                    require(
                        {K[i] for i in P} & full.keys()
                        == (x | zz | y if reason == "larger" else x),
                        row["id"] + " Kew projection",
                    )
                    matches[n, b, level].append(row["id"])
                found[n, level].add(row["id"])
                contradictions.append(
                    [
                        n,
                        level,
                        join(K[i] for i in A),
                        row["id"],
                        row["views"],
                        reason,
                        len(R),
                        len(P),
                        len(R & Z.keys()),
                        len(R - K.keys() - Z.keys()),
                        join(K[i] for i in P),
                        join(Z[i] for i in R & Z.keys()),
                        join(branch),
                    ]
                )
    for (n, l), refs in found.items():
        require(catalog[l][n]["status"] == "none" and refs, n + " contradiction")
        path = [
            r
            for r in independent("certificates.tsv")
            if r["node"] == n and r["condition"] == "2" and r["level"] == l
        ]
        s = focus[n]
        k, z = s["k_record"], s["z_record"]
        require(
            len(path) == 3
            and path[1]["rule"] == "unit"
            and {path[1]["from"], path[1]["to"]} == {k, z}
            and path[1]["reference"] == records[k]["expanded"]
            and refs & {path[0]["reference"], path[2]["reference"]},
            n + " certificate",
        )
    require(
        set(found)
        == {
            (n, l)
            for l, tab in catalog.items()
            for n, r in tab.items()
            if r["status"] == "none"
        },
        "all targets",
    )
    recover = {
        r["node"]: r
        for r in independent("rescued.tsv")
        if r["condition"] == "2" and r["level"] == "working" and r["node"] in focus
    }
    require(
        set(recover) == set(focus) - {"i10-n40515"}
        and all(
            r["removed"] == "previous_joint" and r["status"] == "one"
            for r in recover.values()
        ),
        "recovery",
    )
    summary = []
    for n, s in focus.items():
        k, z = s["k_record"], s["z_record"]
        A = selected[n]
        d = decisions[n]
        related = [t for t, r in tests.items() if r["node"] == n]
        require(len(related) == int(d["g23"]) and d["g24"] == "0", n + " tested")
        summary.append(
            [
                n,
                join(K[i] for i in A),
                k,
                z,
                records[k]["expanded"],
                int(s["z_run"] in s["k_runs"].split("_")),
                int(s["k_runs"] == s["z_run"]),
                catalog["working"][n]["status"],
                catalog["strict"].get(n, {}).get("status", "absent"),
                recover.get(n, {}).get("status", ""),
                len(related),
                d["main"],
            ]
        )
    contests = []
    for t, m in tests.items():
        n, b = m["node"], m["branch"]
        k = focus[n]["k_tip"]
        x, z, y = XZY[t]
        require(x | z == {K[i] for i in selected[n]} and k in z | y, t + " anchor")
        which = "Z" if k in z else "Y"
        require((z if which == "Z" else y) == {k}, t + " singleton")
        op = {Z[i] for i in opponents[b]}
        v = results[t]
        require(
            v["base"] == m["verdict"] and v["branch"] == b == ctx[t]["branch"],
            t + " verdict",
        )
        contests.append(
            [
                n,
                b,
                t,
                join(op),
                join(op - set(full.values())),
                join(x),
                join(z),
                join(y),
                which,
                *ds[t],
                m["a"],
                m["b"],
                m["a_loci"],
                m["b_loci"],
                m["verdict"],
                m["first"],
                m["second"],
                v["main"],
                v["fresh"],
                v["common_loci"],
                join(matches[n, b, "working"]),
                join(matches[n, b, "strict"]),
            ]
        )
    compare(
        HERE / "summary.tsv",
        "node anchors link_k link_z expanded shared_run same_runs working strict restored main_tests g25",
        sorted(summary),
        args.write,
    )
    compare(
        HERE / "clades.tsv",
        "node level anchors historical views rule total kew z24 other kew_tips z24_tips full_z24_match",
        sorted(contradictions),
        args.write,
    )
    compare(
        HERE / "contests.tsv",
        "node branch test all_z24 unmatched_z24 x z y link_side d da db common left right a_loci b_loci primary first second main fresh common_loci working_history strict_history",
        sorted(contests),
        args.write,
    )


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", type=Path, default=Path("."))
    parser.add_argument("--original", type=Path, nargs="+")
    parser.add_argument("--write", action="store_true")
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--online", action="store_true")
    group.add_argument("--metadata", type=Path)
    args = parser.parse_args()
    sources = list(rows(HERE / "sources.tsv"))
    if args.original:
        authors(args.original, sources)
    if args.metadata or args.online:
        archives(sources, args.metadata)
    history(args, sources)


if __name__ == "__main__":
    main()
