"""Audit coverage from public terminal labels only. No external relationships are reconstructed."""

import argparse
import csv
import gzip
import hashlib
import io
import json
import re
import tarfile
from collections import Counter, defaultdict
from pathlib import Path
from xml.etree import ElementTree as ET
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent


def check(ok, key):
    if not ok:
        raise ValueError(key)


def read(p):
    with (gzip.open if p.suffix == ".gz" else open)(p, "rt", encoding="utf-8") as f:
        yield from csv.DictReader(f, delimiter="\t")


def group(s):
    return set(filter(None, s.split(",")))


def join(s):
    return ",".join(sorted(s, key=int))


def report(name, header, rows, save):
    target = HERE / name
    buf = io.StringIO()
    f = csv.writer(buf, delimiter="\t", lineterminator="\n")
    f.writerow(header.split())
    f.writerows(rows)
    data = buf.getvalue().encode()
    if save:
        target.write_bytes(
            gzip.compress(data, mtime=0) if name.endswith(".gz") else data
        )
    else:
        check(
            data
            == (
                gzip.decompress(target.read_bytes())
                if name.endswith(".gz")
                else target.read_bytes()
            ),
            name,
        )
    print(name, len(rows))


def labels(blob):
    # Strip comments and collect terminal identifiers only. Never emit order or internal node information.
    s = re.sub(r"\[[^\]]*\]", "", blob.decode("utf-8-sig"))
    ids = re.findall(r"[(,]\s*([^\s:,()\[\];]+)", s)
    check(ids and len(ids) == len(set(ids)), "empty or duplicate terminal labels")
    return set(ids)


def package(path):
    with tarfile.open(path) as tar:
        for entry in sorted(tar, key=lambda e: e.name):
            if (
                entry.isfile()
                and "._" not in entry.name
                and entry.name.endswith((".tre", ".nwk", ".treefile", ".contree"))
            ):
                yield labels(tar.extractfile(entry).read())


def appendix(file, prior=False):
    # A, B and D for Sapindaceae, M for the prior Malvales comparison. The author table itself stays outside the project.
    with ZipFile(file) as x:
        pool = [
            "".join(v.itertext()) for v in ET.fromstring(x.read("xl/sharedStrings.xml"))
        ]
        for _, r in ET.iterparse(x.open("xl/worksheets/sheet1.xml")):
            if r.tag.endswith("}row"):
                d = {}
                for c in r.findall("{*}c"):
                    k = c.get("r").rstrip("0123456789")
                    v = c.findtext("{*}v")
                    if v and k in (("M",) if prior else ("A", "B", "D")):
                        d[k] = pool[int(v)] if c.get("t") == "s" else v
                if prior and "M" in d:
                    # Use the identifier printed in a cell. No URLs from this file are followed.
                    item = d["M"].rsplit("/", 1)[-1].split(".")
                    if len(item) > 3:
                        yield item[2], item[1], int(r.get("r"))
                if all(q in d for q in "ABD") and re.fullmatch(r"ERX[0-9]+", d["D"]):
                    yield d["A"] + "_" + d["B"], d["D"], int(r.get("r"))
                r.clear()


def unique(pairs):
    all_ids = defaultdict(list)
    for key, val in pairs:
        all_ids[key].append(val)
    return {k: v[0] for k, v in all_ids.items() if len(v) == 1}


def collect(src, prior, kew, z24, save):
    holdings = defaultdict(list)
    db = []
    for item in read(HERE / "files.tsv"):
        p = (prior if "figshare" in item["url"] else src) / item["file"]
        b = p.read_bytes()
        if p.name.startswith("PRJEB"):
            db.extend(read(p))
            b = ("\n".join(sorted(b.decode().splitlines())) + "\n").encode()
        check(
            len(b) == int(item["bytes"])
            and hashlib.sha256(b).hexdigest() == item["sha256"],
            p.name,
        )
    experiments = unique((r["experiment_accession"], r["run_accession"]) for r in db)
    aliases = unique((r["experiment_alias"], r["run_accession"]) for r in db)
    direct = unique(
        (r[10], t) for t, r in kew.items() if re.fullmatch(r"[ESD]RR[0-9]+", r[10])
    )

    def add(label, tags, m):
        tips = {m[t] for t in tags if t in m}
        check(len(tips) == len(tags & m.keys()), "nonunique tip assignment")
        holdings[label].append((len(tags), tips))

    # Bind study-local labels to its own appendix. Cross-study identifiers must be literal run matches.
    app = list(appendix(src / "sapPMC1.xlsx"))
    bylabel = unique((a, b) for a, b, _ in app)
    byexp = unique((b, a) for a, b, _ in app)
    sap = {
        a: direct[experiments[b]]
        for a, b in bylabel.items()
        if b in byexp and experiments.get(b) in direct
    }
    references = {b: i for a, b, i in app}
    examples = []
    for tip in ("10952", "10964", "10990", "10942", "10959", "11045", "10991", "10992"):
        r = kew[tip]
        target = r[4].replace(" ", "_")
        b = bylabel[target]
        examples.append(
            [tip, r[10], references[b], b, experiments[b], int(sap.get(target) == tip)]
        )
    report(
        "examples.tsv",
        "kew_tip kew_run appendix_row experiment study_run coincides",
        examples,
        save,
    )
    for n in (
        "3_Sapindaceae_astral_species_tree.nwk",
        "4_Sapindaceae_RAxML_species_tree.nwk",
    ):
        add("sap_summary", labels((src / n).read_bytes()), sap)
    for b in (src / "2_Sapindaceae_gene_trees.nwk").read_bytes().splitlines():
        if b.strip():
            add("sap_gene", labels(b), sap)
    check(len(holdings["sap_gene"]) == 343, "gene rows")

    # Provisional code-level matches only. Require the same run in ENA, Kew and Z24.
    myr = {}
    for a, u in aliases.items():
        if re.fullmatch("PAFTOL_0[0-9]{5}", a) and u in direct:
            stem = a[-5:]
            if "s" + stem in z24 and z24["s" + stem][10] == u:
                myr[stem + "_L001"] = direct[u]
    for ids in package(src / "M_tree.tgz"):
        add("myr_code", ids, myr)

    ids = unique(
        (r["analysis_ID"], r["repo_accession"].removeprefix("INSDC: "))
        for r in read(src / "gpwgIII_samples_metadata_taxonomy.tsv")
        if r["analysis_ID"] not in ("NA", "")
    )
    grass = {a: direct[u] for a, u in ids.items() if u in direct}
    with ZipFile(src / "astralpro_trees.zip") as z:
        for n in sorted(z.namelist()):
            if n.endswith(".astralpro"):
                add("grass_summary", labels(z.read(n)), grass)
    gent = {
        a: direct[u]
        for a, u in aliases.items()
        if u in direct and a.startswith("PAFTOL_")
    }
    for f in (
        "3_Exons_AstralTree.tar.gz",
        "5_Exons_MLTree.tar.gz",
        "8_Plastid_Genetrees.tar.gz",
        "9_Plastid_species_trees.tar.gz",
    ):
        for ids in package(src / f):
            add("gent_alias", ids, gent)
    with (src / "mela.csv").open() as file:
        ids = {r[0] for r in csv.reader(file) if r}
        add("african_index", ids, direct)
    a = labels((src / "aste.tre").read_bytes())
    check(
        "Corymbium_sp" in a
        and "Corymbium_villosum" in a
        and not any(q in a for q in ("Corymbium_glabrum", "Corymbium_cymosum")),
        "Asteraceae labels",
    )
    add("aster_labels", a, {})
    # ATFX correspondence follows the already documented study/material record.
    prev = unique(
        (a, b) for a, b, _ in appendix(prior / "AppendixS1_R1_5nov2024.xlsx", True)
    )
    check(prev["Muntingia_calabura"] == "ATFX", "prior accession")
    prev["Muntingia_calabura"] = "ERR2040459"
    add(
        "prior_malvales",
        labels((prior / "ASTRAL_species_tree.tre").read_bytes()),
        {a: direct[u] for a, u in prev.items() if u in direct},
    )
    return [
        (a, i, n, join(tips))
        for a, rows in sorted(holdings.items())
        for i, (n, tips) in enumerate(rows, 1)
    ]


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", type=Path, default=Path("."))
    parser.add_argument("--sources", type=Path)
    parser.add_argument("--prior", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    check(not args.write or args.sources, "--write requires --sources")

    def tsv(p):
        return read(args.root / "study" / (p + ".tsv.gz"))

    with gzip.open(args.root / "site/data/catalog.json.gz", "rt") as f:
        records = json.load(f)["rows"]
    kew = {str(int(r[1][4:])): r for r in records if r[3] == "kew4"}
    z24 = {r[1]: r for r in records if r[3] == "nuclear"}
    check(len(kew) == 20475 and len(z24) == 9512, "reference sample sets")
    if args.sources:
        rows = collect(args.sources, args.prior or args.sources, kew, z24, args.write)
        report("presence.tsv.gz", "source index labels kew_tips", rows, args.write)
    sources = defaultdict(list)
    for r in read(HERE / "presence.tsv.gz"):
        s = group(r["kew_tips"])
        check(
            s <= kew.keys() and int(r["index"]) == len(sources[r["source"]]) + 1,
            r["source"],
        )
        sources[r["source"]].append(s)
    cases = {
        r["node"]: r for r in tsv("g27/g25/results/disputed") if r["strict"] == "1"
    }
    statuses = {
        lev: {
            r["node"]: r
            for r in tsv("g28/independent/all18-2-" + lev)
            if r["node"] in cases
        }
        for lev in ("working", "strict")
    }
    both = {n for n in cases if all(t[n]["status"] == "one" for t in statuses.values())}
    check(
        len(cases) == 31
        and len(both) == 8
        and sum(int(r["kew_cross"]) for r in cases.values()) == 5,
        "scope",
    )
    check(
        all(
            statuses["working"][n]["low"] == statuses["strict"][n]["low"] for n in both
        ),
        "same members",
    )
    sets = defaultdict(set)
    for r in tsv("g27/g25/inputs/matching"):
        sets[r["peer"], r["policy"]].add(r["left"])
    contexts = [r for r in tsv("g27/g25/inputs/contexts") if r["node"] in cases]
    needed = {r[q] for r in contexts for q in ("base", "a", "b") if r[q]}
    matrix = {r["test"]: r for r in tsv("g27/g25/inputs/matrix") if r["test"] in needed}
    # Fixed examples check coverage only. They never modify the full regions.
    examples = {
        ("i10-n14108", "k4-n23053"): ("prior_malvales", "11525 11584 11526 11585"),
        ("i10-n14108", "k4-n23170"): ("prior_malvales", "11584 11525 11585 11526"),
        ("i10-n14780", "k4-n23728"): ("prior_malvales", "11863 11862 11865 11940"),
        ("i10-n12952", "z24-2292368346099ab7"): ("sap_gene", "10952 10990 10942 11045"),
        ("i10-n12972", "z24-2292368346099ab7"): ("sap_gene", "10964 10990 10942 11045"),
        ("i10-n12972", "z24-6e8fa5106f638c01"): ("sap_gene", "10964 10990 10959 10952"),
        ("i10-n12972", "z24-bf1ad70055b7bf08"): ("sap_gene", "10964 10990 10952 10942"),
        ("i10-n21038", "z24-91be5b0c84ee65e3"): ("myr_code", "6990 6991 7020 6992"),
        ("i10-n21211", "z24-1342948a543ca6f1"): ("myr_code", "7091 7089 7095 6951"),
        ("i10-n21510", "k4-n14569"): ("myr_code", "7283 7227 7284 7286"),
    }
    checked = []
    totals = []
    audit = []
    count = Counter()
    for r in contexts:
        n = r["node"]
        count[n] += 1
        x, z, y = [group(matrix[r["base"]][q]) for q in "xzy"]

        def d(role, r=r, x=x, z=z, y=y):
            m = matrix[r[role]]
            check(
                [group(m[q]) for q in "xzy"] == [x, z, y]
                and m["mode"] in ("include", "exclude"),
                r["test"],
            )
            ids = group(m["d"])
            return (
                ids
                if m["mode"] == "include"
                else sets[r["peer"], r["policy"]] - x - z - y - ids
            )

        a, b = d("a"), d("b")
        zones = (x, z, y, a, b, a & b)
        check(
            [len(a), len(b), len(a & b)]
            == [int(r[q]) for q in ("da", "db", "overlap")],
            r["branch"],
        )
        key = [n, r["origin"], r["branch"], r["policy"], r["test"]]
        if (n, r["branch"]) in examples and r["policy"] in ("same_unit", "all"):
            which, ids = examples[n, r["branch"]]
            fixed = ids.split()
            check(
                len(fixed) == 4
                and all(t in v for t, v in zip(fixed, (x, z, y, a & b), strict=True)),
                n,
            )
            appearances = [
                str(i)
                for i, tipset in enumerate(sources[which], 1)
                if set(fixed) <= tipset
            ]
            check(appearances, n + " fixed")
            checked.append(
                key
                + [
                    which,
                    *fixed,
                    *[kew[t][10] for t in fixed],
                    len(appearances),
                    ",".join(appearances),
                ]
            )
        totals.append(
            key
            + [
                statuses["working"][n]["status"],
                statuses["strict"][n]["status"],
                cases[n]["kew_cross"],
                kew[min(x, key=int)][5],
                *map(len, zones),
                *[min(q, key=int) if q else "" for q in zones],
            ]
        )
        for source, panels in sources.items():
            union = set.union(*panels)
            seen = [len(v & union) for v in zones]
            if not any(seen[:2]):
                continue
            hits = [
                sum(all(p & s for s in (x, z, y, w)) for p in panels) for w in zones[3:]
            ]
            audit.append(
                key
                + [
                    source,
                    len(panels),
                    *seen,
                    *hits,
                    *[min(v & union, key=int) if v & union else "" for v in zones],
                ]
            )
    check(count == {n: int(r["contexts"]) for n, r in cases.items()}, "question counts")
    base = "node origin branch policy test "
    report(
        "scope.tsv",
        base
        + "working strict kew_cross x_example_family x z y da db common example_x example_z example_y example_da example_db example_common",
        sorted(totals),
        args.write,
    )
    report(
        "coverage.tsv",
        base
        + "source records x z y da db common co_da co_db co_common example_x example_z example_y example_da example_db example_common",
        sorted(audit),
        args.write,
    )
    report(
        "fixed.tsv",
        base + "source x z y common_d x_run z_run y_run d_run n rows",
        sorted(checked),
        args.write,
    )
    for source, panels in sources.items():
        print(
            source,
            len(panels),
            len(set.union(*panels)),
            sorted({v[0] for v in audit if v[5] == source and (v[13] or v[14])}),
        )


if __name__ == "__main__":
    main()
