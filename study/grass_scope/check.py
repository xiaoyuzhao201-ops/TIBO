"""Audit published plant-tree label coverage only. No tree relationships are recovered."""

import argparse
import csv
import gzip
import io
import re
from collections import Counter
from hashlib import sha256
from pathlib import Path
from xml.etree import ElementTree as ET
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent
FOCUS = "g33-02c3cef1765a40ef9c4f"
CORE = (4193, 4196, 4130, 4202)
PREFIX = "gpwgIII_samples_metadata_taxonomy.tsv"
SETS = ("main", "strict_trimming", "no_shotgun")
RUN = re.compile(r"(?<![a-zA-Z0-9])[ESD]RR[0-9]+(?![a-zA-Z0-9])")
K4_SHA = "0424675cd244a020f8c5c0662f35b05aa1c905875db2d11fb57c78334f5fb706"
K3_SHA = "1a207b6d7f31dc7cc1f45d74517997fe1373c43f1b06f6a0943167e75fdf0f59"


def need(ok, why):
    if not ok:
        raise ValueError(why)


def read(f):
    if f.suffix == ".gz":
        with gzip.open(f, "rb") as stream:
            return stream.read()
    return f.read_bytes()


def table(f):
    return list(csv.DictReader(io.StringIO(read(f).decode()), delimiter="\t"))


def output(name, header, rows, write):
    f = HERE / name
    text = io.StringIO()
    w = csv.writer(text, delimiter="\t", lineterminator="\n")
    w.writerow(header.split())
    w.writerows(rows)
    raw = text.getvalue().encode()
    if write:
        if name.endswith(".gz"):
            with (
                f.open("wb") as b,
                gzip.GzipFile(fileobj=b, filename="", mode="wb", mtime=0) as h,
            ):
                h.write(raw)
        else:
            f.write_bytes(raw)
    else:
        need(raw == read(f), name)
    return list(csv.DictReader(io.StringIO(raw.decode()), delimiter="\t"))


def unordered(raw):
    # Drop internal labels, branch lengths and annotations. Never keep tip order.
    txt = re.sub(r"\[[^]]*\]", "", raw)
    labels = {s.strip().strip("'") for s in re.findall(r"(?<=[(,])\s*([^():,;]+)", txt)}
    need(
        len(labels) == txt.count(",") + 1 and txt.count(";") == 1 and "" not in labels,
        "tips",
    )
    return labels


def values(x):
    return {int(a) for a in x.split(",") if a}


def sig(xs):
    return sha256(",".join(map(str, sorted(xs))).encode()).hexdigest()


def index_common(archive, pairs, ref):
    source = table(HERE / "sources.tsv")
    need(len({s["file"] for s in source}) == len(source) == 15, "input list")
    for s in source:
        need(
            sha256((archive / s["file"]).read_bytes()).hexdigest() == s["sha256"],
            s["file"],
        )
    rows = table(archive / PREFIX)
    ids = Counter(r["analysis_ID"] for r in rows)
    used = Counter(t for r in rows for t in RUN.findall(r["repo_accession"]))
    selected = {}
    for line, r in enumerate(rows, 2):
        tokens = RUN.findall(r["repo_accession"])
        if not tokens:
            continue
        need(
            len(tokens) == 1 and r["repo_accession"].strip() == "INSDC: " + tokens[0],
            line,
        )
        key = r["analysis_ID"]
        if used[tokens[0]] == ids[key] == 1 and key not in ("NA", ""):
            selected[tokens[0]] = line, r
    need(
        len(rows) == 1702 and len(used) == sum(used.values()) == 783,
        "GPWG sample table",
    )
    mapped = {i: selected[r["runs"]] for i, r in pairs.items() if r["runs"] in selected}
    need(len(mapped) == 442, "mapped")
    # Count occurrences across the whole Kew manifest, including composite cells.
    for edition in (3, 4):
        whole = table(archive / f"k{edition}.0-sequence_manifest.txt")
        counts = Counter(t for q in whole for t in RUN.findall(q["Sequence_ID"]))
        for i in mapped:
            code = pairs[i]["runs"]
            q = whole[int(pairs[i][f"k{edition}_row"]) - 1]
            need(
                counts[code] == 1
                and q["Sequence_ID"].strip() == code
                and q["Sequence_type"] == "Read"
                and q["Repository_name"] == "INSDC",
                (edition, i),
            )
            if i in CORE:
                need(
                    q["Species_name"] == mapped[i][1]["acc_species"], ("name audit", i)
                )
    detail = []
    for role, i in zip("XZYC", CORE):
        line, r = mapped[i]
        run = pairs[i]["runs"]
        (ena,) = table(archive / f"{run}.tsv")
        need(
            ena["run_accession"] == run and ena["scientific_name"] == r["acc_species"],
            run,
        )
        sample = ET.parse(archive / (ena["sample_accession"] + ".xml")).find(
            ".//SAMPLE"
        )
        need(
            sample is not None
            and sample.get("accession") == ena["sample_accession"]
            and sample.findtext("SAMPLE_NAME/SCIENTIFIC_NAME")
            == ena["scientific_name"],
            run,
        )
        alias = sample.get("alias", "")
        if i == 4196:
            need(
                alias == "Z16052"
                and r["isolate"] == "FDS: " + alias
                and "_" + alias + "__" in r["analysis_ID"],
                run,
            )
        else:
            paftol = re.fullmatch(r"PAFTOL_Sample_([0-9]+)", alias)
            need(
                paftol and r["analysis_ID"].startswith(f"PAFTOL_{int(paftol[1])}__"),
                run,
            )
        detail.append(
            (
                role,
                i,
                line,
                run,
                r["analysis_ID"],
                r["species_orig"],
                r["acc_species"],
                ena["study_accession"],
                ena["sample_accession"],
                ena["secondary_sample_accession"],
                alias,
            )
        )
    fromid = {r["analysis_ID"]: i for i, (_, r) in mapped.items()}
    sp = {}
    with ZipFile(archive / "astralpro_trees.zip") as z:
        for f in z.namelist():
            if not f.endswith(".astralpro"):
                continue
            dataset = int(re.search(r"dataset([123])_", f)[1])
            tips = unordered(z.read(f).decode())
            need(
                dataset not in sp
                and len(tips) == (841 if dataset == 3 else 1153)
                and all(ids[t] == 1 for t in tips),
                f,
            )
            sp[dataset] = tips
            need({fromid[i] for i in tips & fromid.keys()} == ref[dataset], f)
    need(sp.keys() == {1, 2, 3} and sp[1] == sp[2] and sp[3] < sp[1], "summary trees")
    links = []
    for i, (line, r) in sorted(mapped.items()):
        a = pairs[i]
        seen = [int(i in ref[k]) for k in (1, 2, 3)]
        need(bool(seen[0]) == (r["removed_nuclear"] == "NA"), i)
        links.append(
            (i, a["runs"], a["k3_row"], a["k4_row"], line, r["removed_nuclear"], *seen)
        )
    return links, detail, sp, fromid, ids


def material(label, marker):
    # Match the whole author token. Additional terminal strings never create a match.
    if label.startswith(marker + "__"):
        raw = label[len(marker) + 2 :].split("___", 1)[0]
    else:
        raw, sep, rest = label.partition("__" + marker)
        need(bool(sep) and (not rest or rest.startswith("___")), "marker tag")
    base = re.sub(r"\.(?:main|[0-9]+)$", "", raw).removesuffix(".")
    return base, base == raw


def panels(archive, sp, fromid, ids, bits):
    need(all("." not in x and "Ang353_" not in x for x in ids), "analysis ID grammar")
    rows = []
    for dataset, stem in enumerate(SETS, 1):
        with ZipFile(archive / f"gene_trees_dataset{dataset}_{stem}_final.zip") as z:
            for f in sorted(z.namelist()):
                if f.endswith("/"):
                    continue
                need(f.endswith(".raxml.support"), f)
                marker = re.search(r"(Ang353_g[0-9]+(?:_[12]P)?)_dataset", f)[1]
                tag = marker.removeprefix("Ang353_g")
                labels = unordered(z.read(f).decode())
                copies = Counter()
                exact = set()
                for s in labels:
                    k, ok = material(s, marker)
                    need(ids[k] == 1 and k in sp[dataset], ("tip key", dataset, tag, k))
                    copies[k] += 1
                    if ok:
                        exact.add(k)
                observed = {fromid[t] for t in copies.keys() & fromid.keys()}
                multi = {
                    fromid[t] for t in copies.keys() & fromid.keys() if copies[t] > 1
                }
                keep = {fromid[t] for t in exact & fromid.keys() if copies[t] == 1}
                rows.append(
                    (
                        dataset,
                        tag,
                        len(labels),
                        len(copies),
                        len(observed),
                        len(keep),
                        bits(keep),
                        bits(multi),
                        bits(observed - keep - multi),
                    )
                )
    return rows


def numeric(k3, k4, roster, bits):
    view = {}
    for k, f, sha in ((3, k3, K3_SHA), (4, k4, K4_SHA)):
        need(sha256(read(f)).hexdigest() == sha, f)
        lut = {(int(a["k3_row"]) if k == 3 else i): i for i, a in roster.items()}
        view[k] = {}
        for row in table(f):
            g = row["locus"]
            if g == "species":
                continue
            tips = {int(t) for t in unordered(row["tree"])}
            need(g not in view[k], (g, k))
            view[k][g] = bits({lut[j] for j in tips & lut.keys()})
    need(len(view[3]) == 353 and view[3].keys() == view[4].keys(), "loci")
    return [(g, view[3][g], view[4][g]) for g in sorted(view[3], key=int)]


def inputs(study):
    rows = table(study / "kew3_pair/pairs.tsv.gz")
    pairs = {int(s["left"]): s for s in rows}
    need(len(rows) == len(pairs) == len({r["runs"] for r in rows}) == 7239, "Kew pairs")
    ref = {
        int(s["source"][-1]): values(s["left"])
        for s in table(study / "hold34/matches.tsv.gz")
        if s["source"].startswith("grass_tree")
    }
    need([len(ref[i]) for i in (1, 2, 3)] == [429, 429, 428], "summary panel")
    g33 = study / "g33/inputs"
    cases = table(g33 / "cases.tsv.gz")
    tests = {s["test"]: s for s in table(g33 / "matrix.tsv.gz")}
    # Use existing question IDs and registered tip numbers only.
    witness = table(study / "g34/inputs/witnesses.tsv")
    g34 = {s["test"] for s in witness}
    need(
        len(cases) == 1064
        and len(tests) == 2837
        and len(g34) == 50
        and g34 <= tests.keys(),
        "question universe",
    )
    (chosen,) = [s for s in cases if s["base"] == FOCUS]
    (w,) = [s for s in witness if s["test"] == FOCUS]
    need(
        tuple(int(w[k]) for k in "xzyd") == (4192, 4194, 4130, 4278),
        "first G34 witness",
    )
    need(chosen["common"] == chosen["a"] and chosen["node"] == "i10-n07643", "common")
    return pairs, ref, tests, cases, g34, chosen


def masks(links, genes, kew, ref, pairs):
    keep = {int(r["left"]) for r in links}
    need(
        len(keep) == len(links) == 442 and ref[1] <= keep <= pairs.keys(), "pair roster"
    )
    for r in links:
        i = int(r["left"])
        need(
            pairs[i]["runs"] == r["run"]
            and all(r[k] == pairs[i][k] for k in ("k3_row", "k4_row")),
            i,
        )
        need(all(int(r["s" + str(k)]) == (i in ref[k]) for k in (1, 2, 3)), i)
        need((r["removed"] == "NA") == (i in ref[1]), i)
    lookup = {i: 1 << j for j, i in enumerate(sorted(keep))}

    def mask(x):
        return sum(lookup[i] for i in keep & x)

    def parse(h):
        v = int(h, 16)
        need(v.bit_length() <= len(keep) and hex(v)[2:] == h, "bit mask")
        return v

    seen = {k: mask(ref[k]) for k in ref}
    whole = {g["gene"]: parse(g["k3"]) & parse(g["k4"]) for g in kew}
    need(len(whole) == len(kew) == 353, "Kew loci")
    gp = {i: {} for i in (1, 2, 3)}
    for q in genes:
        k = int(q["dataset"])
        tag = q["tag"]
        need(tag not in gp[k], "repeated GPWG tag")
        direct, multi, suffix = (parse(q[key]) for key in ("exact", "multi", "suffix"))
        allbits = direct | multi | suffix
        need(
            allbits & ~seen[k] == 0
            and allbits.bit_count() == int(q["observed"])
            and direct.bit_count() == int(q["n_exact"]),
            "GPWG counts",
        )
        need(
            not (multi & suffix or direct & (multi | suffix))
            and int(q["tips"]) >= int(q["ids"]) >= int(q["observed"]),
            "tip categories",
        )
        gp[k][tag] = direct
    need(
        len(gp[1]) == len(gp[3]) == 331
        and len(gp[2]) == 315
        and gp[1].keys() == gp[3].keys()
        and gp[2].keys() < gp[1].keys(),
        "tag sets",
    )
    split = {f"{g}_{a}P" for g in (4527, 5434, 5945, 5950) for a in (1, 2)}
    need(
        all(group.keys() - whole.keys() == split for group in gp.values()),
        "non-unique locus tags",
    )
    shared = {
        k: {g: v & whole[g] for g, v in group.items() if g in whole}
        for k, group in gp.items()
    }
    common = {g: shared[1][g] & shared[2][g] & shared[3][g] for g in shared[2]}
    need(len(common) == 307, "common locus tags")
    return mask, seen, gp, whole, shared, common


def scope(pairs, tests, cases, mask):
    zones = {}
    for test, s in tests.items():
        x, z, y, d = (values(s[k]) for k in "xzyd")
        need(s["mode"] in {"exclude", "include"}, test)
        if s["mode"] == "exclude":
            d = pairs.keys() - x - y - z - d
        allfour = (x, z, y, d)
        need(
            all(allfour)
            and len(x | z | y | d) == sum(map(len, allfour))
            and x | z | y | d <= pairs.keys(),
            test,
        )
        zones[test] = tuple(mask(v) for v in allfour)
    for c in cases:
        r = tests[c["base"]]
        x, z, y = [values(r[k]) for k in "xzy"]
        need(sig(x | z) == c["a_sha256"] and sig(x | y) == c["b_sha256"], c["base"])
        need(
            all(
                not c[k] or zones[c[k]][:3] == zones[c["base"]][:3]
                for k in ("a", "b", "common")
            ),
            c["node"],
        )
    return zones


def occupied(zones, panel):
    return tuple((panel & axis).bit_count() for axis in zones)


def eligible(zones, panel):
    x, z, y, d = zones
    return bool(x & panel and z & panel and y & panel and d & panel)


def summaries(zones, g34, cases, seen, gp, whole, shared, common, chosen):
    out = []
    status = []
    for k in (1, 2, 3):
        applicable = set()
        for test, areas in sorted(zones.items()):
            counts = occupied(areas, seen[k])
            missing = "".join(r for r, n in zip("XZYD", counts) if not n)
            a = b = c = d = 0
            if not missing:
                applicable.add(test)
                a = sum(eligible(areas, v) for v in gp[k].values())
                b = sum(eligible(areas, gp[k][g]) for g in shared[k])
                c = sum(eligible(areas, v) for v in shared[k].values())
                d = sum(eligible(areas, v) for v in common.values())
            out.append([k, test, int(test in g34), *counts, missing or "-", a, b, c, d])
        need(applicable & g34 == {FOCUS}, "G34 coverage")
        matches = [r for r in cases if r["base"] in applicable]
        need(all(r["strict"] == "0" for r in matches), "G33 strict")
        status.append(
            [
                k,
                seen[k].bit_count(),
                len(gp[k]),
                len(shared[k]),
                len(applicable),
                len(matches),
                len({r["node"] for r in matches}),
                len(applicable & g34),
            ]
        )
    # Coverage of each focal tree on the near and broad outer sets.
    panels = []
    for k in (1, 2, 3):
        for g, v in sorted(gp[k].items()):
            row = [k, g, int(g in whole)]
            for value in (v, shared[k].get(g), common.get(g)):
                if value is None:
                    row.extend(["-"] * 6)
                else:
                    row.extend(occupied(zones[FOCUS], value))
                    row.extend(
                        occupied(zones[chosen[role]], value)[3] for role in ("a", "b")
                    )
            panels.append(row)
    return status, out, panels


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path("."))
    parser.add_argument(
        "--archive",
        type=Path,
        help="Local directory containing only the listed public metadata and tree inputs",
    )
    parser.add_argument(
        "--trees", type=Path, help="Data folder in TIBO-numeric-trees-r1"
    )
    parser.add_argument(
        "--write", action="store_true", help="Generate outputs beside this script"
    )
    a = parser.parse_args()
    need(
        bool(a.trees) == bool(a.archive) and (a.archive or not a.write),
        "supply both archive and trees for source checks",
    )
    csv.field_size_limit(1 << 22)
    study = a.root / "study"
    pairs, ref, tests, cases, g34, chosen = inputs(study)
    if a.archive:
        records, detail, sp, fromid, ids = index_common(a.archive, pairs, ref)
        idx = {i: 1 << j for j, i in enumerate(sorted(fromid.values()))}

        def bits(xs):
            return hex(sum(idx[i] for i in xs))[2:]

        links = output(
            "pairs.tsv",
            "left run k3_row k4_row gp_line removed s1 s2 s3",
            records,
            a.write,
        )
        focus = output(
            "materials.tsv",
            "zone left gp_line run analysis_id original accepted project biosample sample_id alias",
            detail,
            a.write,
        )
        genes = output(
            "genes.tsv.gz",
            "dataset tag tips ids observed n_exact exact multi suffix",
            panels(a.archive, sp, fromid, ids, bits),
            a.write,
        )
        kew = output(
            "kew.tsv.gz",
            "gene k3 k4",
            numeric(
                study / "kew3/numeric/topologies.tsv.gz",
                a.trees / "loci/topologies.tsv.gz",
                {i: pairs[i] for i in idx},
                bits,
            ),
            a.write,
        )
    else:
        links, focus, genes, kew = [
            table(HERE / f)
            for f in ("pairs.tsv", "materials.tsv", "genes.tsv.gz", "kew.tsv.gz")
        ]
    need(
        [(r["left"], r["run"], r["gp_line"]) for r in focus]
        == [
            (s["left"], s["run"], s["gp_line"])
            for i in CORE
            for s in links
            if int(s["left"]) == i
        ],
        "focus runs",
    )
    mask, seen, gp, whole, shared, common = masks(links, genes, kew, ref, pairs)
    zones = scope(pairs, tests, cases, mask)
    need(zones[chosen["common"]] == tuple(mask({i}) for i in CORE), "fixed coverage")
    summary, coverage, pan = summaries(
        zones, g34, cases, seen, gp, whole, shared, common, chosen
    )
    output(
        "summary.tsv",
        "dataset samples raw_tags single_tags tests cases nodes g34",
        summary,
        a.write,
    )
    output(
        "coverage.tsv.gz",
        "dataset test g34 x z y d missing raw single triple all5",
        coverage,
        a.write,
    )
    output(
        "focal.tsv.gz",
        "dataset tag single "
        + " ".join(
            src + "_" + zone
            for src in ("gp", "triple", "all5")
            for zone in ("x", "z", "y", "d", "da", "db")
        ),
        pan,
        a.write,
    )
    active = {r[1]: r[-1] for r in coverage if r[-1]}
    need(
        len(active) == 64 and all((r[1] in active) == (r[7] == "-") for r in coverage),
        "eligible projection",
    )
    rows = []
    for r in cases:
        if r["base"] not in active:
            continue
        row = [
            r[k]
            for k in (
                "node",
                "published",
                "b_sha256",
                "strict",
                "base",
                "a",
                "b",
                "common",
            )
        ]
        for key in ("base", "a", "b", "common"):
            row.append(active.get(r[key], 0) if r[key] else "-")
        rows.append(row)
    output(
        "cases.tsv",
        "node published b_sha256 strict base a b common n_base n_a n_b n_common",
        rows,
        a.write,
    )
    # Negative control. A run in the accession list need not be present on a tree.
    controls = []
    for test, area in sorted(zones.items()):
        if not all(area) or eligible(area, seen[1]):
            continue
        loss = []
        for axis in area:
            if axis & seen[1]:
                loss.append("-")
            else:
                loss.append(
                    ",".join(
                        str(i)
                        for i in sorted(
                            int(r["left"])
                            for r in links
                            if mask({int(r["left"])}) & axis
                        )
                    )
                )
        controls.append([test, int(test in g34), *loss])
    output("metadata_only.tsv", "test g34 x z y d", controls, a.write)
    need([r[3] for r in controls if r[1]] == ["3117", "3117"], "Z counterexamples")
    exclusions = []
    for k in (1, 2, 3):
        available = 0
        for g in gp[k].values():
            available |= g
        direct = {i for i in ref[k] if mask({i}) & available}
        repeated = [q for q in genes if int(q["dataset"]) == k]

        def totals(key, subset=repeated):
            return sum(int(q[key], 16).bit_count() for q in subset)

        absent = sorted(ref[k] - direct)
        exclusions.append(
            [
                k,
                len(direct),
                totals("exact"),
                totals("multi"),
                totals("suffix"),
                ",".join(map(str, absent)),
            ]
        )
    output(
        "exclusions.tsv",
        "dataset any_exact exact multi suffix never_exact",
        exclusions,
        a.write,
    )
    for r in coverage:
        if r[1] in (FOCUS, chosen["a"], chosen["b"]):
            print(*r)
    print(
        "Verified",
        len(links),
        "run matches,",
        len(genes),
        "GPWG gene trees and",
        len(zones),
        "G33 scopes.",
    )


if __name__ == "__main__":
    main()
