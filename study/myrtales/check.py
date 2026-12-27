"""Audit only published terminal identifiers and specimen metadata. Python 3.10+."""
import argparse
import csv
import gzip
import hashlib
import io
import json
import re
import tarfile
import xml.etree.ElementTree as ET
from collections import Counter, defaultdict
from pathlib import Path
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent
CUTOFF = "2021-07-23"
CITATION = "4195e042-b632-47ba-9545-32a5e3033ff7"
SPECIMEN = "cd6e21c8-9e8a-493a-8a76-fbf7862069e5"
FOCUS = {
    "i10-n21038": ("z24-91be5b0c84ee65e3", [6990, 6991, 7020, 6992]),
    "i10-n21211": ("z24-1342948a543ca6f1", [7091, 7089, 7095, 6951]),
    "i10-n21510": ("k4-n14569", [7283, 7227, 7284, 7286]),
}


EXTRA = {7285, 7288, 7289, 7226, 7318}
PRIOR_PROJECTS = {"PRJEB38536", "PRJEB42150", "PRJEB42299", "PRJEB42302", "PRJEB42436"}
LABEL_COLUMNS = ("terminal form alias alias_match study experiment biosample run other_run "
                 "other_voucher_run kew z24 subset baker_S2_row baker_run kew_row z24_row author_merge")
SPECIMEN_COLUMNS = ("kew terminal run kew_row z24 z24_row herb number kew_catalog "
                    "z24_catalog ena_catalog citation label specimen specimen_label")
VERSIONS = ("1.0", "1.1", "2.0", "2.1", "3.0", "4.0")


def check(ok, key):
    if not ok:
        raise ValueError(key)


def read(path):
    with (gzip.open if path.suffix == ".gz" else open)(path, "rt", encoding="utf-8") as f:
        yield from csv.DictReader(f, delimiter="\t")


def unique(rows, key):
    out = {r[key]: r for r in rows}
    check(len(out) == len(rows), key)
    return out


def report(name, cols, rows, write):
    out = io.StringIO()
    writer = csv.writer(out, delimiter="\t", lineterminator="\n")
    writer.writerow(cols.split())
    writer.writerows(rows)
    buf = out.getvalue().encode()
    if write:
        (HERE / name).write_bytes(buf)
    check((HERE / name).read_bytes() == buf, name)
    print(name, len(rows))


def fields(buf):
    return {k.rsplit("/", 1)[-1]: v for k, v in json.loads(buf).items()}


def verify(paths):
    src, gbif = {}, {}
    for r in read(HERE / "sources.tsv"):
        k = r["file"]
        file = next((d / k for d in paths if (d / k).is_file()), None)
        check(file is not None and k not in src, "missing or duplicate source name " + k)
        src[k] = file
        data = file.read_bytes()
        if r["method"] == "tsv-before":
            lines = data.decode().splitlines()
            check(lines[0].endswith("\tfirst_public"), k)
            rows = [s for s in lines[1:] if s.rsplit("\t", 1)[1] <= CUTOFF]
            data = ("\n".join(lines[:1] + sorted(rows)) + "\n").encode()
        elif r["method"] == "fields":
            d = gbif[k] = fields(data)
            keys = "key doi license"
            if k.isdecimal():
                keys = ("datasetKey key occurrenceID basisOfRecord catalogNumber "
                        "recordNumber scientificName associatedSequences institutionCode")
            data = json.dumps([d.get(t) for t in keys.split()], ensure_ascii=False).encode()
            check(str(d["key"]) == k, k)
        else:
            check(r["method"] == "raw", k)
        check(len(data) == int(r["bytes"]) and hashlib.sha256(data).hexdigest() == r["sha256"], k)
    for k, doi in ((CITATION, "10.15468/4njn8b"), (SPECIMEN, "10.15468/ly60bx")):
        check(gbif[k]["doi"] == doi and gbif[k]["license"].endswith("/by/4.0/legalcode"), k)
    excluded, = read(src["7287.tsv"])
    check((excluded["run_accession"], excluded["study_accession"], excluded["first_public"]) ==
          ("ERR14013576", "PRJEB49212", "2024-12-02"), "7287")
    return src, gbif


def terminals(path):
    # Only unordered leaves in this hash-locked archive. No branch or internal data.
    sets = []
    with tarfile.open(path, "r:gz") as tar:
        for entry in tar:
            if entry.isfile() and "._" not in entry.name and entry.name.endswith(
                (".tre", ".nwk", ".treefile", ".contree")
            ):
                s = re.sub(r"\[[^\]]*\]", "", tar.extractfile(entry).read().decode("utf-8-sig"))
                tags = re.findall(r"[(,]\s*([^\s:,()\[\];]+)", s)
                check(len(tags) == len(set(tags)) == 492, entry.name)
                sets.append(frozenset(tags))
    check(len(sets) == 8 and len(set(sets)) == 1, path)
    return sets[0]


def index(records, tag):
    mapped = defaultdict(set)
    for r in records:
        if r[tag]:
            mapped[r[tag]].add(r["run_accession"])
    return mapped


def baker(path):
    """Sample, collection number, barcode, ENA experiment and run only."""
    with ZipFile(path) as book:
        pool = ["".join(e.itertext()) for e in ET.fromstring(book.read("xl/sharedStrings.xml"))]
        sheet = ET.fromstring(book.read("xl/worksheets/sheet3.xml")).find("{*}sheetData")
        for row in sheet:
            d = {}
            for c in row.findall("{*}c"):
                key = c.get("r").rstrip("0123456789")
                val = c.findtext("{*}v")
                if key in "BPRTU" and len(key) == 1 and val:
                    d[key] = pool[int(val)] if c.get("t") == "s" else val
            if d.get("B", "").isdigit():
                d["alias"] = "PAFTOL_" + d["B"].zfill(6)
                d["row"] = row.get("r")
                yield d


def parse(label):
    check(label.endswith("_L001"), label)
    stem = label[:-5]
    if re.fullmatch("[0-9]{5}", stem):
        return "short", "PAFTOL_0" + stem
    if re.fullmatch("PAFTOL_0[0-9]{5}", stem):
        return "full", stem
    return "other", ""


def reference(catalog):
    k = [r for r in catalog if r[3] == "kew4" and re.fullmatch("ERR[0-9]+", r[10])]
    counts = Counter(r[10] for r in k)
    return ({r[10]: int(r[1][4:]) for r in k if counts[r[10]] == 1},
            {r[1]: r[10] for r in catalog if r[3] == "nuclear"})


def join(form, code, match, study, run, index_k, index_z):
    tip = index_k.get(run, "")
    sid = "s" + code[-5:]
    check(sid not in index_z or index_z[sid] == run, code)
    z = sid if sid in index_z else ""
    batch = ""
    if tip and z:
        if match == "run":
            batch = "run_alias"
        elif study in PRIOR_PROJECTS and form == "short":
            batch = "prior"
        else:
            batch = "expanded"
    return tip, z, batch


def encode(src, catalog):
    labels = terminals(src["4268317.tgz"])
    check(labels == terminals(src["6382185.tgz"]), "versions")
    ena = [r for r in read(src["PRJEB35285.tsv"]) if r["first_public"] <= CUTOFF]
    check(len(ena) == len(unique(ena, "run_accession")) == 2423, "ENA")
    single, = read(src["ena7105"])
    aliases = defaultdict(list)
    for e in ena:
        for code in {e["experiment_alias"], e["run_alias"]}:
            aliases[code].append(e)
    registered = index(ena, "sample_accession")
    vouchers = index(ena, "specimen_voucher")
    listed = defaultdict(list)
    for item in baker(src["baker.xlsx"]):
        listed[item["alias"]].append(item)
    k, z = reference(catalog)
    rows, matches, sources = [], {}, {}
    for t in sorted(labels):
        form, code = parse(t)
        if not code:
            rows.append([t, form] + [""] * 13 + ["unknown"])
            continue
        check(len(aliases[code]) == 1, code)
        e, = aliases[code]
        via = "+".join(key for key in ("experiment", "run") if e[key + "_alias"] == code)
        if via == "run":
            check(t == "07105_L001" and all(e[key] == v for key, v in single.items()), t)
        run, sample = e["run_accession"], e["sample_accession"]
        tip, sid, batch = join(form, code, via, e["study_accession"], run, k, z)
        same = vouchers.get(e["specimen_voucher"], set()) - {run}
        links = ",".join(sorted(same)) if e["specimen_voucher"] else "NA"
        other = registered[sample] - {run}
        s = {}
        if code in listed:
            s, = listed[code]
            if s.get("U"):
                check((s["T"], s["U"]) == (e["experiment_accession"], run), t)
        if batch:
            check(tip not in matches, tip)
            matches[tip] = (t, e, sid, batch)
        check(run not in sources, run)
        sources[run] = (t, s)
        rows.append([t, form, code, via, e["study_accession"], e["experiment_accession"],
                     sample, run, ",".join(sorted(other)), links, tip, sid, batch,
                     s.get("row", ""), s.get("U", ""), "unknown"])
    return rows, matches, sources


def early_registers(src, records, selected):
    focus = FOCUS["i10-n21038"][1] + FOCUS["i10-n21211"][1] + [7318]
    lines = {tip: [] for tip in focus}
    by_run = {v[2]: v for v in selected if v[0] in lines}
    mergers = []
    for version in VERSIONS:
        name = "sequence_manifest.txt"
        if version != "4.0":
            name = version + "_" + name
        for i, r in enumerate(read(src[name]), 2):
            entry = r["Sequence_ID"]
            for run in re.findall("ERR[0-9]+", entry):
                if run in by_run:
                    check(entry == run, run)
                    lines[by_run[run][0]].append(i)
                if version == "4.0" and run in records and run != entry:
                    mergers.append([records[run][0], run, i, entry, "unknown"])
    items = []
    for run, v in by_run.items():
        tip = v[0]
        terminal, d = records[run]
        check(d["U"] == run and d["P"] == v[7] and d.get("R", "") == v[8], run)
        check(len(lines[tip]) == 6 and lines[tip][-1] == v[3], run)
        items.append([tip, terminal, d["row"], run, v[7], v[8], *lines[tip]])
    return items, mergers


def z_table(src):
    with ZipFile(src["Figures_tables_files.zip"]) as files, ZipFile(
        io.BytesIO(files.read("Figures_tables_files/Supplementary_Tables.xlsx"))
    ) as book:
        pool = ["".join(e.itertext()) for e in ET.fromstring(book.read("xl/sharedStrings.xml"))]
        for _, row in ET.iterparse(book.open("xl/worksheets/sheet1.xml")):
            if row.tag.endswith("}row"):
                d = {}
                for cell in row.findall("{*}c"):
                    key = cell.get("r").rstrip("0123456789")
                    val = cell.findtext("{*}v")
                    if key in ("A", "J", "P", "Q", "U") and val:
                        d[key] = (pool[int(val)] if cell.get("t") == "s" else val).strip()
                if re.fullmatch("s[0-9]{5}", d.get("A", "")):
                    d["line"] = row.get("r")
                    yield d
                row.clear()


def specimens(src, gbif, matches):
    k = list(read(src["sequence_manifest.txt"]))
    v = list(read(src["specimen_manifest.txt"]))
    check([r["Species_name"] for r in k] == [r["Species_name"] for r in v], "row order")
    by_run = defaultdict(list)
    for j, item in enumerate(k):
        by_run[item["Sequence_ID"]].append(j)
    z = unique(list(z_table(src)), "A")
    k_count = Counter(u for n in k for u in re.findall("ERR[0-9]+", n["Sequence_ID"]))
    z_count = Counter(u for n in z.values() for u in re.findall("ERR[0-9]+", n.get("U", "")))
    cites = unique([r for r in gbif.values() if r.get("datasetKey") == CITATION], "occurrenceID")
    records = unique([r for r in gbif.values() if r.get("datasetKey") == SPECIMEN], "catalogNumber")
    focus = {i for _, tips in FOCUS.values() for i in tips} | EXTRA
    rows, positions = [], {}
    for tip, (t, e, sid, prior) in sorted(matches.items()):
        run = e["run_accession"]
        check(len(by_run[run]) == 1 and z[sid]["U"] == run, t)
        check(k_count[run] == z_count[run] == 1, t)
        positions[run] = (by_run[run][0] + 2, z[sid]["line"])
        if tip not in focus:
            continue
        j, c = by_run[run][0], cites[sid]
        b, u = v[j], z[sid]
        name, herb, no = c["scientificName"], c["institutionCode"], c["recordNumber"]
        cat = c.get("catalogNumber", "")
        seen = b["Specimen_ID"].strip("-")
        ena = e["specimen_voucher"]
        check(c["basisOfRecord"] == "MaterialCitation" and c["associatedSequences"].endswith("/" + run), t)
        check(name == b["Species_name"] == u["J"] and herb == b["Collection_ID"], t)
        check(u["P"].endswith(no) and b["Voucher_information"].strip().endswith(no), t)
        check(re.search(r"(?<!\d)" + re.escape(no + " (" + herb + ")") + r"(;|$)", ena), t)
        check(u["Q"] == herb + (f" ({cat})" if cat else ""), t)
        check(cat == seen or (tip == 6951 and not seen and cat == "UPCB 71749"), t)
        obj = records.get(cat, {})
        if obj:
            check(obj["basisOfRecord"] == "PreservedSpecimen" and obj["recordNumber"] == no, t)
            check(obj["institutionCode"] == herb and obj["occurrenceID"].endswith("/" + cat), t)
        rows.append([tip, t, run, j + 2, sid, u["line"], herb, no, seen, cat,
                     cat if cat and cat in ena else "", c["key"], name, obj.get("key", ""),
                     obj.get("scientificName", "")])
    check(len(rows) == len(cites) == 17 and sum(bool(r[13]) for r in rows) == len(records) == 9, "scope")
    return rows, positions


def ids(s):
    return set(map(int, filter(None, s.split(","))))


def coverage(root, matches):
    """Re-evaluate all original survey contexts, not just the previous positives."""
    survey = root / "study/holdout_survey"
    scope = unique(list(read(survey / "scope.tsv")), "test")
    original = unique([r for r in read(survey / "coverage.tsv") if r["source"] == "myr_code"], "test")
    prior = [r for r in read(survey / "presence.tsv.gz") if r["source"] == "myr_code"]
    old = {t for t, r in matches.items() if r["subset"] == "prior"}
    more = {t for t, r in matches.items() if r["subset"] in ("prior", "expanded")}
    check(len(prior) == 8 and all(ids(r["kew_tips"]) == old for r in prior), "old survey")
    check((len(old), len(more), set(matches) - more) == (285, 320, {7318}), "batches")
    fixed = [r for r in read(survey / "fixed.tsv") if r["source"] == "myr_code"]
    check({r["node"] for r in fixed} == FOCUS.keys(), "survey nodes")
    for r in fixed:
        tips = [int(r[q]) for q in ("x", "z", "y", "common_d")]
        check(FOCUS[r["node"]] == (r["branch"], tips), r["test"])
        check([matches[t]["run"] for t in tips] == [r[q + "_run"] for q in "xzyd"], r["test"])

    def data(name):
        return read(root / "study/g27/g25/inputs" / (name + ".tsv.gz"))

    domains = defaultdict(set)
    for r in data("matching"):
        domains[r["peer"], r["policy"]].add(int(r["left"]))
    nodes = {r["node"] for r in scope.values()}
    contexts = [r for r in data("contexts") if r["node"] in nodes]
    check(len(nodes) == 31 and len(scope) == 229 and unique(contexts, "test").keys() == scope.keys(), "scope")
    wanted = {r[f] for r in contexts for f in ("base", "a", "b")}
    matrix = unique([r for r in data("matrix") if r["test"] in wanted], "test")
    rows = []
    seen = set()
    cols = ("x", "z", "y", "da", "db", "common")
    fields = ("node", "origin", "branch", "policy", "test")
    for r in contexts:
        test = r["test"]
        key = [r[k] for k in fields]
        check(key == [scope[test][k] for k in fields], test)
        x, z, y = (ids(matrix[r["base"]][q]) for q in "xzy")
        ds = []
        for side in ("a", "b"):
            m = matrix[r[side]]
            check([ids(m[q]) for q in "xzy"] == [x, z, y], test)
            d = ids(m["d"])
            if m["mode"] == "exclude":
                d = domains[r["peer"], r["policy"]] - (d | x | z | y)
            else:
                check(m["mode"] == "include", test)
            ds.append(d)
        groups = (x, z, y, ds[0], ds[1], ds[0] & ds[1])
        check([len(g) for g in groups] == [int(scope[test][q]) for q in cols], test)
        if r["node"] in FOCUS and r["branch"] == FOCUS[r["node"]][0]:
            check(all(i in g & old for i, g in zip(FOCUS[r["node"]][1], (x, z, y, groups[5]))), test)
        previous = old
        for subset in (old, more, set(matches)):
            hits = [g & subset for g in groups]
            # Identical eight unordered sets, so each four-region hit occurs in every file.
            together = [8 if all(hits[:3]) and d else 0 for d in hits[3:]]
            if subset == old and any(hits[:2]):
                seen.add(test)
                prev = original[test]
                check(key == [prev[q] for q in fields] and int(prev["records"]) == 8, test)
                check([len(q) for q in hits] == [int(prev[q]) for q in cols], test)
                check(together == [int(prev["co_" + q]) for q in cols[3:]], test)
                check([str(min(v)) if v else "" for v in hits] == [prev["example_" + q] for q in cols], test)
            if any(hits[:2]):
                rows.append([*key, len(subset), *map(len, hits), *together,
                             *(",".join(map(str, sorted(v - previous))) for v in hits)])
            previous = subset
    check(seen == original.keys(), "old coverage")
    check(Counter(r[5] for r in rows) == {285: 20, 320: 20, 321: 20}, "coverage sizes")
    return sorted(rows)


def validate(root, catalog):
    data = list(read(HERE / "labels.tsv"))
    labels = unique(data, "terminal")
    check(len(labels) == 492 and all(v["author_merge"] == "unknown" for v in data), "Appendix S1")
    k, z = reference(catalog)
    check(k["ERR14013576"] == 7287, "7287")
    matches = {}
    registered = [r for r in data if r["run"]]
    check(len(registered) == 478 == len(unique(registered, "biosample")), "BioSamples")
    runs = unique(registered, "run")
    check(Counter(r["alias_match"] for r in registered) ==
          {"experiment+run": 476, "experiment": 1, "run": 1}, "ENA")
    check(Counter(r["form"] for r in data) == {"short": 418, "full": 60, "other": 14}, "form")
    for r in data:
        t = r["terminal"]
        form, code = parse(t)
        check((form, code) == (r["form"], r["alias"]), t)
        if not code:
            check(not any(r[key] for key in LABEL_COLUMNS.split()[3:-1]), t)
            continue
        tip, sid, batch = join(form, code, r["alias_match"], r["study"], r["run"], k, z)
        check((str(tip), sid, batch) == (r["kew"], r["z24"], r["subset"]), t)
        if r["baker_run"]:
            check(r["baker_run"] == r["run"] and r["baker_S2_row"].isdigit(), t)
        if batch:
            check(tip not in matches, tip)
            check(r["kew_row"].isdigit() and r["z24_row"].isdigit(), t)
            matches[tip] = r
        else:
            check(not (r["kew_row"] or r["z24_row"]), t)
    check(sum(bool(r["kew"]) for r in registered) == 401 and
          sum(bool(r["z24"]) for r in registered) == 342, "one-study hits")
    check(sum(bool(r["other_run"]) for r in registered) == 1 and
          sum(r["other_voucher_run"].startswith("ERR") for r in registered) == 9 and
          sum(r["other_voucher_run"] == "NA" for r in registered) == 5, "duplicates")
    check(sum(bool(r["baker_run"]) for r in registered) == 451 and
          sum(bool(r["baker_S2_row"]) for r in registered) == 452 and
          sum(bool(r["baker_run"]) for r in matches.values()) == 311, "Baker")
    check(7287 not in matches and matches[7318]["terminal"] == "07105_L001", "exceptions")
    focus = {i for _, tips in FOCUS.values() for i in tips} | EXTRA
    samples = {int(v["kew"]): v for v in read(HERE / "specimens.tsv")}
    check(samples.keys() == focus and len(samples) == 17, "focus")
    for tip, v in samples.items():
        r = matches[tip]
        check(all(v[q] == r[q] for q in ("terminal", "run", "z24", "kew_row", "z24_row")), tip)
        check(not r["other_run"] and not r["other_voucher_run"], tip)
    old = list(read(HERE / "history.tsv"))
    sample_set = set(FOCUS["i10-n21038"][1] + FOCUS["i10-n21211"][1] + [7318])
    check({int(r["kew"]) for r in old} == sample_set and len(old) == 9, "history")
    for v in old:
        tip = int(v["kew"])
        r = matches[tip]
        check(v["run"] == r["baker_run"] and v["terminal"] == r["terminal"] and
              v["baker_S2_row"] == r["baker_S2_row"] and v["k40"] == samples[tip]["kew_row"] and
              v["catalog"] == samples[tip]["kew_catalog"] and v["number"] == samples[tip]["number"], tip)
    merged = list(read(HERE / "other_study.tsv"))
    check(len(merged) == 12 and len({r["k40_row"] for r in merged}) == 10, "Kew combinations")
    combined = {r[10].replace(", ", "_") for r in catalog if r[3] == "kew4"}
    for v in merged:
        r = runs[v["run"]]
        check(v["k40_combination"] in combined, v["k40_combination"])
        check(not r["subset"] and r["terminal"] == v["terminal"] and v["author_merge"] == "unknown"
              and v["run"] in v["k40_combination"].split("_"), v["terminal"])
    return coverage(root, matches)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path("."))
    parser.add_argument("--sources", type=Path, nargs="+", action="extend")
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    check(args.sources or not args.write, "--write requires --sources")
    with gzip.open(args.root / "site/data/catalog.json.gz", "rt") as f:
        catalog = json.load(f)["rows"]
    if args.sources:
        src, gbif = verify(args.sources)
        labels, mapping, records = encode(src, catalog)
        selected, positions = specimens(src, gbif, mapping)
        for label in labels:
            label[-1:-1] = positions.get(label[7], ("", ""))
        historic, composite = early_registers(src, records, selected)
        report("labels.tsv", LABEL_COLUMNS, labels, args.write)
        report("specimens.tsv", SPECIMEN_COLUMNS, selected, args.write)
        report("history.tsv", "kew terminal baker_S2_row run number catalog k10 k11 k20 k21 k30 k40",
               historic, args.write)
        report("other_study.tsv", "terminal run k40_row k40_combination author_merge", composite, args.write)
    report("coverage.tsv", "node origin branch policy test batch x z y da db common co_da co_db co_common "
           "add_x add_z add_y add_da add_db add_common", validate(args.root, catalog), args.write)
    print("321 candidate codes. Author mergers not verified.")


if __name__ == "__main__":
    main()
