"""Audit G36 older Kew run identities. No locus trees or sequences."""

import argparse
import csv
import gzip
import io
import json
import re
from collections import Counter, defaultdict
from hashlib import sha256
from itertools import combinations, product
from math import prod
from pathlib import Path

OLD = ("1.1", "2.1")
RUN = r"[DES]RR[0-9]+"
TOKEN = re.compile(r"(?<![A-Za-z0-9])" + RUN + r"(?![A-Za-z0-9])")
ID = re.compile(f"{RUN}(?:_{RUN})*")
NOTES = "4a49e03c7572e5b4fe68bc6d62bc0f1aa6aaec1cd105e4319333a989b7a8a87c"


def check(value, why):
    if not value:
        raise ValueError(why)


def read(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8-sig", newline="") as stream:
        yield from csv.DictReader(stream, delimiter="\t")


def save(out, table, rows):
    with (
        (out / (table + ".tsv.gz")).open("wb") as raw,
        gzip.GzipFile(filename="", fileobj=raw, mode="wb", mtime=0) as gz,
        io.TextIOWrapper(gz, encoding="utf-8", newline="") as stream,
    ):
        writer = csv.DictWriter(stream, list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def values(text):
    return {int(s) for s in text.split(",") if s}


def csv_ids(data):
    return ",".join(map(str, sorted(data)))


def record(ident, repository, kind):
    ident = ident.strip()
    tokens = TOKEN.findall(ident)
    # The occupation count retains multiplicity, before eligibility or type checks.
    complete = repository == "INSDC" and kind == "Read" and bool(ID.fullmatch(ident))
    return {
        "identifier": ident,
        "repository": repository,
        "kind": kind,
        "tokens": tuple(tokens),
        "key": tuple(sorted(tokens)) if complete else (),
    }


def index(rows):
    uses = Counter(t for r in rows.values() for t in r["tokens"])
    owners = defaultdict(list)
    for i, r in rows.items():
        if r["key"]:
            owners[r["key"]].append(i)
    return uses, owners


def modern(study):
    """Recompute full-set pairing from all published 3.0 and 4.0 identifier rows."""
    registered = {3: {}, 4: {}}
    for r in read(study / "kew3_pair/audit.tsv.gz"):
        v, i = int(r["release"]), int(r["row"])
        check(i not in registered[v], "duplicate modern row")
        entry = record(r["identifier"], r["repository"], r["type"])
        entry.update(terminal=r["terminal"], left=r["left"], project=r["project"])
        registered[v][i] = entry
    counts, owners = {}, {}
    for v, rows in registered.items():
        check(set(rows) == set(range(1, {3: 10709, 4: 20485}[v] + 1)), "missing modern record")
        counts[v], owners[v] = index(rows)
    matched = {}
    for key in owners[3].keys() & owners[4].keys():
        if any(len(owners[v][key]) != 1 or any(counts[v][t] != 1 for t in key) for v in (3, 4)):
            continue
        i, j = owners[3][key][0], owners[4][key][0]
        a, b = registered[3][i], registered[4][j]
        if a["terminal"] == b["terminal"] == "unique" and b["project"] == "mapped":
            check(a["left"] == b["left"] and b["left"], "inconsistent published left key")
            matched[key] = (i, j, int(b["left"]))
    pairs = {}
    for r in read(study / "kew3_pair/pairs.tsv.gz"):
        key = tuple(r["runs"].split(","))
        check(
            key not in pairs and matched[key] == (int(r["k3_row"]), int(r["k4_row"]), int(r["left"])),
            "3.0/4.0 pairing differs",
        )
        pairs[key] = r
    check(
        matched.keys() == pairs.keys() and len({r["left"] for r in pairs.values()}) == 7239,
        "changed modern registration",
    )
    return pairs, counts, owners


def tips(data):
    # Consume only an unordered multiset of complete tip labels. Supported
    # archived trees have no quoting or comments. Never read a gene tree.
    text = data.decode("utf-8-sig")
    check("'" not in text and "[" not in text and text.count(";") == 1, "unsupported tip encoding")
    labels = sorted(h.strip() for h in re.findall(r"(?<=[(,])\s*([^():,;]+)", text))
    check(len(labels) == 1 + text.count(",") and all(labels), "incomplete tip inventory")
    return labels


def align(rows, labels):
    by = defaultdict(list)
    for i, r in rows.items():
        by[r["identifier"]].append(i)
    hits = defaultdict(list)
    failures = []
    copies = Counter()
    for label in labels:
        # Search all complete suffixes, including possible multi-run IDs.
        candidates = [i for j, c in enumerate(label) if c == "_" for i in by.get(label[j + 1 :], ())]
        h = sha256(label.encode("utf-8")).hexdigest()
        if len(candidates) != 1:
            copies[h] += 1
            failures.append({"leaf_sha256": h, "copy": copies[h], "rows": csv_ids(candidates)})
        for i in candidates:
            hits[i].append((label, len(candidates), h))
    return hits, failures


def evaluate(version, rows, labels, modern_data, corrected, pruned):
    pairs, counts, owners = modern_data
    uses, groups = index(rows)
    hits, failures = align(rows, labels)
    terminal_use = Counter(s for t in labels for s in TOKEN.findall(t))
    audit = []
    matched = []
    for i, r in rows.items():
        key = r["key"]
        tokens = r["tokens"]
        found = hits[i]
        terminal = (
            "missing"
            if not found
            else "unique"
            if len(found) == 1 and found[0][1] == 1
            else "ambiguous"
        )
        eligible = terminal == "unique"
        leaf = found[0][2] if eligible else ""
        relevant = bool(set(tokens) & corrected)
        excluded = version == "2.1" and bool(set(tokens) & pruned)
        if not key:
            status = "mixed" if tokens else "nonrun"
        elif len(groups[key]) != 1:
            status = "repeated_set"
        elif any(uses[t] != 1 for t in key):
            status = "token_reused"
        elif excluded:
            status = "pruned"
        elif not eligible:
            status = "terminal_" + terminal
        elif tuple(TOKEN.findall(found[0][0])) != tokens or any(terminal_use[t] != 1 for t in key):
            status = "terminal_run_conflict"
        elif key in pairs:
            status = "accepted"
            matched.append(
                {
                    "version": version,
                    "row": i,
                    **pairs[key],
                    "leaf_sha256": leaf,
                    "correction_list": int(relevant),
                }
            )
        elif any(key not in owners[v] and any(counts[v][t] for t in key) for v in (3, 4)):
            status = "partial"
        elif key not in owners[3] or key not in owners[4]:
            status = "absent"
        else:
            status = "not_registered"
        audit.append(
            {
                "version": version,
                "row": i,
                "identifier": r["identifier"],
                "repository": r["repository"],
                "kind": r["kind"],
                "runs": ",".join(key),
                "term_count": len(found),
                "terminal": terminal,
                "leaf_sha256": leaf,
                "duplicate_set": int(bool(key) and len(groups[key]) > 1),
                "reused": int(any(uses[t] > 1 for t in tokens)),
                "correction_list": int(relevant),
                "pruned_in_20": int(bool(set(tokens) & pruned)),
                "status": status,
                "paired_left": pairs[key]["left"] if key in pairs else "",
                "accepted_left": pairs[key]["left"] if status == "accepted" else "",
            }
        )
    check(len(matched) == len({r["left"] for r in matched}), "duplicate accepted material")
    info = {
        "rows": len(rows),
        "eligible_identifier": sum(bool(r["key"]) for r in rows.values()),
        "bundles": sum(len(r["key"]) > 1 for r in rows.values()),
        "tokens": sum(uses.values()),
        "distinct_tokens": len(uses),
        "embedded_rows": sum(
            len(re.findall(RUN, r["identifier"])) != len(r["tokens"]) for r in rows.values()
        ),
        "terminal": dict(Counter(r["terminal"] for r in audit)),
        "status": dict(Counter(r["status"] for r in audit)),
        "corrections_matched": sum(r["correction_list"] for r in matched),
    }
    return audit, matched, [{"version": version, **r} for r in failures], info


def coverage(study, panels, corrections):
    # Use only the frozen question IDs and registration, no group direction or support.
    with (study / "g34/results/queries.tsv").open() as stream:
        tests = {line.split("\t", 1)[0] for line in stream if not line.startswith("test\t")}
    check(len(tests) == 50, "G34 question list")
    records = []
    counts = defaultdict(Counter)
    four_versions = {}
    for r in read(study / "g33/inputs/matrix.tsv.gz"):
        if r["test"] not in tests:
            continue
        tests.remove(r["test"])
        x, z, y, d = (values(r[k]) for k in "xzyd")
        check(r["mode"] in ("include", "exclude"), "D selector")
        if r["mode"] == "exclude":
            d = panels["34"] - (x | z | y | d)
        groups = x, z, y, d
        check(
            sum(map(len, groups)) == len(x | z | y | d) and (x | z | y | d) <= panels["34"],
            "invalid G33 groups",
        )
        check(
            r["test"]
            == "g33-" + sha256("|".join(map(csv_ids, groups)).encode("ascii")).hexdigest()[:20],
            "ordered test signature",
        )
        for name, panel in panels.items():
            inside = [panel & group for group in groups]
            lens = list(map(len, inside))
            total = prod(lens)
            if name == "1234" and total:
                four_versions[r["test"]] = set(product(*inside))
            alt = prod(len((panel - corrections) & group) for group in groups)
            records.append(
                {
                    "versions": name,
                    "test": r["test"],
                    **dict(zip("xzyd", lens, strict=True)),
                    "potential": total,
                    "singletons": ",".join(
                        f"{key}={min(g)}" for key, g in zip("xzyd", inside, strict=True) if len(g) == 1
                    ),
                    "projected_sha256": sha256(
                        "|".join(map(csv_ids, inside)).encode("ascii")
                    ).hexdigest(),
                    "without_corrected": alt,
                }
            )
            counts[name].update(
                covered=int(total > 0),
                potential=total,
                covered_without_corrected=int(alt > 0),
                potential_without_corrected=alt,
            )
    check(not tests, "missing original question")
    for name, panel in panels.items():
        counts[name]["leaves"] = len(panel)
    shared = set().union(*four_versions.values())
    counts["1234"]["ordered_union"] = len(shared)
    counts["1234"]["unordered_union"] = len({tuple(sorted(q)) for q in shared})
    overlaps = [
        {"first": a, "second": b, "shared_choices": len(four_versions[a] & four_versions[b])}
        for a, b in combinations(sorted(four_versions), 2)
    ]
    return records, dict(counts), overlaps


def correction_rows(archive, pairs):
    raw = (archive / "k2.1-notes.txt").read_bytes()
    check(sha256(raw).hexdigest() == NOTES, "wrong release 2.1 notes")
    notes = raw.decode()
    revised = set(TOKEN.findall(notes.split("(2) The format")[0]))
    pruned = set(TOKEN.findall(notes.split("11 samples included")[1]))
    check(len(revised) == 41 and len(pruned) == 11 and not revised & pruned, "revision ID sets")
    rows = [
        {
            "runs": t,
            "action": "corrected" if t in revised else "pruned",
            "paired_left": pairs.get((t,), {}).get("left", ""),
        }
        for t in sorted(revised | pruned)
    ]
    return revised, pruned, rows


def diff(out, reference, current):
    """Optional second table with mandatory version/left and shared identity fields."""
    alt = {}
    for r in read(reference):
        key = r["version"], r["left"]
        check(key not in alt, "duplicate version/left in second table")
        alt[key] = r
    ours = {(r["version"], r["left"]): {k: str(v) for k, v in r.items()} for r in current}
    different = []
    for key in sorted(alt.keys() | ours.keys()):
        left, right = ours.get(key, {}), alt.get(key, {})
        columns = left.keys() & right.keys()
        bad = [k for k in columns if left[k] != right[k]]
        if bad or not columns:
            different.append(
                {
                    "version": key[0],
                    "left": key[1],
                    "fields": ",".join(sorted(bad))
                    if bad
                    else "only_other"
                    if not left
                    else "only_audit",
                }
            )
    if different:
        save(out, "differences", different)
    check(not different, "identity difference, see differences.tsv.gz")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path("."))
    parser.add_argument("--archive", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--compare", type=Path)
    args = parser.parse_args()
    study = args.root / "study"
    out = args.out
    out.mkdir(exist_ok=True, parents=True)
    modern_data = modern(study)
    pairs = modern_data[0]
    corrected, pruned, notes = correction_rows(args.archive, pairs)
    sources = {r["file"]: r["sha256"] for r in read(study / "hold34/sources.tsv")}
    prior = {
        r["source"][3:]: values(r["left"])
        for r in read(study / "hold34/matches.tsv.gz")
        if r["source"] in ("kew1.1", "kew2.1")
    }
    audit = []
    accepted = []
    unresolved = []
    stats = {}
    prior_diff = {}
    mask = {}
    for version in OLD:
        name = "k" + version
        manifest = args.archive / (name + "-sequence_manifest.txt")
        source = args.archive / (name + ".tree")
        for file in (manifest, source):
            check(sha256(file.read_bytes()).hexdigest() == sources[file.name], "wrong " + file.name)
        rows = {
            i: record(r["Sequence_ID"], r["Repository_name"], r["Sequence_type"])
            for i, r in enumerate(read(manifest), 1)
        }
        labels = tips(source.read_bytes())
        check(len(rows) == len(labels), "tip count")
        if version == "2.1":
            present = set(index(rows)[0])
            check(
                corrected <= present
                and not present & pruned
                and not {x for t in labels for x in TOKEN.findall(t)} & pruned,
                "inconsistent correction list",
            )
        all_rows, panel, invalid, stats[version] = evaluate(
            version, rows, labels, modern_data, corrected, pruned
        )
        audit.extend(all_rows)
        accepted.extend(panel)
        unresolved.extend(invalid)
        mask[version] = {int(r["left"]) for r in panel}
        prior_diff[version] = {
            "audit_only": sorted(mask[version] - prior[version]),
            "hold_only": sorted(prior[version] - mask[version]),
        }
    scope = {
        "34": {int(r["left"]) for r in pairs.values()},
        "134": mask["1.1"],
        "234": mask["2.1"],
        "1234": mask["1.1"] & mask["2.1"],
    }
    affected = {int(r["paired_left"]) for r in notes if r["action"] == "corrected" and r["paired_left"]}
    source_rows, areas, overlaps = coverage(study, scope, affected)
    for r in notes:
        for v in OLD:
            r["row_" + v] = csv_ids(
                i["row"] for i in audit if i["version"] == v and r["runs"] == i["runs"]
            )
    report = {
        "registrations": stats,
        "hold34_differences": prior_diff,
        "G34_visibility": areas,
        "first_only": sorted(mask["1.1"] - mask["2.1"]),
    }
    for title, data in (
        ("accepted", accepted),
        ("audit", audit),
        ("unresolved", unresolved),
        ("revisions", notes),
        ("coverage", source_rows),
        ("overlap", overlaps),
    ):
        save(out, title, data)
    (out / "summary.json").write_text(
        json.dumps(report, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    if args.compare:
        diff(out, args.compare, accepted)
    check(not any(items for d in prior_diff.values() for items in d.values()), "hold34 discrepancy")
    print("Exact identity matches agree with hold34. See summary.json for registration scope.")


if __name__ == "__main__":
    main()
