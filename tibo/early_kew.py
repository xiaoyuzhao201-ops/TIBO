"""On released Kew trees, keep the original topology connecting the registered run identifiers."""

import argparse
import gzip
import re
from collections import Counter
from hashlib import sha256
from pathlib import Path

from . import ROOT
from .benchmark import deliver
from .kew3 import catalog, kew4, release_rows
from .quartet_rows import encode, integers, leaves, parse_published, prune
from .systematics import check_file, dump, ensure, rows

HOME = ROOT / "study/g36"
INPUTS = HOME / "inputs"
ARCHIVE = HOME / "originals.tsv"
ROSTER = ROOT / "study/older_kew/identity/accepted.tsv.gz"
VERSIONS = ("1.1", "2.1", "3.0", "4.0")
GENES = [g for _, g in catalog()[1:]]
ARCHIVE_DIGEST = "f9183dd06d52a1bde9e53e9a9a07dc369f74e44b1b3a6d226d4c28bbb8047b1e"
ROSTER_DIGEST = "c9dc43e370d0064ae5f152a15b51d5b3c076415e94cce3f49122ecda1fcf4c49"
RUN = re.compile(r"(?<![A-Za-z0-9])[DES]RR[0-9]+(?![A-Za-z0-9])")
LABEL = re.compile(r"""(?<=[(,])[^\s:(),;\[\]'"]+""")
TEMPLATE = "https://sftp.kew.org/pub/paftol/releases/{}/tree/gene/{}.tree"


def signature(tips):
    return sha256(",".join(map(str, sorted(tips))).encode()).hexdigest()


def originals():
    ensure(check_file(ARCHIVE) == ARCHIVE_DIGEST, "unexpected early source manifest")
    files = {}
    for r in rows(ARCHIVE):
        ident = r["release"], r["gene"]
        ensure(
            ident[0] in VERSIONS[:2]
            and ident[1] in GENES
            and ident not in files
            and r["url"] == TEMPLATE.format(*ident),
            "unknown historical file",
        )
        files[ident] = r
    ensure(Counter(k[0] for k in files) == {"1.1": 347, "2.1": 351}, "absent releases")
    return files


def registered():
    ensure(
        sha256(gzip.decompress(ROSTER.read_bytes())).hexdigest() == ROSTER_DIGEST, "wrong registration"
    )
    old = {v: {} for v in VERSIONS[:2]}
    for r in rows(ROSTER):
        v, run = r["version"], r["runs"]
        ensure(v in old and RUN.fullmatch(run) and run not in old[v], "unregistered duplicate")
        old[v][run] = int(r["left"]), r["leaf_sha256"]
    ensure(
        [len({i for i, _ in pool.values()}) for pool in old.values()] == [1565, 6099],
        "wrong old leaf set",
    )
    return old


def map_old(raw, roster):
    """Keep label multiplicity until exclusion, then parse the original forks.

    Parsing tagged occurrences avoids treating duplicated labels as distinct
    observations. Only full singleton matches survive, even if two copies
    happen to have the same name.
    """
    text = raw.decode("utf-8-sig")
    tips = LABEL.findall(text)
    ensure(len(tips) == text.count(",") + 1, "incomplete historical terminal inventory")
    tokens = [RUN.findall(k) for k in tips]
    occupancy = Counter(t for ts in tokens for t in ts)
    mapping = {}
    renamed = []
    for i, (name, ts) in enumerate(zip(tips, tokens, strict=True), 1):
        if len(ts) != 1:
            continue
        run = ts[0]
        if run not in roster or occupancy[run] != 1 or not name.endswith("_" + run):
            continue
        k, label = roster[run]
        mapping[str(i)] = k
        if sha256(name.encode()).hexdigest() != label:
            renamed.append(k)
    labels = iter(str(i) for i in range(1, len(tips) + 1))
    numeric = LABEL.sub(lambda _m: next(labels), text)
    tree, all_tips, _ = parse_published(numeric)
    ensure(
        len(all_tips) == len(tips) and len(set(mapping.values())) == len(mapping),
        "duplicate chosen tip",
    )
    return prune(tree, mapping), len(tips), renamed


def project(directory, data, out=INPUTS, verify=True):
    early = registered()
    source = originals()
    paired = list(rows(ROOT / "study/kew3_pair/pairs.tsv.gz"))
    labels = {
        v: {str(r[col]).encode(): int(r["left"]) for r in paired}
        for v, col in (("3.0", "k3_row"), ("4.0", "left"))
    }
    ensure(len(paired) == len(labels["3.0"]) == len(labels["4.0"]) == 7239, "wrong Kew pair count")
    late = {
        "3.0": {g: t for i, g, t in release_rows(ROOT / "study/kew3/numeric") if i},
        "4.0": kew4(data),
    }
    tables = []
    checks = []
    seen = {v: set() for v in VERSIONS}
    for gene in GENES:
        for version in VERSIONS:
            missing = False
            renamed = []
            if version in late:
                raw = late[version][gene]
                tree = integers(raw, labels[version])
                count = raw.count(b",") + 1
            elif (version, gene) in source:
                r = source[version, gene]
                path = directory / (version + "-" + gene + ".tree")
                raw = path.read_bytes()
                ensure(
                    len(raw) == int(r["bytes"]) and sha256(raw).hexdigest() == r["sha256"],
                    "changed source " + path.name,
                )
                tree, count, renamed = map_old(raw, early[version])
            else:
                missing = True
                tree, count, raw = None, None, None
            tips = leaves(tree)
            # In release 1.1, locus 6514 has an actual file but no eligible tip.
            ensure((not missing or not tips) and len(tips) != 1, "impossible projected tree")
            seen[version].update(tips)
            body = encode(tree)
            tables.append({"version": version, "gene": gene, "tree": body})
            checks.append(
                {
                    "version": version,
                    "gene": gene,
                    "missing_file": int(missing),
                    "original_sha256": sha256(raw).hexdigest() if raw else "",
                    "original_tips": count if count is not None else "",
                    "used": len(tips),
                    "difference": ",".join(map(str, sorted(renamed))),
                    "left_sha256": signature(tips),
                    "numeric_sha256": sha256(body.encode("ascii")).hexdigest(),
                }
            )
        if len(tables) % 200 == 0:
            print(gene, len(tables) // 4, flush=True)
    notes = {
        "source": "Kew Tree of Life Explorer · Board of Trustees of the Royal Botanic Gardens, Kew",
        "versions": list(VERSIONS),
        "citation": "10.1093/sysbio/syab035",
        "license": "CC BY 4.0",
        "early_raw": ARCHIVE_DIGEST,
        "early_accepted": ROSTER_DIGEST,
        "later": "The full pre-projection SHA-256 for 3.0 and 4.0 refers to their released numeric Newick strings without a newline.",
        "transformation": "Unique exact terminal identifiers. Numeric G10 left coordinates only. Internal labels and lengths discarded, original multifurcations retained.",
        "files": {v: sum(not r["missing_file"] for r in checks if r["version"] == v) for v in VERSIONS},
        "occurrences": {v: sum(r["used"] for r in checks if r["version"] == v) for v in VERSIONS},
        "measured": {v: len(seen[v]) for v in VERSIONS},
        "empty_actual": [
            [r["version"], r["gene"]] for r in checks if not r["missing_file"] and r["used"] == 0
        ],
        "no_projectable_locus": {
            v: sorted({n for n, _ in early[v].values()} - seen[v]) for v in VERSIONS[:2]
        },
    }
    return deliver(out, {"trees": tables, "ledger": checks, "source.json": dump(notes)}, verify)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path, help="1.1-4471.tree etc., as in originals.tsv")
    parser.add_argument(
        "--kew4", type=Path, required=True, help="G24 numerical tree bundle data directory"
    )
    parser.add_argument("--out", type=Path, help="Generate files in a fresh directory")
    options = parser.parse_args()
    print(project(options.archive, options.kew4, options.out or INPUTS, options.out is None))
