"""G35. Project published GPWG III trees onto literal, unique study identifiers."""

import argparse
import re
from collections import Counter
from hashlib import sha256
from pathlib import Path
from zipfile import ZipFile

from . import ROOT
from .benchmark import deliver
from .quartet_rows import encode, leaves, parse_published, prune
from .systematics import check_file, dump, ensure, rows

HOME = ROOT / "study/g35"
SCOPE = ROOT / "study/grass_scope"
INPUTS = HOME / "inputs"
OUTPUT = HOME / "results"
VERSION = "g20261227.35"
PANELS = ("main", "strict", "reduced")
CODES = ("main", "strict_trimming", "no_shotgun")
SPLIT = {"4527", "5434", "5945", "5950"}
ARCHIVE = "10.5281/zenodo.13778480"
TABLE = "gpwgIII_samples_metadata_taxonomy.tsv"
TAG = re.compile(r"(Ang353_g[0-9]+(?:_[12]P)?)_dataset")
META = re.compile(r"(?<=\))'\[[^'\]]+\]'")
RUN = re.compile(r"(?<![a-zA-Z0-9])[ESD]RR[0-9]+(?![a-zA-Z0-9])")


def literal(name, tag):
    if name.startswith(tag + "__"):
        part = name[len(tag) + 2 :].split("___", 1)[0]
    else:
        part, suffix, more = name.partition("__" + tag)
        ensure(suffix and (not more or more.startswith("___")), "unrecognised gene label")
    owner = re.sub(r"\.(?:main|\d+)$", "", part).removesuffix(".")
    return owner, part == owner


def identities(path):
    pool = {r["runs"]: int(r["left"]) for r in rows(ROOT / "study/kew3_pair/pairs.tsv.gz")}
    raw = list(rows(path / TABLE))
    counts = Counter(r["analysis_ID"] for r in raw)
    uses = Counter(a for r in raw for a in RUN.findall(r["repo_accession"]))
    valid = {k for k, c in counts.items() if c == 1 and k not in ("", "NA")}
    concordance = {}
    for line in raw:
        code = line["analysis_ID"]
        run = line["repo_accession"].strip().removeprefix("INSDC: ")
        if (
            code in valid
            and run in pool
            and uses[run] == 1
            and line["repo_accession"].strip() == "INSDC: " + run
        ):
            concordance[code] = pool[run]
    ensure(
        len(pool) == 7239 and len(concordance) == len(set(concordance.values())) == 442,
        "material overlap",
    )
    return valid, concordance


def produce(path, out=INPUTS, verify=True, scope=SCOPE):
    names = [f"gene_trees_dataset{i}_{name}_final.zip" for i, name in enumerate(CODES, 1)]
    source = {r["file"]: r["sha256"] for r in rows(scope / "sources.tsv")}
    required = [TABLE, "astralpro_trees.zip", *names]
    for name in required:
        ensure(check_file(path / name) == source[name], "unexpected archive " + name)
    valid, cross = identities(path)
    roster = {int(r["left"]): r for r in rows(ROOT / "study/kew3_pair/pairs.tsv.gz")}
    labels = list(rows(path / TABLE))
    materials = []
    for pair in rows(scope / "pairs.tsv"):
        n = int(pair["left"])
        r = labels[int(pair["gp_line"]) - 2]
        k = roster[n]
        ensure(
            n == cross.get(r["analysis_ID"])
            and k["runs"] == pair["run"]
            and r["repo_accession"].strip() == "INSDC: " + k["runs"],
            "ambiguous source material",
        )
        materials.append(
            dict(
                left=n,
                run=k["runs"],
                record=k["record"],
                sample=k["sample"],
                gp_line=pair["gp_line"],
                analysis_id=r["analysis_ID"],
                original=r["species_orig"],
                accepted=r["acc_species"],
                removed=r["removed_nuclear"],
                **{p: pair[f"s{i}"] for i, p in enumerate(PANELS, 1)},
            )
        )
    ensure(
        len(materials) == len(cross) and {r["left"] for r in materials} == set(cross.values()),
        "wrong material table",
    )
    output = []
    inventory = []
    species = {}
    with ZipFile(path / required[1]) as archive:
        for name in archive.namelist():
            if name.endswith(".astralpro"):
                number = int(re.search(r"dataset([123])_", name)[1])
                species[number] = name, archive.read(name)
    ensure(len(species) == 3, "three summary trees required")
    for number, (panel, file, n) in enumerate(zip(PANELS, names, (331, 315, 331), strict=True), 1):
        item, raw = species[number]
        text = META.sub("", raw.decode("utf-8"))
        ensure("'" not in text, "unrecognised tree annotation")
        tree, all_names, _ = parse_published(text)
        ensure(all_names <= valid, "unknown summary terminal")
        selected = {k: cross[k] for k in all_names & cross.keys()}
        ensure(len(selected) == (428 if number == 3 else 429), "summary tree complement")

        def emit(gene, filename, original, topology, chosen, repeated=(), variant=(), *, panel=panel):
            result = prune(topology, chosen)
            keep = leaves(result)
            ensure(keep == set(chosen.values()) and len(keep) == len(chosen) > 1, "tip projection")
            string = encode(result)
            output.append({"panel": panel, "gene": gene, "tree": string})
            inventory.append(
                {
                    "panel": panel,
                    "gene": gene,
                    "member": filename,
                    "sha256": sha256(original).hexdigest(),
                    "projected_sha256": sha256(string.encode()).hexdigest(),
                    "used": len(keep),
                    "repeated": ",".join(map(str, sorted(repeated))),
                    "variant": ",".join(map(str, sorted(variant))),
                }
            )

        emit("species", item, raw, tree, selected)
        numbered = set()
        with ZipFile(path / file) as z:
            for member in sorted(z.namelist()):
                if member.endswith("/"):
                    continue
                tag = TAG.search(member)[1]
                gene = tag.removeprefix("Ang353_g")
                number_only = gene.split("_")[0]
                ensure(
                    gene not in numbered
                    and member.endswith(".raxml.support")
                    and ("_" in gene) == (number_only in SPLIT),
                    "unexpected locus or duplicate tree",
                )
                numbered.add(gene)
                original = z.read(member)
                topology, tips, _ = parse_published(original.decode("utf-8"))
                owners = {key: literal(key, tag) for key in tips}
                copies = Counter(parent for parent, _ in owners.values())
                ensure(copies.keys() <= all_names, "foreign gene terminal")
                chosen = {
                    key: cross[parent]
                    for key, (parent, exact) in owners.items()
                    if exact and parent in cross and copies[parent] == 1
                }
                repeat = {cross[k] for k in copies.keys() & cross.keys() if copies[k] > 1}
                variants = (
                    {cross[k] for k in copies.keys() & cross.keys()} - repeat - set(chosen.values())
                )
                emit(gene, member, original, topology, chosen, repeat, variants)
        ensure(
            len(numbered) == n and all(g + "_" + s in numbered for g in SPLIT for s in ("1P", "2P")),
            "missing locus tree",
        )
    meta = {
        "version": VERSION,
        "archive": ARCHIVE,
        "authors": "Grass Phylogeny Working Group III",
        "license": "CC BY 4.0",
        "transformation": "Unique matched tips, original forks, lengths and labels removed.",
        "source": {k: source[k] for k in required},
        "rows": len(output),
    }
    return deliver(
        out,
        {"source.json": dump(meta), "trees": output, "inventory": inventory, "materials": materials},
        verify,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("--out", type=Path, help="New directory. Omit to check the frozen inputs.")
    args = parser.parse_args()
    print(produce(args.archive, args.out or INPUTS, not args.out))
