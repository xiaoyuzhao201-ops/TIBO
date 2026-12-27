"""Optional r20261226.20 checks. No TIBO package or imported state matrix required."""

import gzip
import json
from hashlib import sha256

from check import BLOCK, CANONICAL, FOCUS, HISTORY, NINE, index, parse, test, tree


def unique(pairs):
    d = dict(pairs)
    test(len(d) == len(pairs), "duplicate JSON key")
    return d


def verify(base, rec, anchors, groups, results, sources):
    raw = gzip.decompress((base / "data/history" / (HISTORY + ".tel.json.gz")).read_bytes())
    d = json.loads(raw, object_pairs_hook=unique)
    canonical = json.dumps(
        d, sort_keys=True, ensure_ascii=False, separators=(",", ":"), allow_nan=False
    ).encode()
    test(
        (d["tel"], d["release"], sha256(canonical).hexdigest()) == ("0.15.0", HISTORY, CANONICAL),
        "legacy release",
    )
    objects = {k: index(v) for k, v in d.items() if isinstance(v, list)}
    evidence, src = objects["evidence"], objects["sources"]

    def owner(collection, key, ev, source):
        record = objects[collection][key]
        link = evidence[ev]
        test(
            ev in record["evidence"]
            and link["source"] == source
            and link["stance"] == "support"
            and src[source]["version"],
            key,
        )
        print(HISTORY, collection, key, ev, link["stance"], source, src[source]["version"], sep="\t")
        return record

    def attachment(row, role):
        label = row[role + "File"]
        packed = (base / label).read_bytes()
        test(sha256(packed).hexdigest() == row[role + "Digest"], ("archive", label))
        raw = gzip.decompress(packed)
        if row["id"] in ("bounds.g7", "gen.jointfit10", "gen.extended10"):
            s = sources[label]
            test(
                sha256(raw).hexdigest() == s["sha256"] and len(raw) == int(s["bytes"]),
                ("registry source", label),
            )
        return parse(raw)

    def genealogy(key, ev, source):
        row = owner("genealogies", key, ev, source)
        root, desc, data = tree(attachment(row, "tree"))
        test(row["sampleCount"] == len(desc[root]) and row["nodeCount"] == len(data), key)
        return root, desc, data

    bounds = owner("extents", "bounds.g7", "ev.g8", "tibo.extent")
    reg = index(attachment(bounds, "registry"), "record")
    test(reg.keys() == rec.keys() and len(reg) == bounds["recordCount"], "roster coverage")
    for k, r in rec.items():
        old = reg[k]
        test(
            (old["genealogy"], old["sample"], old["unit"]) == ("gen." + r["study"], r["sample"], r["previous"]),
            k,
        )

    fit = owner("inferences", "fit.g10", "ev.g10", "tibo.inferred")
    test(fit["screened"] == "gen.inferred", "inference")
    root, desc, data = genealogy(fit["screened"], "ev.g10", "tibo.inferred")
    test(desc[root] == anchors, "fixed Kew domain")
    for check in ("restored", "blocked", "scope"):
        item = results[check]
        target = item["target"]
        test(data[target]["source"] == item["source"], "anchor origin")
        test(
            desc[target] == (groups[FOCUS] & anchors if check == "scope" else set(item["anchors"])),
            "anchor leaves",
        )

    spec = owner("spectra", "spectrum.g10", "ev.marine", "tibo.spectra")
    test(
        spec["extent"] == bounds["id"] and spec["group"] == FOCUS and spec["assembly"] == "assembly.g10",
        "historical focus",
    )
    assembly = owner("assemblies", spec["assembly"], "ev.jointfit", "tibo.assembly")
    domains = owner("extensions", "domains.g10", "ev.domains10", "tibo.domains10")
    test(
        assembly["domains"] == domains["id"]
        and assembly["consensus"] == "gen.jointfit10"
        and domains["consensus"] == "gen.extended10",
        "tree role",
    )
    for obj, ev, source, checks in (
        (assembly, "ev.jointfit", "tibo.assembly", (NINE, FOCUS)),
        (domains, "ev.domains10", "tibo.domains10", (BLOCK,)),
    ):
        root, desc, data = genealogy(obj["consensus"], ev, source)
        test(desc[root] == {r["unit"] for r in reg.values()}, "unit domain")
        for i in checks:
            test(groups[i] == {k for k, r in reg.items() if r["unit"] in desc[i]}, i)
    root, desc, _ = genealogy("gen.onekp", "ev.onekp", "kp19")
    test(desc[root] == {r["sample"] for r in rec.values() if r["study"] == "onekp"}, "OneKP scope")
    print(HISTORY, "verified. Canonical TEL, evidence and sources, 5 original files, 3 public registry links.")
