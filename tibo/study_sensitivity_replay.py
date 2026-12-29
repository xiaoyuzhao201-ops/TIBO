"""Reconstruct six sets of G41 results from the same G40 keys and replay the whole-layer solver."""

from collections import defaultdict
from hashlib import sha256
from itertools import groupby
from operator import itemgetter

from .boundary_input import FOCUS, LAYERS, Design
from .boundary_logic import Framework
from .boundary_results import FIELDS, crosscheck, emit_layer
from .registry import Registration
from .sensitivity_read import apply_delta
from .sensitivity_results import DIFF, PANELS, STRATEGIES, TAGS
from .study_constraints_replay import Groups, Journal, formatted
from .study_followup_decisions import agrees, index
from .study_sensitivity_grades import requirements, score
from .study_sensitivity_joint import derive
from .study_sensitivity_views import activate, compare, membership_tree, views
from .validate import loads, require


def hashes(files, metadata):
    """The alternate solver's separately produced ledgers refer to uncompressed canonical bytes."""
    header = files.load("g41.results.persistence")
    require(header == files.load("g41.constraints.summary"), "G41 persistence comparison")
    for entry in files.read("g41.constraints.manifest"):
        role = "g41.constraints." + entry["file"].split(".")[0]
        data = files.load(role)
        agrees(entry, rows=data.count(b"\n") - 1, sha256=files.scans[role])
    for panel in PANELS:
        prefix = "g41.constraints." + panel + "."
        verify = metadata[panel]["verified"]
        for r in files.read(prefix + "manifest"):
            key = r["file"].split(".")[0]
            if key in ("base", "inputs", "meeting", "summary", "conflicts"):
                body = files.load(prefix + key)
                agrees(r, sha256=files.scans[prefix + key], rows=body.count(b"\n") - 1)
            if key not in ("base", "inputs", "meeting"):
                name = key + ".tsv" + ("" if key in ("summary", "conflicts") else ".gz")
                agrees(r, **verify[name])
                require(
                    verify[name]["sha256"] == metadata[panel]["digests"][name], "G41 solver digest"
                )
    for key in ("cross", "deferred", "movements", "new", "paths", "summary"):
        fields = FIELDS[key].split()
        digests = {p: sha256(formatted(fields)) for p in PANELS}
        for r in files.read("g41.results." + key):
            panel = r.pop("panel")
            require(list(r) == fields, "G41 result columns " + key)
            digests[panel].update(formatted(r.values()))
        name = key + ".tsv" + (".gz" if key in ("cross", "movements", "new") else "")
        require(
            all(d.hexdigest() == metadata[p]["digests"][name] for p, d in digests.items()),
            "G41 result " + key,
        )


def restored(files, name, select=PANELS, only=None):
    """Apply lossless edits within one fixed layer and rule, retaining unknown or deleted rows."""
    fields = FIELDS[name].split()
    patches = defaultdict(list)
    for r in files.read("g41.results." + name):
        p = r.pop("panel")
        op = r.pop("operation")
        tag = r["layer"], r["policy"]
        require(list(r) == fields and p in PANELS[1:] and tag in TAGS, "wrong G41 delta scope")
        if p in select and (only is None or only == tag):
            patches[p, tag].append((op, tuple(r.values())))
    seen = set()
    for tag, values in groupby(files.read("g40.results." + name), itemgetter("layer", "policy")):
        if tag not in TAGS or (only is not None and only != tag):
            continue
        require(tag not in seen, "G40 base is not grouped")
        seen.add(tag)
        base = [tuple(r[k] for k in fields) for r in values]
        for panel in select:
            table = apply_delta(base, patches.pop((panel, tag), ()), DIFF[name])
            yield panel, tag, table
            del table
        del base
    require(not patches, "G41 edits without a feasible G40 base")


def restore_tables(files, metadata, design):
    """Verify every recovered logical table, including trees omitted from the physical deltas."""
    focus = index(files, "g41.constraints.focus", "panel", "layer", "policy")
    active = {}
    for name in DIFF:
        fields = FIELDS[name].split()
        header = formatted(fields)
        full = {p: sha256(header) for p in PANELS}
        for p, tag, table in restored(files, name):
            ordered = sorted(table)
            for k in ordered:
                row = table[k]
                full[p].update(formatted(row))
                if name in ("members", "marginals") and k[2] == FOCUS:
                    ref = focus[p, *tag]
                    data = dict(zip(fields, row, strict=True))
                    if name == "members":
                        agrees(
                            ref, **{q: data[q] for q in ("low", "high", "min_units", "max_units")}
                        )
                    else:
                        agrees(
                            ref,
                            ways=data["ways_after"],
                            original_362=int(data["fixed_extra_in"] == "0"),
                        )
                if name == "trees" and p != "g40" and row[5]:
                    activate(active, dict(zip(fields, row, strict=True)), p, *tag)
        require(
            all(d.hexdigest() == metadata[p]["digests"][name + ".tsv.gz"] for p, d in full.items()),
            "G41 delta does not reconstruct " + name,
        )
    table = views(design, active)
    reg = Registration("scoped", files.read("tel16.records"))
    for panel in PANELS[1:]:
        digest = sha256(formatted(FIELDS["trees"].split()))
        for layer, policy in TAGS:
            if focus[panel, layer, policy]["feasible"] == "0":
                continue
            tree = membership_tree(table, reg, design.known, layer, panel + "." + policy)
            for r in sorted(tree, key=itemgetter("id")):
                digest.update(
                    formatted(
                        (layer, policy, r["id"], r["parent"], r["sample"], r["source"], r["target"])
                    )
                )
        require(
            digest.hexdigest() == metadata[panel]["digests"]["trees.tsv.gz"],
            "G41 activated memberships did not reproduce every edge",
        )
    return table


def verify_journal(journal, meta, cross):
    require(
        meta["cross"] == cross and meta["rows"] == dict(journal.sizes),
        "G41 regenerated row counts or cross-layer results",
    )
    verify = meta["digests"]
    for key, item in journal.data.items():
        file = key + ".tsv"
        if file not in verify:
            file += ".gz"
        require(item.hexdigest() == verify[file], "G41 full reconstruction " + key)


def replay(doc, files):
    design = Design(read=files.read)
    score(files, design)
    metadata = loads(files.load("g41.results.metadata").decode())["panels"]
    hashes(files, metadata)
    grouped = Groups(design, doc, "ev16.g41")
    journals = {p: Journal() for p in PANELS}
    by_panel = {p: defaultdict(dict) for p in PANELS}
    out = defaultdict(list)
    for layer in LAYERS:
        frame = Framework(grouped, layer)
        original = {
            r["id"]: tuple(r[k] for k in ("parent", "sample", "source", "target"))
            for r in files.read("g37.results.whole_" + layer)
        }
        all_results = defaultdict(dict)
        for panel in PANELS:
            journal = journals[panel]
            for node, c in sorted(design.claims[layer].items()):
                journal.append("targets", layer, node, c.target, c.status, int(c.kept))
            body = requirements(files, panel)
            for policy, result in frame.analyses(body[layer], STRATEGIES):
                unique = emit_layer(frame, policy, result, journal, original)
                if unique is not None:
                    by_panel[panel][policy][layer] = unique
                all_results[policy][panel] = result
            del body
        grouped.evidence = "ev16.g41joint"
        for policy in STRATEGIES:
            derive(frame, policy, all_results[policy], out)
        grouped.evidence = "ev16.g41"
        del frame, all_results
    for panel, entries in by_panel.items():
        journal = journals[panel]
        cross = {k: crosscheck(design, k, entries[k], journal) for k in STRATEGIES}
        verify_journal(journal, metadata[panel], cross)
    by_panel.clear()
    out["views"] = restore_tables(files, metadata, grouped)
    out.update(compare(files, grouped))
    return out
