"""A closed, name-independent, replayable catalogue experiment (G20)."""
from collections import Counter
from pathlib import Path
from . import rows, tsv, ensure, dump, check_file, GEN, DATA
from .extent import _write
from .inferred import Inferred, numeric
from .registry import registered_inputs
from .registrations import DIR, PROFILES, Sources, VERSION, catalogue, normalized
from .vouchers import audit
from .materials import STUDIES

CASES = ("legacy","paftol","expanded","suppressed","legacy_masked","expanded_masked")
INPUTS = ("registrations.tsv.gz","sources.tsv","missing.txt","additional.tsv.gz",
          "additional-sources.tsv","additional-missing.txt","assemblies.tsv","assembly-queries.tsv",
          "unreturned-assemblies.txt","direct.tsv","direct-sources.tsv","direct-missing.txt")


def scrutinize(folder):
    report, table, checks = audit(folder)
    ids = {(r["study"],r["sample"]) for r in checks if r["status"]=="reciprocal" and r["criterion"]=="full"}
    runs = {r["run"] for r in table if (r["study"],r["sample"]) in ids}
    hidden = {(r["study"],r["sample"]) for r in table if r["run"] in runs}
    return report,table,checks,hidden


def projected(tree,metadata,ref,study,hide):
    from .compare import group_audit
    records = {k:r if (study,k) not in hide else {} for k,r in metadata[study].items()}
    for field in ("ref_order","ref_family"):
        for r in group_audit(tree,records,ref,field):
            yield dict(study=study,field_name=field,**r)


def overlay(views,hidden):
    from .names import Names
    from .reference import Reference
    ref = Reference()
    names = Names(ref,expanded=True)
    metadata = {}
    for s in ("kew4","nuclear"):
        p = DATA/"kew4" if s=="kew4" else GEN
        metadata[s] = {r["sample"]:names.classify(r) for r in rows(p/(s+"_samples.tsv.gz"))}
    for case, (study,tree) in views.items():
        before = projected(tree,metadata,ref,study,())
        after = projected(tree,metadata,ref,study,hidden)
        for a,b in zip(before,after,strict=True):
            if a!=b:
                yield dict(case=case,mask="no",**a)
                yield dict(case=case,mask="yes",**b)


def branch_results(base,folder,hidden):
    """Always compare G10 filtered peer projections on one unchanged numerical tree."""
    summary = {}
    results = {}
    crossings = []
    witnesses = []
    trees = {"published_"+s:(s,base[0][s]) for s in ("nuclear",)}
    peer_fields = ("nuclear","chen","onekp")
    for mode in CASES:
        masked = mode.endswith("_masked")
        spec = normalized(base,mode.removesuffix("_masked"),folder,hide=hidden if masked else ())
        g = Inferred(*spec)
        if mode=="legacy":
            g.verify()
        trees[mode] = ("kew4",g.tree)
        decisions = {r["node"]:r for r in g.decisions if r["local_gate"]}
        current = {k for k,r in decisions.items() if r["retained"]}
        ref = "legacy" if not masked else mode.removesuffix("_masked")
        if mode=="legacy":
            baseline = set(current)
        old = baseline if ref=="legacy" else {k for k,r in results[ref].items() if r["retained"]}
        report = dict(groups=len(current), compared=ref, added=len(current-old), removed=len(old-current),
                      disagreements={s:sum(r[s]=="conflict" for r in decisions.values()) for s in peer_fields},
                      decisions=dict(sorted(Counter(r["decision"] for r in decisions.values()).items())))
        summary[mode] = report
        results[mode] = decisions
        for r in g.crossings:
            crossings.append(dict(case=mode,**r))
        if mode in ("legacy","expanded"):
            for r in g.pairs:
                witnesses.append(dict(case=mode,**r))
    changes = []
    for k,old in results["legacy"].items():
        changed = False
        record = dict(id=old["id"],node=k,count=old["sample_count"],gate=old["local_gate"])
        for mode,table in results.items():
            r = table[k]
            ensure(all(r[f]==old[f] for f in ("id","sample_count","local_gate","q1","decisive","forced","gcf")),
                   "genetic observations differ across trials")
            record[mode] = r["decision"]
            for f in peer_fields:
                record[mode+"_"+f] = r[f]
                if r[f]!=old[f]:
                    changed = True
        if changed:
            changes.append(record)
    return summary,changes,crossings,witnesses,trees


def build(folder, out, progress=None):
    out.mkdir(exist_ok=True,parents=True)
    hashes = {name:check_file(folder/name) for name in INPUTS}
    stats,modifications,pairs,units = catalogue(folder)
    report = dict(release=VERSION, inputs=hashes,profiles=stats)
    report["conflicts"] = {mode:Sources.read(mode,folder).conflicts for mode in PROFILES[1:-1]}
    _write(out/"changes.tsv.gz",tsv(modifications))
    _write(out/"pairs.tsv.gz",tsv(pairs))
    _write(out/"partitions.tsv.gz",tsv(units))
    del modifications,pairs,units
    if progress:
        progress("pairs",stats["expanded"]["exact"]["units"])
    appraisal,evidence,links,hidden = scrutinize(folder)
    report["vouchers"] = appraisal
    report["hidden"] = [dict(study=s,sample=k) for s,k in sorted(hidden)]
    _write(out/"vouchers.tsv.gz",tsv(evidence))
    _write(out/"voucher-links.tsv.gz",tsv(links))
    del evidence,links
    stats,changes,crossings,witnesses,trees = branch_results(registered_inputs(numeric()),folder,hidden)
    report["screen"] = stats
    _write(out/"branches.tsv.gz",tsv(changes))
    _write(out/"crossings.tsv.gz",tsv(crossings))
    _write(out/"anchors.tsv.gz",tsv(witnesses))
    if progress:
        progress("screen",stats)
    labels = list(overlay(trees,hidden))
    _write(out/"labels.tsv.gz",tsv(labels))
    report["changed_labels"] = len(labels)//2
    with (out/"summary.json").open("x") as handle:
        handle.write(dump(report))
    return report
