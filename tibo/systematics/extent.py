"""All nuclear publication occurrences, with uncertainty retained across eight profiles.

Every matched sample is a unit for a conditional tree. Permanent record
identifiers allow us to compare extents even when matching rules differ.
No taxon label or rank is needed to reproduce either result.
"""
from collections import Counter, defaultdict
from gzip import GzipFile
from pathlib import Path

from . import DATA, dump, ensure, rows, tsv
from .bounds import bounds
from .common import strict
from .compare import signature
from .synthesis import MODES, STUDIES, identifiers, profile, source_trees
from .tree import Index


DIR = DATA / "extent"
VERSION = "g20261226.8"
CONDITIONS = tuple(prefix + "_" + m for prefix in ("prior", "simultaneous") for m in MODES)
SCOPES = CONDITIONS + ("all",)
OUTPUTS = ("bounds.tsv.gz", "units.tsv.gz", "hierarchy.tsv.gz", "summary.json", "roster.tsv.gz")


def _write(path, body):
    with path.open("xb") as f, GzipFile(fileobj=f, filename="", mode="wb", compresslevel=6, mtime=0) as z:
        z.write(body.encode("utf-8"))


def _clades(witness, p, records):
    """Proper, non-singleton clades on the full universe, in occurrence coordinates."""
    tree, _, _ = strict(p, witness)
    return {frozenset(u for tip in tree.descendants(k) for u in records[tip])
            for k in tree.pre if k != tree.root and tree.children[k]}


def _joint(ids, by_rule, groups):
    """Map both unit partitions to their common refinement and keep all shared clades."""
    register = {v: (s, k) for s in STUDIES for k, v in ids[s].items()}
    ensure(len(register) == sum(map(len, ids.values())), "record collision")
    partitions = defaultdict(list)
    for m in sorted(register):
        partitions[by_rule["exact"][m], by_rule["overlap"][m]].append(m)
    code = {}
    units = []
    for (exact, overlap), labels in partitions.items():
        u = "tbu" + signature(labels)
        sources = dict(register[m] for m in labels)
        ensure(len(sources) == len(labels), "non-injective stable unit")
        units.append(dict(sample=u, exact=exact, overlap=overlap, materials=",".join(labels),
                          **{s: sources.get(s, "") for s in STUDIES}))
        for m in labels:
            code[m] = u
    ensure(len(set(code.values())) == len(units), "unit collision")
    # Membership hashes of full record sets. Every included cluster was
    # genuine and nontrivial on BOTH original unit partitions.
    sizes = Counter(code.values())
    parents = dict.fromkeys(sizes, "")
    records = []
    sets = groups | {frozenset(register)}
    for group in sorted(sets, key=lambda g: (-len(g), min(g))):
        k = "tbg" + signature(group)
        items = {code[m] for m in group}
        ensure(len(items) > 1 and sum(sizes[u] for u in items) == len(group), "split record unit")
        ancestor = {parents[u] for u in items}
        ensure(len(ancestor) == 1, "nonlaminar common groups")
        records.append(dict(id=k, parent=ancestor.pop(), sample="", units=len(items), occurrences=len(group)))
        for u in items:
            parents[u] = k
    records.extend(dict(id=u, parent=parents[u], sample=u, units=1, occurrences=sizes[u])
                   for u in sorted(parents))
    tree = Index(records)
    return units, tree


def roster(ids, units):
    assignment = {r["sample"]: r for r in units}
    for s in STUDIES:
        by = {r[s]: u for u, r in assignment.items() if r[s]}
        ensure(by.keys() == ids[s].keys(), "missing occurrence")
        for k, m in sorted(ids[s].items(), key=lambda item:item[1]):
            ensure(m in assignment[by[k]]["materials"].split(","), "occurrence membership")
            yield dict(record=m, genealogy="gen."+s, sample=k, unit=by[k], focal=m if s=="kew4" else "")


def _material_view(p, kw, records, tree):
    witness = Index(p.build())
    p.verify(witness)
    targets = {k: frozenset(kw[s] for s in tree.descendants(k)) for k in tree.pre}
    limits = bounds(p, witness, targets)
    fixed = set(kw.values())
    outside = {u: set(seq) - kw.keys() for u, seq in records.items()}

    def expanded(unit_ids):
        return frozenset(m for u in unit_ids for m in outside[u])

    result = {}
    for k, (lo, hi) in limits.items():
        ensure(lo <= hi and (hi & fixed) == targets[k] == (lo & fixed), "not a required projected group")
        a = expanded(lo)
        result[k] = a, a if lo == hi else expanded(hi)
    return result, _clades(witness, p, records)


def _report(label, tree, result, out, summary):
    exact = Counter()
    for k in tree.pre:
        lo, hi = result[k]
        if lo == hi:
            exact["internal" if tree.children[k] else "tip"] += 1
        parent = tree.parent[k]
        if parent:
            ensure(lo <= result[parent][0] and hi <= result[parent][1], "non-nested extents")
    summary[label] = dict(fixed_internal=exact["internal"], fixed_tips=exact["tip"],
                          certain_pairs=sum(len(r[0]) for r in result.values()),
                          possible_pairs=sum(len(r[1]) for r in result.values()))
    for k in tree.pre:
        lo, hi = result[k]
        out.write(("\t".join((label, k, str(tree.n(k)), str(len(lo)), str(len(hi)),
                              ",".join(sorted(lo)), ",".join(sorted(hi-lo)))) + "\n").encode("utf-8"))


def generate(folder, progress=None, *, focal=None, evidence=None, version=VERSION):
    """Rebuild the certified products from four trees, aliases, IDs and G7."""
    from .registry import Registered, registered_inputs
    folder = Path(folder)
    tree = Index(rows(focal or DATA / "balanced/hierarchy.tsv.gz"))
    ids = identifiers()
    ensure(tree.leaf.keys() == set(ids["kew4"].values()), "G7 scope mismatch")
    ensure((evidence is None)==(version==VERSION), 'use a new version for a changed register')
    g = Registered(*registered_inputs()) if evidence is None else evidence
    trees = source_trees()
    start = Index(trees["kew4"].contraction(trees["kew4"].screen()))
    by_rule, treatments, stats = {}, {}, {}
    joint = total = None
    with (folder / OUTPUTS[0]).open("xb") as f, GzipFile(fileobj=f, filename="", mode="wb",
                                                       compresslevel=6, mtime=0) as z:
        z.write(b"mode\tgroup\tkew_n\tmust_n\tmay_n\tmust\tmay_only\n")
        for initial in (None, start):
            for mode, (exact, screen) in MODES.items():
                label = ("prior_" if initial is None else "simultaneous_") + mode
                p, units, collisions, _ = profile(g, trees, ids, exact, screen, start=initial)
                records = {r["unit"]: r["materials"].split(",") for r in units}
                mapping = {m: u for u, seq in records.items() for m in seq}
                rule = "exact" if exact else "overlap"
                ensure(by_rule.setdefault(rule, mapping) == mapping, "unit mapping drift")
                kw = {m: mapping[m] for m in tree.leaf}
                result, clades = _material_view(p, kw, records, tree)
                _report(label, tree, result, z, stats)
                joint = clades if joint is None else joint & clades
                if total is None:
                    total = result
                else:
                    total = {k: (total[k][0] & r[0], total[k][1] | r[1]) for k, r in result.items()}
                treatments[label] = dict(units=len(units), crossings=len(collisions), clades=len(clades))
                if progress:
                    progress(label, stats[label], treatments[label])
                del result, clades, p
        _report("all", tree, total, z, stats)
    units, common = _joint(ids, by_rule, joint)
    _write(folder / OUTPUTS[1], tsv(units))
    _write(folder / OUTPUTS[2], tsv(common.records[k] for k in common.pre))
    _write(folder / OUTPUTS[4], tsv(roster(ids, units)))
    summary = dict(release=version, focal=("g20261226.7" if evidence is None else version+".focal"), records=sum(map(len, ids.values())),
                   sources={s:len(ids[s]) for s in STUDIES}, units=len(units), nodes=len(common.pre),
                   retained=len(joint), polytomies=sum(len(common.children[k]) > 2 for k in common.pre),
                   largest_fan=max(map(len, common.children.values())),
                   by_studies=dict(sorted(Counter(str(r["materials"].count(",")+1) for r in units).items())),
                   extent_nodes=len(tree.pre), treatments=treatments, bounds=stats)
    with (folder / OUTPUTS[3]).open("x", encoding="utf-8") as stream:
        stream.write(dump(summary))
    return summary
