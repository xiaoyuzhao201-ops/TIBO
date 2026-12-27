"""G20. Reconcile publication records by formal archive identifiers only.

The G5 alias restrictions on OneKP and both endpoints of a match apply first.
An unreturned accession remains in the set even when another accession is
known. The catalogue is never used to add or remove observations in a tree.
"""
from collections import defaultdict, Counter
from itertools import combinations
import re
from . import DATA, GEN, rows, tsv, ensure
from .materials import STUDIES
from .registry import registered_inputs
from .genetic import match
from .synthesis import identifiers, unite

DIR = DATA/"registrations"
VERSION = "g20261226.20"
PROFILES = ("legacy", "paftol", "expanded", "suppressed", "singleton")
PRIMARY = re.compile(r"SAM(?:N|D|EA)[0-9]+")
SECONDARY = re.compile(r"[EDS]RS[0-9]+")


class Sources:
    """Build a one-step mapping. Never resolve through an ambiguous secondary key."""
    def __init__(self, reports, assemblies=()):
        offered = defaultdict(set)
        secondary = defaultdict(set)
        provenance = defaultdict(set)
        self.conflicts = {}
        def add(k, v, source):
            ensure(PRIMARY.fullmatch(v), "invalid primary identifier")
            offered[k].add("biosample:"+v)
            provenance[k].add(source)
        for source, r in reports:
            primary = r["sample_accession"]
            alias = r["secondary_sample_accession"]
            run = r.get("run_accession")
            ensure((not alias or SECONDARY.fullmatch(alias))
                   and (not run or re.fullmatch("[SED]RR[0-9]+", run)), "invalid archive identifier")
            if primary:
                if alias:
                    add("sample:"+alias, primary, source)
                add("biosample:"+primary, primary, source)
                if run:
                    add("run:"+run, primary, source)
            if run and alias:
                secondary["run:"+run].add("sample:"+alias)
        for k, options in secondary.items():
            if len(options)>1 or any(len(offered[a])>1 for a in options):
                self.conflicts[k] = "ambiguous_secondary"
            else:
                target = next(iter(options))
                if offered[target]:
                    offered[k].update(offered[target])
                    if k not in provenance:
                        provenance[k].add("via_secondary")
        for r in assemblies:
            if r["biosample"]:
                add("assembly:"+r["accession"], r["biosample"], "assembly_"+r["status"])
        self.alias = {}
        self.origin = {}
        for k, targets in sorted(offered.items()):
            if len(targets)>1:
                self.conflicts[k] = "multiple_primaries"
            if len(targets)==1 and k not in self.conflicts:
                self.alias[k] = next(iter(targets))
                self.origin[k] = ",".join(sorted(provenance[k]))

    @classmethod
    def read(cls, mode, folder=DIR):
        ensure(mode in PROFILES and mode!="legacy", "no lookup for that catalogue")
        def tables():
            yield from (("legacy", r) for r in rows(DATA/"registry/ena.tsv"))
            yield from (("paftol", r) for r in rows(folder/"registrations.tsv.gz"))
            if mode!="paftol":
                yield from (("additional", r) for r in rows(folder/"additional.tsv.gz"))
                yield from (("direct", r) for r in rows(folder/"direct.tsv"))
        return cls(tables(), (r for r in rows(folder/"assemblies.tsv")
                             if mode!="paftol" and (r["status"]!="suppressed" or mode=="suppressed")))

    def resolve(self, old, accession, direct):
        if old:
            return {self.alias.get(k, k) for k in old}
        if direct and (PRIMARY.fullmatch(accession) or SECONDARY.fullmatch(accession)):
            k = ("biosample:" if accession.startswith("SAM") else "sample:")+accession
            return {self.alias.get(k, k)}
        return set()


def normalized(base, mode, folder=DIR, *, hide=()):
    """Masking is by publication and terminal only. No dropping an unknown key.

    The singleton control keeps all competitors until after the uniqueness
    check. Its endpoint restriction applies in pairings and unite.
    """
    ensure(mode in PROFILES, "unknown profile")
    trees, old, register, literal, archive = base
    if mode=="legacy" and not hide:
        return base
    mask = set(hide)
    keys = {}
    table = Sources.read(mode, folder) if mode!="legacy" else None
    for study in STUDIES:
        p = DATA/"kew4" if study=="kew4" else GEN
        records = {}
        for r in rows(p/f"{study}_samples.tsv.gz"):
            k = r["sample"]
            src = old[study][k]
            ids = table.resolve(src, r.get("accession",""), mode!="paftol") if table else src
            if (study,k) in mask:
                ids = set()
                mask.remove((study,k))
            records[k] = ids
        ensure(records.keys()==old[study].keys(), "sample universe changed")
        keys[study] = records
    ensure(not mask, "unlocated identity to mask")
    return trees, keys, register, literal, archive


def pairings(keys, mode, strict):
    for s, t in combinations(STUDIES, 2):
        links = match(keys[s], keys[t], complete=strict)
        if mode=="singleton":
            links = {x:y for x,y in links.items() if len(keys[s][x])==len(keys[t][y])==1}
        yield s,t,links


def origin(left, right, src, dst, old, raw):
    a,b = old[left][src],old[right][dst]
    x,y = raw[left][src],raw[right][dst]
    if a and a==b:
        return "same_keys"
    if x&y:
        return "shared_literal"
    if a&b:
        return "previous_alias"
    if any(v.startswith("assembly:") for v in a|b):
        return "assembly"
    if a and b and all(v.startswith("run:") for v in a|b):
        return "separate_runs"
    return "other_alias"


def unroll(base, mode, folder=DIR, *, hide=()):
    return normalized(base, mode, folder, hide=hide)[1]


def catalogue(folder=DIR):
    base = registered_inputs()
    ids = identifiers()
    old, raw = base[1],base[3]
    links = []
    roll = []
    units = []
    summary = {}
    saved = {}
    for mode in PROFILES:
        keys = unroll(base, mode, folder)
        stats = {}
        if mode!="singleton":
            for s in STUDIES:
                for x, v in sorted(keys[s].items()):
                    if mode=="legacy" or (mode in ("paftol","expanded") and v==old[s][x]):
                        continue
                    if mode=="suppressed" and v==expanded[s][x]:
                        continue
                    roll.append(dict(mode=mode, study=s, sample=x, record=ids[s][x],
                          literal=",".join(sorted(raw[s][x])), old=",".join(sorted(old[s][x])),
                          keys=",".join(sorted(v))))
        if mode=="expanded":
            expanded = keys
        for strict in (False, True):
            rule = "exact" if strict else "overlap"
            info = {}
            for s,t,pairs in pairings(keys, mode, strict):
                key = (s,t,rule)
                if mode=="legacy":
                    saved[key] = set(pairs.items())
                here = set(pairs.items())
                changed = Counter()
                for x,y in sorted(here|saved[key]):
                    state = ("removed" if (x,y) not in here else
                             "same" if (x,y) in saved[key] else "added")
                    why = origin(s,t,x,y,old,raw)
                    if state!="same":
                        changed[state+"_"+why]+=1
                    if state!="same" or mode=="legacy":
                        links.append(dict(mode=mode, rule=rule, left=s, right=t, x=x, y=y,
                             left_id=ids[s][x],right_id=ids[t][y],status=state,origin=why,
                             primary=",".join(sorted(keys[s][x]&keys[t][y]))))
                info[s+"-"+t] = dict(matched=len(here), gained=len(here-saved[key]),
                                     lost=len(saved[key]-here), changes=dict(sorted(changed.items())))
            _, rows_ = unite(keys, ids, strict, singleton=mode=="singleton")
            for r in rows_:
                units.append(dict(mode=mode, rule=rule, **r))
            stats[rule] = dict(units=len(rows_), rejected=sum(r["basis"]=="inconsistent_component" for r in rows_),
                               size=dict(sorted(Counter(str(r["members"]) for r in rows_).items())), links=info)
        summary[mode]=stats
    return summary, roll, links, units
def focal_projection(g, trees, progress=None):
    """Re-estimate the intersection of strict anchor projections under eight profiles.

    Projection after full-tree consensus can miss an anchor group whose
    insertion boundary varies. Test strictness *after* projection in each case.
    """
    from .tree import Index
    from .synthesis import displays, profile, extended, MODES
    raw = trees["kew4"]
    ids = identifiers()
    identity = {k:k for k in raw.leaf}
    start = Index(raw.contraction(raw.screen()))
    required = None
    for initial in (None, start):
        for name, (exact, screen) in MODES.items():
            p, units, _, _ = profile(g, trees, ids, exact, screen, start=initial)
            kw = {r["unit"]:r["kew4"] for r in units if r["kew4"]}
            groups = displays(p, kw)[6]
            required = groups if required is None else required & groups
            if progress:
                progress("prior" if initial is None else "simultaneous", name, len(groups))
    common = g.tree.projected_splits(identity)
    ensure(common.keys()<=required, "profile contradicts shared anchor subset")
    stem, stable = extended(raw, g, required)
    for k in stem.pre:
        yield dict(id=stable[k], parent=stable.get(stem.parent[k],""),
                   sample=ids["kew4"].get(stem.records[k]["sample"],""), source=k)


def extent_product(mode, folder, registrations=DIR, progress=None):
    from .extent import generate, _write
    from .synthesis import source_trees
    from .registry import Registered
    ensure(mode in ("paftol","expanded"), "unspecified profile")
    reg = Registered(*normalized(registered_inputs(), mode, registrations))
    base = folder/"focal.tsv.gz"
    _write(base, tsv(focal_projection(reg,source_trees(),progress)))
    return generate(folder, progress=progress, focal=base, evidence=reg, version=VERSION+"."+mode)
