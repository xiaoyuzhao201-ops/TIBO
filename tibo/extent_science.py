"""TEL membership envelopes on differing terminal sets. No assigned probabilities."""
from collections import defaultdict
from pathlib import PurePosixPath
import re

from . import ROOT
from .catalog import pair
from .systematics import check_file, rows
from .systematics.extent import CONDITIONS, DIR, STUDIES, VERSION
from .validate import read, require


def check_declaration(spec, idx):
    inputs = set(spec["inputs"])
    focal, combined = idx[spec["focal"]], idx[spec["consensus"]]
    require(spec["reference"] in inputs and spec["consensus"] != spec["focal"] and
            spec["consensus"] not in inputs, "invalid extent coordinates")
    require(focal["sampleCount"] == idx[spec["reference"]]["sampleCount"] and
            spec["recordCount"] == sum(idx[x]["sampleCount"] for x in inputs) and
            combined["scope"] == "derived" and inputs <= set(combined.get("uses", ())) and
            max(idx[x]["sampleCount"] for x in inputs) <= combined["sampleCount"] <= spec["recordCount"],
            "extent input coverage")
    keys = [s["key"] for s in spec["settings"]]
    require(len(keys) == len(set(keys)) and "all" not in keys, "reserved or duplicate condition")
    for filename in (spec["registryFile"], spec["file"]):
        p = PurePosixPath(filename)
        require(p.parts and not p.is_absolute() and ".." not in p.parts and ":" not in filename and
                chr(92) not in filename and chr(0) not in filename, "invalid envelope resource path")


def _mapped_records(records, claim, cache):
    """Enforce a bijection to published occurrences, separately from grouping them."""
    tree, meta = cache[claim["focal"]]
    world, units = cache[claim["consensus"]]
    sources = {s: set(cache[s][0].tips) for s in claim["inputs"]}
    register, focal = {}, {}
    by_unit, source_of = defaultdict(set), set()
    for r in records:
        require(set(r) == {"record", "genealogy", "sample", "unit", "focal"}, "roster columns")
        m, s, x, u, f = (r[k] for k in ("record","genealogy","sample","unit","focal"))
        require(re.fullmatch("[a-z][a-z0-9._-]{1,79}", m) and m not in register and
                s in sources and x in sources[s] and u in world.leaf and (u,s) not in source_of,
                "duplicate or invalid occurrence")
        sources[s].remove(x)
        source_of.add((u,s))
        register[m] = u
        by_unit[u].add(m)
        if s == claim["reference"]:
            require(f in tree.leaf and f not in focal and meta[f].get("source", x) == x,
                    "reference occurrence mismatch")
            focal[f] = m
        else:
            require(not f, "peer mapped directly into focal register")
    require(len(register)==claim["recordCount"] and not any(sources.values()) and
            focal.keys()==tree.leaf.keys() and by_unit.keys()==world.leaf.keys(), "incomplete roster")
    for u, members in by_unit.items():
        require(units[u].get("materials") == ",".join(sorted(members)), "incomplete consensus leaf")
    return register.keys() - set(focal.values()), {k:by_unit[register[v]]-{v} for k,v in focal.items()}


def _bounds(records, tree, peers, coalesced, settings):
    """Check full node coverage, nesting, and the condition-wise intersections and unions."""
    nxt = iter(records)
    total = {}
    expected = ("mode", "group", "kew_n", "must_n", "may_n", "must", "may_only")
    for label in [*settings,"all"]:
        current = {}
        for k in tree.pre:
            row = next(nxt, None)
            require(row and tuple(row)==expected and row["mode"]==label and row["group"]==k and
                    row["kew_n"]==str(tree.n(k)), "missing, unsorted or unrecognised envelope row")
            lower, additional = (frozenset(row[x].split(",")) if row[x] else frozenset()
                                  for x in ("must","may_only"))
            upper = lower | additional
            require(upper <= peers and lower.isdisjoint(additional) and
                    row["must"]==",".join(sorted(lower)) and row["may_only"]==",".join(sorted(additional))
                    and row["must_n"]==str(len(lower)) and row["may_n"]==str(len(upper)),
                    "invalid or duplicated peer in extent table")
            if tree.parent[k]:
                parent_lo, parent_hi = current[tree.parent[k]]
                require(lower <= parent_lo and upper <= parent_hi, "non-nested peer coverage")
            if not tree.children[k]:
                shared = coalesced[tree.records[k]["sample"]]
                require(shared <= lower and (lower == shared if label=="all" else lower==upper),
                        "stable unit mismatch at a terminal")
            current[k] = lower, upper
            if label=="all":
                require(total[k]==current[k], "wrong across-setting envelope")
            elif k in total:
                lo, hi = total[k]
                total[k] = lo & lower, hi | upper
            else:
                total[k] = current[k]
        # A single record cannot occur under two disjoint obligatory clades.
        for k in tree.pre:
            children = tree.children[k]
            if children:
                seen = set()
                for v in children:
                    a,b = current[v]
                    require(seen.isdisjoint(b), "mandatory extent inside a competing sibling")
                    seen.update(a)
                seen.clear()
                for v in reversed(children):
                    a,b = current[v]
                    require(seen.isdisjoint(b), "mandatory extent inside a competing sibling")
                    seen.update(a)
    require(next(nxt, None) is None, "extra envelope rows")


def check_extent(claim, cache, base):
    def table(key, sha):
        p = (base / claim[key]).resolve()
        require(p.is_relative_to(base) and p.is_file() and check_file(p)==claim[sha],
                "invalid extent resource "+claim[key])
        return rows(p)
    peers, shared = _mapped_records(table("registryFile","registryDigest"), claim, cache)
    _bounds(table("file","digest"), cache[claim["focal"]][0], peers, shared,
            [s["key"] for s in claim["settings"]])


def _setting(key):
    policy, screen, match = key.split("_")
    z,e = ("固定 G5", "Fixed G5") if policy=="prior" else ("双侧同时撤枝", "Simultaneous holds")
    a,b = ("对照树筛选支持值", "screen peers") if screen=="screen" else ("对照保留原分辨率", "raw peers")
    c,d = ("整组编号一致", "exact sets") if match=="exact" else ("编号相交且一一对应", "injective overlap")
    return dict(key=key, assumptions=pair("，".join((z,a,c))+"。", ", ".join((e,b,d))+"."))


def add_extent(doc, citation, evidence):
    summary = read(DIR/"summary.json")
    require(summary["release"]==VERSION and summary["records"]==30770 and summary["retained"]==5800,
            "unrecognised full nuclear synthesis")
    sources = ["gen."+s for s in STUDIES]
    citation(doc,"tibo.extent","TIBO nuclear occurrence consensus and sample MRCA bounds","TIBO project",2026,
        "urn:tibo:"+VERSION,VERSION,"Local analysis. Retain all source terms.",
        ("按各自样本集合求所有可行树的共同簇和祖先范围，再比较八案。",
         "Intersect full clusters and bound MRCA membership across solution sets and eight scenarios."),
        ("四套核树的全部 30,770 条发表记录。","All 30,770 occurrences from four nuclear trees."),
        "tibo",("tibo.balanced","aho81"))
    evidence(doc,"ev.g8","tibo.extent","data/extent/summary.json · tools/rebuild_extent.py",
        ("比较单位为稳定共同配对的记录组。22,729 个单位在八案中共同保留 5,800 个非根分组。",
         "22,729 units of consistently linked records. 5,800 shared proper non-singleton clusters."),
        extraction="programmatic")
    evidence(doc,"ev.bounds","tibo.extent","data/extent/bounds.tsv.gz · docs/research/56-bounds-tests.md",
        ("5,290 个 G7 非根内枝的全部外部成员在八案所有可行树中相同。其余分别给出逐条范围。",
         "Complete external membership is invariant at 5,290 nonroot internal G7 nodes. Marginal bounds elsewhere."),
        extraction="programmatic")
    def attachment(path, key):
        return {key+"File" if key else "file":path.relative_to(ROOT).as_posix(),
                key+"Digest" if key else "digest":check_file(path)}
    doc["genealogies"].append(dict(id="gen.extent", title=pair("G8 全核树记录共同分组","G8 nuclear record consensus"),
        scope="derived", evidence=["ev.g8"], uses=["gen.balanced",*sources],
        sampleCount=summary["units"], nodeCount=summary["nodes"],
        interpretation=pair("仅显示在全部条件下稳定的完整分组。共同树本身未必满足全部原约束。",
                            "Only stable full groups. Their intersection need not itself display every input."),
        **attachment(DIR/"hierarchy.tsv.gz","tree"), **attachment(DIR/"units.tsv.gz","sample")))
    doc["extents"].append(dict(id="bounds.g7", format="mrca-records-1", reference="gen.kew4",
        focal="gen.balanced", consensus="gen.extent", inputs=sources, recordCount=summary["records"],
        interpretation=pair("共同祖先所含外部发表记录的逐条交集和并集。可能项不保证可以同时出现。",
                            "Per-record intersection and union under focal MRCAs. Possibilities need not coexist."),
        evidence=["ev.bounds","ev.g8","ev.g7"],settings=[_setting(k) for k in CONDITIONS],
        **attachment(DIR/"bounds.tsv.gz",""), **attachment(DIR/"roster.tsv.gz","registry")))
