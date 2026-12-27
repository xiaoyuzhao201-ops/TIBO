"""Read-only queries across all nuclear occurrences and the G7 membership bounds."""
import json

from . import ensure
from .extent import SCOPES, VERSION
from .extent_view import listed


def _check(q, offset, limit, mode="all"):
    ensure(q.info.get("extent",{}).get("release")==VERSION,"G8 index required")
    ensure(mode in SCOPES, "unknown nuclear treatment")
    ensure(offset>=0 and 1<=limit<=500,"page size must be in 1..500, offset nonnegative")


def occurrence(q, term):
    direct = q.select("SELECT * FROM extent_roster WHERE record=? OR sample=?", term, term)
    if direct:
        ensure(len(direct)==1, "ambiguous record, provide its tbm ID")
        return direct[0]
    hits = [v["id"] for v in q.search(term)["sampled"] if v["study"]!="plastid"]
    ensure(len(hits)==1,"use a nuclear occurrence ID, or use search first to distinguish matches")
    return q.select("SELECT * FROM extent_roster WHERE record=?", hits[0])[0]


def _details(q, codes):
    if not codes:
        return []
    values = q.select("""SELECT r.record, r.study, r.sample, r.unit, m.scientific_name,
                  m.name_status, m.accepted_id, json_extract(m.detail,'$.review_flag') AS review_flag,
                  coalesce(nullif(json_extract(m.detail,'$.accession'),''),json_extract(m.detail,'$.data_source')) AS identifier,
                  json_extract(m.detail,'$.possible_issues') AS possible_issues
                  FROM extent_roster r JOIN material m ON m.study=r.study AND m.sample=r.sample
                  WHERE r.record IN (""" + ",".join("?" for _ in codes) + ")", *codes)
    index = {v["record"]:v for v in values}
    return [index[m] for m in codes]


def _node(q, key):
    r, = q.select("SELECT * FROM extent_tree WHERE id=?", key)
    if r["sample"]:
        unit, = q.select("SELECT * FROM extent_units WHERE sample=?", key)
        r["records"] = _details(q, listed(unit["materials"]))
        r["conditional_units"] = {k: unit[k] for k in ("exact","overlap")}
    return r


def _line(q, key):
    return q.select("""WITH RECURSIVE line(id,parent,units,occurrences,d) AS (
        SELECT id,parent,units,occurrences,0 FROM extent_tree WHERE id=? UNION ALL
        SELECT p.id,p.parent,p.units,p.occurrences,l.d+1 FROM extent_tree p JOIN line l ON p.id=l.parent)
        SELECT id,units,occurrences FROM line ORDER BY d DESC""", key)


def universe(q, terms, offset=0, limit=30):
    """Given record, unit, or clade IDs, find their shared cluster in the consensus."""
    _check(q, offset, limit)
    keys = []
    for term in terms:
        if term=="root":
            keys.append(q.select("SELECT id FROM extent_tree WHERE parent=''")[0]["id"])
        elif q.select("SELECT 1 FROM extent_tree WHERE id=?", term):
            keys.append(term)
        else:
            keys.append(occurrence(q, term)["unit"])
    ensure(keys, "provide one or more terms")
    paths = [_line(q,k) for k in keys]
    common = []
    for level in zip(*paths):
        if len({r["id"] for r in level})>1:
            break
        common.append(level[0])
    key = common[-1]["id"]
    total = q.select("SELECT count(*) AS n FROM extent_tree WHERE parent=?",key)[0]["n"]
    children = q.select("SELECT id FROM extent_tree WHERE parent=? ORDER BY units DESC,id LIMIT ? OFFSET ?",
                        key,limit,offset)
    supporting = q.select("SELECT * FROM extent_sources WHERE id=? ORDER BY study",key)
    crossing = q.select("SELECT * FROM extent_crossings WHERE id=? ORDER BY study,opposing",key)
    for source in (*supporting,*crossing):
        source["support"]=json.loads(source["support"])
    for source in supporting:
        source["retained_in"]=listed(source["retained_in"])
    return dict(release=VERSION, source_projections=supporting, original_crossings=crossing,
                query=dict(zip(terms,keys)), node=_node(q,key), path=common, total_children=total,
                offset=offset, children=[_node(q,k["id"]) for k in children],
                interpretation="G8 共同树所显示的最小包围群。实际共同祖先在可行树中仍可更小。比较单位不等于物种。")


def _describe(q, nodes):
    if not nodes:
        return []
    info = q.select("SELECT id,source_node,tips,lookup,zh FROM balanced_hierarchy WHERE id IN ("+
                    ",".join("?" for _ in nodes)+")", *nodes)
    indexed = {r["id"]:r for r in info}
    return [indexed[k] for k in nodes]


def extent(q, term, mode="all", status="both", offset=0, limit=30):
    """External records at a projected Kew MRCA. A tip means unit identity."""
    _check(q,offset,limit,mode)
    ensure(status in ("must","may_only","both"), "invalid membership filter")
    key = q.resolve(term,"balanced")
    target, = q.select("SELECT * FROM balanced_hierarchy WHERE source_node=?",key)
    records = q.select('SELECT * FROM extent_bounds WHERE "group"=?',target["id"])
    by_case = {r["mode"]:r for r in records}
    row = by_case[mode]
    a,b = listed(row["must"]), listed(row["may_only"])
    index = set(a)
    codes = {"must":a,"may_only":b,"both":a+b}[status]
    page = _details(q, codes[offset:offset+limit])
    for r in page:
        r["membership"] = "must" if r["record"] in index else "may_only"
    return dict(release=VERSION,focal=q.version("balanced"),node=target,mode=mode,
                must_n=len(a),may_n=len(a)+len(b),may_only_n=len(b),fixed=not b,
                total_filtered=len(codes),offset=offset,records=page,
                settings={k:[by_case[k]["must_n"],by_case[k]["may_n"]] for k in SCOPES},
                interpretation="计数限于非 Kew 的发表记录。may_n 含 must_n，逐条可能项不保证共存。单端点只检验配对。")


def position(q, term, mode="all", offset=0, limit=30):
    """The dual query. The compulsory memberships form one path, possibly empty."""
    _check(q,offset,limit,mode)
    item = occurrence(q,term)
    ensure(not item["focal"],"Kew forms the reference. Use extent or universe for a Kew occurrence")
    token = "," + item["record"] + ","
    records = q.select("""SELECT e."group" AS k,b.parent,b.tips,
             instr(','||e.must||',',?)>0 AS certain FROM extent_bounds e
             JOIN balanced_hierarchy b ON b.id=e."group" WHERE e.mode=?
             AND (instr(','||e.must||',',?) OR instr(','||e.may_only||',',?))
             ORDER BY b.tips, b.id""",token,mode,token,token)
    path = [r["k"] for r in reversed(records) if r["certain"]]
    parents = {r["parent"] for r in records}
    fringe = [r["k"] for r in records if r["k"] not in parents]
    optional = [r["k"] for r in records if not r["certain"]]
    return dict(release=VERSION,mode=mode,record=_details(q,[item["record"]])[0],
                n_certain=len(path), certain_path=_describe(q,path),
                deepest_must=path[-1] if path else None, outside_reference_possible=not path,
                n_possible_only=len(optional), possible_only=_describe(q,optional[offset:offset+limit]),
                n_frontier=len(fringe),frontier=_describe(q,fringe[offset:offset+limit]),offset=offset,
                interpretation="certain_path 为必属范围。两个可分页列表分别列出未定节点和最深可达节点。它们不代表联合安排或精确接枝位置。")
