"""Portable G8 hierarchy and marginal coverage. Join taxon labels only after inference."""
from collections import Counter, defaultdict
import json

from . import dump, ensure, rows, tsv
from .extent import DIR, VERSION, SCOPES
from .compare import signature
from .tree import Index


def entry(r):
    return dict(record=r["record"], study=r["genealogy"].removeprefix("gen."),
                sample=r["sample"], unit=r["unit"], focal=r["focal"])


def listed(text):
    return text.split(",") if text else []


def positioned(tree, peers, table):
    """Invert the bounds into definite containers and individually possible nodes."""
    definite = defaultdict(list)
    extra = defaultdict(list)
    for r in table:
        k = r["group"]
        for m in listed(r["must"]):
            definite[m].append(k)
        for m in listed(r["may_only"]):
            extra[m].append(k)
    for m in sorted(peers):
        path = definite[m]
        optional = extra[m]
        lowest = path[-1] if path else ""
        ensure(not path or tree.path(lowest)==path, "mandatory membership is not one path")
        if not path:
            ensure(tree.root in optional, "impossible position outside all candidates")
        possible = set(path+optional)
        above = {tree.parent[k] for k in possible}
        fringe = [k for k in path+optional if k not in above]
        ensure(above-{""} <= possible and fringe, "missing parent in possible set")
        yield dict(record=m, deepest_must=lowest, must_kew_n=tree.n(lowest) if lowest else "",
                   n_certain=len(path), n_ambiguous=len(optional), possible_only=",".join(optional),
                   n_frontier=len(fringe), frontier=",".join(fringe))


def row_iterator():
    """Read all settings once for the default portable view."""
    for r in rows(DIR / "bounds.tsv.gz"):
        if r["mode"] == "all":
            yield r


def index(db, save, c):
    report, opposing, _ = c.extent_audit
    save(db,"extent_sources",report,"id,study",("units","with_source","complete","retained_n","conflicts"))
    save(db,"extent_crossings",opposing,"id,study,opposing")
    save(db,"extent_roster",(entry(r) for r in rows(DIR/"roster.tsv.gz")),"record")
    db.execute("CREATE INDEX extent_unit ON extent_roster(unit)")
    db.execute("CREATE UNIQUE INDEX extent_sample ON extent_roster(study, sample)")
    save(db,"extent_tree",rows(DIR/"hierarchy.tsv.gz"),"id",("units","occurrences"))
    db.execute("CREATE INDEX extent_parent ON extent_tree(parent)")
    save(db,"extent_units",rows(DIR/"units.tsv.gz"),"sample")
    save(db,"extent_bounds",rows(DIR/"bounds.tsv.gz"),'mode,"group"',("kew_n","must_n","may_n"))


def products(c):
    from .extent_sources import source_audit
    c.extent_audit = source_audit(c)
    report, opposing, counts = c.extent_audit
    yield "source-branches.tsv", tsv(report)
    yield "original-crossings.tsv", tsv(opposing)
    yield "source-counts.json", dump(counts)
    summary = json.loads((DIR/"summary.json").read_text())
    ensure(summary["release"] == VERSION, "unknown extent classification")
    world = Index(rows(DIR/"hierarchy.tsv.gz"))
    focal = Index(rows(DIR.parent/"balanced/hierarchy.tsv.gz"))
    roster = {}
    items = defaultdict(list)
    for r in map(entry, rows(DIR/"roster.tsv.gz")):
        m = r["record"]
        raw = c.samples[r["study"]][r["sample"]]
        ensure(raw["id"]==m and m not in roster, "wrong occurrence in G8 roster")
        r.update(scientific_name=raw["scientific_name"], accession=raw.get("accession") or raw.get("data_source",""),
                 ref_family=raw["ref_family"], ref_order=raw["ref_order"], accepted_id=raw["accepted_id"],
                 review_flag=raw.get("review_flag",""), possible_issues=raw.get("possible_issues",""))
        items[r["unit"]].append(r)
        roster[m] = r
    ensure(set(items)==world.leaf.keys() and len(roster)==summary["records"], "wrong G8 universe")
    yield "records.tsv", tsv(roster.values())
    # Do not resolve disagreement in printed names. Show all distinct
    # spellings and retain each occurrence and its flags in records.tsv.
    labels = {u:" / ".join(sorted({r["scientific_name"] for r in data})) for u,data in items.items()}
    sample_to_focal = {u:r["focal"] for u,data in items.items() for r in data if r["focal"]}
    known = {frozenset(focal.descendants(k)):k for k in focal.pre}
    projected = defaultdict(list)
    table = []
    for k in world.pre:
        r = world.records[k]
        unit = r["sample"]
        members = world.descendants(k)
        subjects = [v["record"] for u in members for v in items[u]]
        ensure(len(subjects)==int(r["occurrences"]) and world.n(k)==int(r["units"]) and
               k==("tbu" if unit else "tbg")+signature(subjects), "G8 identity mismatch")
        sub = frozenset(sample_to_focal[m] for m in members if m in sample_to_focal)
        view = known.get(sub,"")
        ensure(not sub or view, "consensus projection missing from G7")
        if view:
            projected[view].append(k)
        table.append(dict(**r, children=len(world.children[k]), lookup=labels.get(unit,""),
                          kew_tips=len(sub), g7=view))
    yield "tibo.tsv", tsv(table)
    yield "tibo.nwk", world.newick()
    yield "tibo-names.nwk", world.newick(tip_labels={u:label+" | "+u for u,label in labels.items()})

    # source here is the Kew node, NOT a new estimate or a transfer of support.
    bounds = list(row_iterator())
    identifier = {v:k for k,v in c.balanced.identifiers.items() if k in c.balanced.keep}
    ensure(len(bounds)==len(focal.pre)==len(identifier), "coverage mismatch")
    ensure([r["group"] for r in bounds]==focal.pre, "G7/G8 order disagreement")
    def annotations():
        for r in bounds:
            key = r["group"]
            exact = not r["may_only"]
            if exact:
                ensure(projected[key], "fixed MRCA without exact consensus group")
            yield dict(**r, node=identifier[key], g8=",".join(projected.get(key,())),
                       fixed=int(exact), n_optional=int(r["may_n"])-int(r["must_n"]))
    yield "bounds.tsv", tsv(annotations())
    peers = {m for m,r in roster.items() if not r["focal"]}
    places = list(positioned(focal, peers, bounds))
    yield "positions.tsv", tsv(dict(**roster[r["record"]], **{k:v for k,v in r.items() if k!="record"})
                                for r in places)

    counts = Counter("outside_possible" if not r["deepest_must"] else
                     "single_unit" if r["must_kew_n"]==1 else
                     "fixed_memberships" if not r["n_ambiguous"] else "undetermined" for r in places)
    projected_groups = sum(k!=focal.root and bool(focal.children[k]) and bool(v) for k,v in projected.items())
    ensure(projected_groups==5783, "G8 to G7 projection count")
    audit = dict(**summary, distinct_labels=sum(len({x["scientific_name"] for x in data})>1 for data in items.values()),
                 printed_names="Labels for inspection only. Spelling differences may be taxonomic or clerical.",
                 focal_coverage=dict(groups=projected_groups,
                                    peers=dict(sorted(counts.items())), possible_frontier_max=max(r["n_frontier"] for r in places),
                                    unstable_root=sorted(r["record"] for r in places if not r["deepest_must"])))
    yield "summary.json", dump(audit)
    from .extent_guides import guides
    yield from guides(c,world,table,items,bounds)


def validate_index(db):
    db.row_factory = None
    for table,n in (("extent_roster",30770), ("extent_tree",28530), ("extent_units",22729),
                    ("extent_sources",23200), ("extent_crossings",18),
                    ("extent_bounds",32604*len(SCOPES))):
        ensure(db.execute("SELECT count(*) FROM "+table).fetchone()==(n,), "incomplete "+table)
    ensure(db.execute("""SELECT count(*) FROM extent_roster r JOIN material m
                        ON m.id=r.record AND m.sample=r.sample AND m.study=r.study
                        JOIN extent_units u ON r.unit=u.sample
                        JOIN extent_tree t ON t.sample=u.sample AND t.id=u.sample""").fetchone()==(30770,),
           "inconsistent full-coverage records")
