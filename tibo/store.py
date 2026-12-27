"""SQLite materialisation. The payload of a named release cannot be replaced."""
from contextlib import closing, contextmanager
from hashlib import sha256
from pathlib import Path
import sqlite3
from . import ROOT
from .schema import COLLECTIONS, collections_for
from .validate import canonical, links, loads, validate, require

TEL_APP_ID=0x54454C32
BASE_TABLES={"releases","objects","members","links"}


def digest(s):
    return sha256(s.encode("utf-8")).hexdigest()


@contextmanager
def connect(path):
    with closing(sqlite3.connect(path, timeout=15)) as db:
        db.execute("PRAGMA foreign_keys=ON")
        db.execute("BEGIN IMMEDIATE")
        current, = db.execute("PRAGMA user_version").fetchone()
        app,=db.execute("PRAGMA application_id").fetchone()
        tables={r[0] for r in db.execute("SELECT name FROM sqlite_schema WHERE type='table' AND name NOT LIKE 'sqlite_%'")}
        require(app in (0,TEL_APP_ID) and
                ((current==0 and not tables) or (current>0 and BASE_TABLES<=tables)),
                "not a TEL database, use --index for a classification directory")
        files = sorted((ROOT/"migrations").glob("[0-9][0-9][0-9].sql"))
        require(current <= len(files), "database newer than this software")
        # execute statements individually inside the same transaction, avoiding executescript commit
        for number, migration in enumerate(files, 1):
            require(int(migration.stem) == number, "migration gap")
            if number <= current:
                continue
            sql = ""
            for line in migration.read_text().splitlines(keepends=True):
                sql += line
                if sqlite3.complete_statement(sql):
                    db.execute(sql)
                    sql = ""
            require(not sql.strip(), "incomplete migration")
            db.execute(f"PRAGMA user_version={number}")
        if not app:
            db.execute(f"PRAGMA application_id={TEL_APP_ID}")
        db.commit()
        yield db


def ingest(db, doc):
    validate(doc)
    release = doc["release"]
    checksum = digest(canonical(doc))
    with db:
        db.execute("BEGIN IMMEDIATE")
        row = db.execute("SELECT digest FROM releases WHERE id=?", (release,)).fetchone()
        if row:
            require(row[0] == checksum, "immutable release: assign a new release ID")
            return False
        db.execute("INSERT INTO releases VALUES(?,?,?,?)", (release,doc["tel"],doc["dataset"],checksum))
        edges = set()
        for kind in COLLECTIONS:
            for i, obj in enumerate(doc.get(kind,())):
                body = canonical(obj)
                sha = digest(body)
                db.execute("INSERT OR IGNORE INTO objects VALUES (?,?)",(sha,body))
                db.execute("INSERT INTO members VALUES(?,?,?,?,?)",(release,obj["id"],kind,i,sha))
                edges.update((release,obj["id"],pred,dst) for pred,dst,_ in links(kind,obj,doc['tel']))
        db.executemany("INSERT INTO links VALUES (?,?,?,?)",sorted(edges))
    return True


def export(db, release):
    row = db.execute("SELECT tel,dataset,digest FROM releases WHERE id=?", (release,)).fetchone()
    require(row, f"unknown release {release}")
    doc = {k: [] for k in collections_for(row[0])}
    doc.update(tel=row[0],dataset=row[1],release=release)
    expected = set()
    records = db.execute("""SELECT m.id,m.kind,m.ordinal,m.digest,o.body
                         FROM members m JOIN objects o ON o.digest=m.digest
                         WHERE m.release=? ORDER BY m.kind,m.ordinal""", (release,))
    for key, k, ordinal, sha, body in records:
        require(k in doc and isinstance(doc[k], list) and len(doc[k]) == ordinal, "release member ordering")
        require(digest(body) == sha, "object checksum mismatch")
        obj = loads(body)
        require(obj.get("id") == key, "member identifier mismatch")
        doc[k].append(obj)
    require(digest(canonical(doc)) == row[2], "release checksum mismatch")
    validate(doc)
    for kind in collections_for(row[0]):
        for obj in doc[kind]:
            expected.update((obj["id"], pred, dst) for pred,dst,_ in links(kind,obj,row[0]))
    stored = set(db.execute("SELECT subject,predicate,object FROM links WHERE release=?", (release,)))
    require(stored == expected, "release reference graph mismatch")
    return doc


def backup(db, destination):
    dest = Path(destination)
    with dest.open("xb"):
        pass
    with closing(sqlite3.connect(dest)) as copy:
        db.backup(copy)
        require(copy.execute("PRAGMA integrity_check").fetchone() == ("ok",), "integrity check")
        require(not copy.execute("PRAGMA foreign_key_check").fetchall(), "foreign keys")
        for (release,) in copy.execute("SELECT id FROM releases"):
            export(copy, release)


def trace(db, release, key):
    """Retrieve direct and inherited provenance, keeping roles distinct."""
    doc = export(db,release)
    catalog = {r["id"]:r for k in COLLECTIONS for r in doc.get(k,())}
    require(key in catalog, "unknown identifier")
    owners = [("direct",key)]
    obj = catalog[key]
    if key in {n["id"] for n in doc["nodes"]}:
        owners.append(("study",obj["tree"]))
        if obj.get("taxon"):
            owners.append(("taxon",obj["taxon"]))
        owners.extend(("network",r["id"]) for r in doc.get("reticulations",())
                      if key in (r["donor"],r["recipient"]))
        owners.extend(("placement",p["id"]) for p in doc["placements"] if key in p["nodes"])
    owners.extend(("extension",r["id"]) for r in doc.get("extensions",())
                  if key in (r["consensus"],r.get("conditioned"),r.get("compatible"),
                             r.get("bundled"),r.get("guarded"),r.get("combined")))
    owners.extend(("metric",m["id"]) for m in doc["metrics"] if m["target"]==key)
    for role,kind,field in (("placement","placements","event"),("descriptor","structures","events"),
                             ("projection","projections","event"),("hypothesis","hypotheses","targets"),
                             ("temporal","temporal","subject"),("hypothesis","hypotheses","alternatives")):
        for item in doc.get(kind,()):
            values=item.get(field,[])
            if (key in values if isinstance(values,list) else key==values):
                owners.append((role,item["id"]))
    if doc.get("researchBundles"):
        from .study_schema import KINDS
        research = {r["id"]: k for k in KINDS for r in doc[k]}
        if key in research:
            for name, target, collection in links(research[key], obj, doc["tel"]):
                if collection in KINDS:
                    owners.append((name, target))
            if research[key] in ("memberSets","branchDecisions","evidenceFiles"):
                for owner, role in db.execute(
                    "SELECT subject,predicate FROM links WHERE release=? AND object=? ORDER BY subject,predicate",
                    (release, key),
                ):
                    if owner in research:
                        owners.append(("usedBy."+role, owner))
    # Each inferred or ancillary link retains its own owner. Supporting an
    # alternative hypothesis does not count as evidence for the original.
    for _,ident in owners.copy():
        related=catalog[ident]
        for field in ("changes","observations","alternatives"):
            if isinstance(related.get(field),list):
                owners.extend((field,item) for item in related[field])
        owners.extend(("matrix",m) for m in related.get("matrices",()))
        for field in ("lineage","matrix","extent","ensemble"):
            if field in related:
                owners.append((field,related[field]))
    for _,ident in owners.copy():
        if catalog[ident].get("format") in ("quartet-search-1","quartet-search-2"):
            owners.append(("screened",catalog[ident]["screened"]))
            owners.extend(("comparison",key) for key in catalog[ident]["comparisons"])
        if "ensembles" in doc and catalog[ident].get("format") in ("local-quartets-1","local-quartets-2"):
            owners.append(("reference",catalog[ident]["reference"]))
            if "recountOf" in catalog[ident]:
                owners.append(("recountOf",catalog[ident]["recountOf"]))
            for link in ("contractionOf","inducedFrom"):
                if link in catalog[ident]:
                    owners.append((link,catalog[ident][link]))
        if catalog[ident].get("format")=="edge-domain-1":
            claim=catalog[ident]
            owners.extend((f,claim[f]) for f in ("focal","reference","anchor","consensus","conditioned","compatible",
                                                       "bundled","guarded","combined","fit") if f in claim)
            owners.extend(("input",g) for g in claim["inputs"])
            owners.extend(("panel",g) for g in claim["panels"])
        if "extents" in doc and "settings" in catalog[ident] and "consensus" in catalog[ident]:
            envelope=catalog[ident]
            owners.extend((field,envelope[field]) for field in ("focal","reference","consensus"))
            owners.extend(("input",g) for g in envelope["inputs"])
        if "genealogy" in catalog[ident]:
            owners.append(("genealogy",catalog[ident]["genealogy"]))
    records = []
    for role, ident in dict.fromkeys(owners):
        for edge, ev, src, stance, locator in db.execute(
            """SELECT predicate, evidence,source,stance,locator FROM evidence_lines
               WHERE release=? AND subject=? ORDER BY predicate,evidence""",(release,ident)):
            records.append(dict(role=role,owner=ident,edge=edge,evidence=ev,
                                source=src,stance=stance,locator=locator,url=catalog[src]["url"],
                                basis=catalog[ev]["basis"],review=catalog[ev]["review"],
                                provenance_group=catalog[src]["group"],depends_on=catalog[src].get("dependsOn",[]),
                                **({"records":catalog[ev]["records"]} if "records" in catalog[ev] else {})))
    return records
