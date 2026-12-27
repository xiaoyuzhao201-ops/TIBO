"""A disposable, separately cached index of WCVP name usages, independent of branch choice."""
from contextlib import closing
import json
from pathlib import Path
import sqlite3
from tempfile import NamedTemporaryFile
from . import DATA,check_file,ensure,rows,dump

ROOT=DATA/"lexicon"
APP_ID=0x57435650
SCHEMA=1


def manifest():
    meta=json.loads((ROOT/"manifest.json").read_text())
    for r in meta["shards"]:
        ensure(check_file(ROOT/r["file"])==r["sha256"],"WCVP shard checksum")
    return meta


def available(db):
    return db.execute("PRAGMA application_id").fetchone()[0]==APP_ID


def current(db,meta):
    return (available(db) and db.execute("PRAGMA user_version").fetchone()[0]==SCHEMA
        and db.execute("SELECT value FROM meta WHERE key='manifest'").fetchone()==(dump(meta),)
        and db.execute("SELECT count(*) FROM usage").fetchone()[0]==sum(meta["scope"].values()))


def validate(path):
    with closing(sqlite3.connect(path.resolve().as_uri()+"?mode=ro",uri=True)) as db:
        ensure(current(db,manifest()),"stale WCVP reference database")
        ensure(db.execute("PRAGMA quick_check").fetchone()==("ok",),"damaged name index")
        return dict(db.execute("SELECT scope,count(*) FROM usage GROUP BY scope"))


def build(folder):
    folder=Path(folder)
    folder.mkdir(exist_ok=True,parents=True)
    path=folder/"names.sqlite"
    meta=manifest()
    if path.exists():
        with closing(sqlite3.connect(path.resolve().as_uri()+"?mode=ro",uri=True)) as db:
            ensure(available(db),"unrelated file at WCVP index path")
            if current(db,meta) and db.execute("PRAGMA quick_check").fetchone()==("ok",):
                return meta
    with NamedTemporaryFile(dir=folder,delete=False) as tmp:
        working=Path(tmp.name)
    try:
        with closing(sqlite3.connect(working)) as db,db:
            db.execute(f"PRAGMA application_id={APP_ID}")
            db.execute(f"PRAGMA user_version={SCHEMA}")
            db.execute("PRAGMA cache_size=-100000")
            db.execute("CREATE TABLE meta (key TEXT PRIMARY KEY,value TEXT)")
            db.execute("INSERT INTO meta VALUES('manifest',?)",(dump(meta),))
            cols=["plant_name_id","ipni_id","taxon_rank","taxon_status","family","taxon_name",
                  "taxon_authors","accepted_plant_name_id","parent_plant_name_id","powo_id","reviewed",
                  "source_row","scope"]
            db.execute("CREATE TABLE usage ("+",".join(k+(" INTEGER" if k=="source_row" else " TEXT")
                       +" NOT NULL" for k in cols)+")")
            query="INSERT INTO usage VALUES("+",".join("?" for _ in cols)+")"
            for part in meta["shards"]:
                table=rows(ROOT/part["file"])
                first=next(table)
                ensure(list(first)==cols,"WCVP columns changed")
                db.execute(query,tuple(first.values()))
                db.executemany(query,(tuple(r.values()) for r in table))
            db.execute("CREATE UNIQUE INDEX by_wcvp ON usage(plant_name_id)")
            db.execute("CREATE INDEX by_name ON usage(taxon_name COLLATE NOCASE)")
            db.execute("CREATE INDEX by_ipni ON usage(ipni_id)")
            db.execute("CREATE INDEX by_powo ON usage(powo_id)")
            db.execute("CREATE INDEX by_target ON usage(accepted_plant_name_id,taxon_status)")
            db.execute("CREATE INDEX by_parent ON usage(parent_plant_name_id,taxon_status)")
            ensure(current(db,meta),"usage count")
            ensure(dict(db.execute('''SELECT taxon_status,count(*) FROM usage WHERE scope='within'
                                     GROUP BY taxon_status'''))==meta["statuses_in_scope"],"usage status count")
            for key in ("accepted_plant_name_id","parent_plant_name_id"):
                missing=db.execute(f"""SELECT count(*) FROM usage a LEFT JOIN usage b ON a.{key}=b.plant_name_id
                                WHERE a.{key}<>'' AND b.plant_name_id IS NULL""").fetchone()[0]
                ensure(not missing,"name targets outside index")
        working.chmod(0o644)
        working.replace(path)
    finally:
        working.unlink(missing_ok=True)
    return meta


def attach(db,path):
    """The catalog can be rebuilt without invalidating a genetic release."""
    if not path.exists():
        return False
    db.execute("ATTACH DATABASE ? AS vocab",(path.resolve().as_uri()+"?mode=ro",))
    ensure(db.execute("PRAGMA vocab.application_id").fetchone()[0]==APP_ID and
           db.execute("PRAGMA vocab.user_version").fetchone()[0]==SCHEMA,"unrecognised WCVP index")
    expected=(ROOT/"manifest.json").read_text()
    ensure(db.execute("SELECT value FROM vocab.meta WHERE key='manifest'").fetchone()[0]==expected,
           "update the WCVP reference index")
    return True


def relatives(query,term,limit,offset):
    """Return each possible name usage separately. Only an accepted name or synonym can lead to a target."""
    ensure(query.has_lexicon,"complete the current build to query the name lexicon")
    ensure(0<=offset and 0<limit<=500,"page bounds")
    out=[]
    for row in query.search(term)["uses"]:
        wid=row["plant_name_id"]
        candidate=dict(usage=row,chain=[],synonyms=[],accepted_children=[],review=None)
        out.append(candidate)
        if row["taxon_status"] not in ("Synonym","Accepted") or not row["accepted_plant_name_id"]:
            candidate["stop"]="no_supported_target"
            continue
        target=row["accepted_plant_name_id"]
        key=target
        seen=set()
        while key:
            if key in seen:
                candidate["stop"]="cycle"
                break
            seen.add(key)
            record=query.select("SELECT * FROM vocab.usage WHERE plant_name_id=?",key)
            if not record or record[0]["taxon_status"]!="Accepted":
                candidate["stop"]="unresolved_reference"
                break
            r=record[0]
            candidate["chain"].append(r)
            review=query.select("SELECT * FROM parent_review WHERE wcvp_id=?",key)
            if review:
                candidate.update(stop="parent_under_review",review=review[0])
                break
            if r["scope"]!="within":
                candidate["stop"]="outside_scope"
                break
            if r["taxon_rank"]=="Genus":
                candidate["genus_reference"]=query.select("SELECT * FROM genera WHERE wcvp_id=?",key)
                candidate["stop"]="genus"
                break
            key=r["parent_plant_name_id"]
        candidate.setdefault("stop","no_parent")
        if not candidate["chain"]:
            continue
        for field,status,dest in (("accepted_plant_name_id","Synonym","synonyms"),
                                  ("parent_plant_name_id","Accepted","accepted_children")):
            q=f"FROM vocab.usage WHERE {field}=? AND taxon_status=? AND scope='within'"
            total=query.select("SELECT count(*) AS n "+q,target,status)[0]["n"]
            candidate[dest]=query.select("SELECT * "+q+" ORDER BY taxon_name,source_row LIMIT ? OFFSET ?",
                                         target,status,limit,offset)
            candidate[dest+"_total"]=total
            candidate[dest+"_next"]=offset+limit if offset+limit<total else None
    return dict(query=term,source="WCVP v16 · 2026-06-04",url="https://doi.org/10.34885/egs6-cp24",
                scope="nomenclatural reference only",limit=limit,offset=offset,candidates=out)
