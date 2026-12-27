"""Publish a checked database snapshot. The resulting atlas needs no server."""
from base64 import b64encode
import csv
import gzip
import io
import json
from pathlib import Path
from tempfile import NamedTemporaryFile

from . import ROOT
from .catalog import assemble
from .graph import Tree
from .schema import SCHEMA
from .sensitivity import scan, summary
from .store import connect, digest, export, ingest
from .validate import canonical, read, require, loads


def write(path, text):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.exists() and path.read_text(encoding="utf-8") == text:
        return
    with NamedTemporaryFile(mode="w",encoding="utf-8",dir=path.parent,delete=False) as f:
        f.write(text)
    Path(f.name).chmod(0o644)
    Path(f.name).replace(path)


def pretty(data):
    return json.dumps(data,ensure_ascii=False,indent=2,allow_nan=False) + "\n"


def publish(dbpath, output):
    output = Path(output)
    web = ROOT/"web"
    require(read(ROOT/"docs/tel/tel.schema.json") == SCHEMA, "schema drift")
    source = assemble()
    dbpath.parent.mkdir(parents=True,exist_ok=True)
    with connect(dbpath) as db:
        for snapshot in sorted((ROOT/"data/history").glob("*.tel.json.gz")):
            older = loads(gzip.decompress(snapshot.read_bytes()).decode("utf-8"))
            require(older["dataset"] == "literature" and
                    snapshot.name == older["release"] + ".tel.json.gz", "history header mismatch")
            ingest(db,older)
        changed = ingest(db,source)
        doc = export(db,source["release"])
        require(db.execute("PRAGMA integrity_check").fetchone()==("ok",), "integrity error")
        require(not db.execute("PRAGMA foreign_key_check").fetchall(), "link error")
    require(doc["dataset"] == "literature", "cannot publish a fixture")
    cases = scan(doc)
    labels = {t["id"]:t["latin"] for t in doc["taxa"]}
    trees = {t["id"]:Tree(doc,t["id"]) for t in doc["trees"]}
    for tid,tree in trees.items():
        write(output/"data"/(tid+".nwk"), tree.newick(labels)+"\n")
    write(output/"data/catalog.tel.json",pretty(doc))
    write(output/"data/sensitivity.json",pretty(cases))
    csv_file = io.StringIO()
    rows = list(summary(cases))
    writer = csv.DictWriter(csv_file,fieldnames=rows[0].keys(),lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    write(output/"data/sensitivity.csv",csv_file.getvalue())
    data = canonical(dict(doc=doc,experiments=cases,checksum=digest(canonical(doc))))
    art = b64encode((web/"assets/lindman-491.jpg").read_bytes()).decode()
    page = (web/"index.html").read_text()
    for token,value in [
        ("@@STYLE@@",(web/"atlas.css").read_text()),
        ("@@ART@@","data:image/jpeg;base64,"+art),
        ("@@SCRIPT@@","\n".join((web/f).read_text() for f in ["core.js","tree.js","panels.js","lab.js","app.js"])),
        ("@@DATA@@",data.replace("<","\\u003c").replace(">","\\u003e").replace("&","\\u0026"))]:
        require(token in page, f"missing {token}")
        page = page.replace(token,value)
    write(output/"index.html",page)
    return {"release":doc["release"], "inserted":changed, "digest":digest(canonical(doc)),
            **{k:len(v) for k,v in doc.items() if isinstance(v,list)},
            "models":len(cases),"assignments":sum(k["enumerated"] for k in cases),
            "page":str(output/"index.html")}
