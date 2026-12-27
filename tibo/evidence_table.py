"""Explicit, checksum-bound observations and event reports on linked branches."""
from collections import Counter
from pathlib import PurePosixPath
from .systematics import rows,check_file
from .validate import require


def declarations(doc,idx):
    seen={}
    for e in doc["evidence"]:
        for r in e.get("records",()):
            key=r["file"]
            path=PurePosixPath(key)
            require(not path.is_absolute() and path.parts and ".." not in path.parts and
                    path.as_posix()==key and ":" not in key and "\\" not in key,
                    "unsafe evidence table path")
            require(seen.setdefault(key,r["digest"])==r["digest"],"inconsistent evidence table digests")
    codes=set()
    for e in doc["events"]:
        if "lineage" not in e:
            continue
        lineage=idx[e["lineage"]]
        require(lineage.get("anchor") and lineage.get("genealogy"),"reported branch needs a linked lineage")
        key=(e["source"],e["reportedAs"])
        require(key not in codes,"repeated event code within a source")
        codes.add(key)
        require(any(idx[k]["source"]==e["source"] and idx[k]["stance"]=="support" for k in e["evidence"]),
                "event source must directly support its report")
        require(not any(a["event"]==e["id"] for a in doc["placements"]),
                "external lineage event cannot silently move to an inline tree")


def verify_tables(doc,cache,lines,base):
    counts={}
    digests={}
    for ev in doc["evidence"]:
        for rec in ev.get("records",()):
            name=rec["file"]
            field=rec["column"]
            key=(name,field)
            if key not in counts:
                path=(base/name).resolve()
                require(path.is_relative_to(base) and path.is_file(),"missing or escaped evidence table")
                if name not in digests:
                    digests[name]=check_file(path)
                c=Counter()
                for r in rows(path):
                    require(field in r,"missing evidence column")
                    c[r[field]]+=1
                counts[key]=c
            require(digests[name]==rec["digest"],"changed evidence table")
            require(counts[key][rec["equals"]]==rec["rows"],"incorrect evidence selection")
    for event in doc["events"]:
        if "lineage" in event:
            line=lines[event["lineage"]]
            t=cache[line["genealogy"]][0]
            require(t.parent[line["anchor"]],"root has no incoming branch in its recorded tree")
