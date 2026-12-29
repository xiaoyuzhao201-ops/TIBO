"""Recover and authenticate a G41 full logical table using its frozen G40 base."""

import argparse
import json
import gzip
from hashlib import sha256
from pathlib import Path

from .boundary_results import FIELDS, RESULTS as BASE
from .early_decisions import source
from .sensitivity_results import DIFF, PANELS, RESULTS, STRATEGIES, TAGS
from .systematics import ensure, rows, tsv


def apply_delta(old,edits,width):
    """Keys use the original ordered prefix. An explicitly deleted row cannot be read twice."""
    items={}
    for row in old:
        k=tuple(row[:width])
        ensure(k not in items,"duplicate initial row")
        items[k]=row
    changed=set()
    for op,row in edits:
        k=tuple(row[:width])
        ensure(op in ("delete","replace") and k not in changed,"invalid edit")
        changed.add(k)
        if op=="delete":
            ensure(k in items and not any(row[width:]),"invalid tombstone")
            del items[k]
        else:
            ensure(row!=items.get(k) and any(row[width:]),"empty or redundant edit")
            items[k]=row
    return items


def reconstruct(panel,name):
    ensure(panel in PANELS and name in DIFF,"unknown comparison")
    rank={tag:i for i,tag in enumerate(TAGS)}
    fields=FIELDS[name].split()
    key=name+".tsv.gz"
    def old():
        for r in rows(source(BASE,key)):
            if r["policy"] in STRATEGIES:
                ensure(list(r)==fields,"base schema")
                yield tuple(r.values())
    def additions():
        for r in rows(source(RESULTS,key)):
            ensure(list(r)==["panel","operation",*fields] and r["panel"] in PANELS[1:],"edit schema")
            if r["panel"]==panel:
                yield r["operation"],tuple(r[f] for f in fields)
    table=apply_delta(old(),additions(),DIFF[name])
    content="\t".join(fields)+"\n"+"".join("\t".join(table[k])+"\n" for k in sorted(table,key=lambda k:(rank[k[:2]],*k[2:])))
    ref=json.loads(source(RESULTS,"summary.json").read_text())["panels"][panel]["digests"][key]
    ensure(sha256(content.encode()).hexdigest()==ref,"did not reconstruct "+key)
    return content


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--panel",choices=PANELS)
    parser.add_argument("--table",choices=tuple(DIFF))
    parser.add_argument("--out",type=Path)
    args=parser.parse_args()
    if args.out:
        args.out.mkdir(exist_ok=False,parents=True)
    for panel in (args.panel,) if args.panel else PANELS:
        for table in (args.table,) if args.table else DIFF:
            content=reconstruct(panel,table)
            if args.out:
                (args.out/(panel+"."+table+".tsv.gz")).write_bytes(gzip.compress(content.encode(),mtime=0))
            print(panel,table,content.count("\n")-1,sha256(content.encode()).hexdigest(),flush=True)
