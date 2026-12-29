"""G41. Exact single-panel replacements with lossless changes to G40 marginals."""

import argparse
import csv
import io
import gzip
from collections import Counter, defaultdict
from hashlib import sha256
from pathlib import Path

from .benchmark import deliver
from .boundary_input import Design, FOCUS, LAYERS
from .boundary_logic import requirements
from .boundary_results import assemble, exchange, RESULTS as ORIGINAL, FIELDS
from .boundary_scores import SCORES as BASE
from .early_decisions import source
from .sensitivity_counts import HOME, REPLACE, VERSION
from .sensitivity_scores import SCORES
from .systematics import dump, ensure, rows

RESULTS=HOME/"results"
INDEPENDENT=HOME/"constraints/results"
PANELS=("g40",*REPLACE)
STRATEGIES=("split","split_deferred","split_exclude")
TAGS=tuple((layer,p) for layer in LAYERS for p in STRATEGIES)
DIFF={"members":3,"marginals":3,"variables":4,"trees":3,"witness":3}


def block_source(panel):
    ensure(panel in PANELS,"unknown panel")
    return source(BASE,"blocks.tsv.gz") if panel=="g40" else source(SCORES,panel+".blocks.tsv.gz")


def lines(body):
    return csv.DictReader(io.StringIO(body),delimiter="\t")


def keytable(body,width):
    stream=csv.reader(io.StringIO(body),delimiter="\t")
    header=next(stream)
    saved={}
    for row in stream:
        key=tuple(row[:width])
        ensure(key not in saved and len(row)==len(header),"ambiguous panel result")
        saved[key]=row[width:]
    return saved


def differences(base,current,out,panel,width):
    """A tombstone is explicit. Unchanged rows are inherited only for the same layer and policy."""
    old=keytable(base,width)
    for k,v in keytable(current,width).items():
        if old.pop(k,None)!=v:
            out.write("\t".join([panel,"replace",*k,*v])+"\n")
    for k,v in sorted(old.items()):
        out.write("\t".join([panel,"delete",*k,*([""]*len(v))])+"\n")


def compare_base(tables):
    """Check that restriction to three policies has not changed the frozen G40 study."""
    for name in (*DIFF,"summary","conflicts","cross","deferred","paths","new","movements"):
        key=name+".tsv"
        if key not in tables:
            key+=".gz"
        p=source(ORIGINAL,key)
        with (gzip.open(p,"rt") if key.endswith(".gz") else p.open()) as data:
            index=0 if name=="cross" else 1
            stream=iter(io.StringIO(tables[key]))
            ensure(next(data)==next(stream),"G40 header")
            for line in data:
                if line.split("\t",index+1)[index] in STRATEGIES:
                    ensure(next(stream,None)==line,"G40 base changed "+key)
            ensure(next(stream,None) is None,"extra base row")


def reference(name):
    expected=next(v for v in rows(INDEPENDENT/"manifest.tsv") if v["file"]==name)
    p=INDEPENDENT/name
    body=gzip.decompress(p.read_bytes()) if p.suffix==".gz" else p.read_bytes()
    ensure(sha256(body).hexdigest()==expected["sha256"] and body.count(b"\n")==int(expected["rows"])+1,
           "independent readback "+name)
    return rows(p)


def changes(cases):
    """Compare exact member IDs. An impossible condition has no tree and no retained set."""
    lines_out=["layer\tpolicy\tfeasible_panels\tlocked\tbase_new\tany_new\talways_unique\talways_identical"]
    stable=set()
    transitions=set()
    for layer,p in TAGS:
        current=[cases[k][layer,p] for k in PANELS]
        applicable=sum(s is not None for s in current)
        locked=next(int(r["unique"])-int(r["newly_unique"]) for r in rows(source(ORIGINAL,"summary.tsv"))
                    if r["layer"]==layer and r["policy"]=="baseline")
        counts=[""]*4
        if applicable==len(PANELS):
            first=current[0]
            every=set.intersection(*(set(v) for v in current))
            any_new=set.union(*(set(v) for v in current))
            same={n for n in every if all(v[n]==first[n] for v in current)}
            stable.update((layer,p,n,first[n]) for n in same)
            counts=[len(first),len(any_new),len(every),len(same)]
        if current[0] is not None:
            first=current[0]
            for panel,other in zip(PANELS[1:],current[1:],strict=True):
                if other is None:
                    continue
                for n in first.keys()|other.keys():
                    if first.get(n)!=other.get(n):
                        why="new_unique" if n not in first else "lost_unique" if n not in other else "different"
                        transitions.add((panel,layer,p,n,why,first.get(n,""),other.get(n,"")))
        lines_out.append("\t".join(map(str,[layer,p,applicable,locked,*counts])))
    text="\n".join(lines_out)+"\n"
    ensure(list(lines(text))==list(reference("summary.tsv")),"incorrect treatment summary")
    ensure(stable=={tuple(r.values()) for r in reference("stable.tsv.gz")},"unstable memberships")
    ensure(transitions=={tuple(r.values()) for r in reference("transitions.tsv.gz")},"unique transitions")
    return text,stable,transitions


def run(out=None,full=None):
    d=Design()
    profiles={}
    ledgers={}
    changes_out={}
    for name in (*DIFF,"summary","cross","deferred","paths","new","movements"):
        stream=changes_out[name]=io.StringIO()
        stream.write("panel\t"+("operation\t" if name in DIFF else "")+"\t".join(FIELDS[name].split())+"\n")
    focus={(r["panel"],r["layer"],r["policy"]):r for r in reference("focus.tsv")}
    for panel in PANELS:
        print(panel,flush=True)
        tables,meta=assemble(d,requirements(block_source(panel)),STRATEGIES,False)
        verified=exchange(tables,INDEPENDENT/panel)
        if panel=="g40":
            original=tables
            compare_base(original)
        ledgers[panel]={"cross":meta["cross"],"rows":meta["rows"],"verified":verified,
                       "digests":{k:sha256(v.encode()).hexdigest() for k,v in tables.items()}}
        if full:
            deliver(full/panel,tables)
        values=profiles[panel]={}
        for r in lines(tables["summary.tsv"]):
            tag=r["layer"],r["policy"]
            feasible=r["feasible"]=="1"
            ensure(focus[panel,*tag]["feasible"]==r["feasible"],"inconsistent feasibility")
            values[tag]={} if feasible else None
        ensure(set(values)==set(TAGS),"missing strategies")
        for r in lines(tables["members.tsv.gz"]):
            tag=r["layer"],r["policy"]
            if r["low"]==r["high"] and r["locked"]=="0":
                values[tag][r["node"]]=r["low"]
            if r["node"]==FOCUS:
                ref=focus[panel,*tag]
                ensure(all(r[k]==ref[k] for k in ("min_units","max_units","low","high")),"wrong focus")
        for r in lines(tables["marginals.tsv.gz"]):
            if r["node"]==FOCUS:
                ref=focus[panel,r["layer"],r["policy"]]
                ensure(ref["ways"]==r["ways_after"] and (int(ref["original_362"])==1)==(r["fixed_extra_in"]=="0"),
                       "focus extension mismatch")
        for name,stream in changes_out.items():
            key=name+".tsv"
            if key not in tables:
                key+=".gz"
            if name in DIFF:
                if panel!="g40":
                    differences(original[key],tables[key],stream,panel,DIFF[name])
            else:
                read=io.StringIO(tables[key])
                next(read)
                for line in read:
                    stream.write(panel+"\t"+line)
        del tables
    summary,stable,transitions=changes(profiles)
    files={a+(".tsv" if a in ("summary","deferred","paths") else ".tsv.gz"):s.getvalue() for a,s in changes_out.items()}
    files["persistence.tsv"]=summary
    files["summary.json"]=dump({"version":VERSION,"panels":ledgers,"stable_rows":len(stable),"transitions":len(transitions)})
    return deliver(out or RESULTS,files,out is None)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,help="write a new compact product, default verifies")
    p.add_argument("--full",type=Path,help="also export all six full results to new folders")
    args=p.parse_args()
    print(run(args.out,args.full))
