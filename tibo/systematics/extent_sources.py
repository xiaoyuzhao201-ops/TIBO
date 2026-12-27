"""Original branches explaining each full G8 group, never pooled into support scores."""
from collections import Counter,defaultdict
import csv
from io import StringIO
import json

from . import ensure,rows
from .compare import Crossings
from .extent import DIR,CONDITIONS,STUDIES
from .placement import screened
from .tree import Index


def _variants(trees, core, report):
    """The branch sets retained in each treatment, before looking at consensus labels."""
    filtered = {s:(t.screen() if s=="kew4" else set(screened(s,t).pre)) for s,t in trees.items()}
    active = {}
    for mode in CONDITIONS:
        basis, level, rule = mode.split("_")
        held = defaultdict(set)
        for r in report("balanced" if basis=="simultaneous" else "synthesis", level+"_"+rule):
            for side in ("left","right"):
                held[r[side]].update(r[side+"_path"].split(","))
        for s,t in trees.items():
            valid = (core if basis=="prior" else filtered[s]) if s=="kew4" else (
                filtered[s] if level=="screen" else set(t.pre))
            ensure(held[s]<=valid,"discarding an absent branch")
            active[mode,s] = valid-held[s]
    return active


def audit(trees, core, report):
    raw = {s:trees[s] for s in STUDIES}
    active = _variants(raw,core,report)
    joint = Index(rows(DIR/"hierarchy.tsv.gz"))
    universe = list(rows(DIR/"units.tsv.gz"))
    output, witnesses, by_id = [],[],defaultdict(list)
    for s,t in raw.items():
        codes = {r["sample"]:r[s] for r in universe if r[s]}
        ensure(set(codes.values())==t.leaf.keys() and len(codes)==len(t.tips),"incomplete unit mapping")
        splits=t.projected_splits({x:x for x in t.tips})
        cross=Crossings(splits)
        for g in joint.pre:
            if g==joint.root or not joint.children[g]:
                continue
            group = frozenset(codes[u] for u in joint.descendants(g) if u in codes)
            cell = ""
            visible = []
            opposite = []
            support = {}
            if not group:
                status = "absent"
            elif len(group)==1:
                status = "singleton"
            elif len(group)==len(t.tips):
                status = "whole_source"
            elif group in splits:
                status = "displayed"
                cell, = splits[group]
                visible = [mode for mode in CONDITIONS if cell in active[mode,s]]
                support = t.confidence(cell)
            else:
                for alt, path in cross.conflicts(group).items():
                    for k in path:
                        ensure(not any(k in active[mode,s] for mode in CONDITIONS),
                               "G8 cluster conflicts with a retained input")
                        opposite.append(k)
                        witnesses.append(dict(id=g,study=s,opposing=k,
                                shared=min(group&alt),g8_only=min(group-alt),source_only=min(alt-group),
                                support=json.dumps(t.confidence(k),sort_keys=True,separators=(",",":"))))
                status = "crossing" if opposite else "unresolved"
            rec = dict(id=g, study=s, units=joint.n(g), with_source=len(group),
                       complete=int(len(group)==joint.n(g)), status=status, source_node=cell,
                       support=json.dumps(support,sort_keys=True,separators=(",",":")),
                       retained_in=",".join(visible), retained_n=len(visible), conflicts=len(opposite))
            output.append(rec)
            by_id[g].append(rec)

    def same_source(rec):
        return rec["status"]=="displayed" and rec["complete"]
    def consistent(rec):
        return rec["retained_n"]==len(CONDITIONS)
    def hist(pred):
        count=Counter(sum(bool(pred(r)) for r in data) for data in by_id.values())
        return {str(k):count[k] for k in range(5)}
    ensure(len(by_id)==5800 and len(output)==23200,"unexpected clade projection coverage")
    summary=dict(groups=len(by_id), by_source={s:dict(sorted(Counter(
                r["status"] for r in output if r["study"]==s).items())) for s in STUDIES},
            raw_displayed=hist(lambda r:r["status"]=="displayed"), retained_projection=hist(consistent),
            raw_complete=hist(same_source), complete_retained=hist(lambda r:same_source(r) and consistent(r)),
            raw_crossing=hist(lambda r:r["status"]=="crossing"), crossing_pairs=len(witnesses))
    return output, sorted(witnesses,key=lambda r:(r["id"],r["study"],r["opposing"])), summary


def source_audit(c):
    def report(edition,mode):
        return csv.DictReader(StringIO(getattr(c,edition).files[mode+"/conflicts.tsv"]),delimiter="\t")
    return audit(c.trees,c.ena.keep,report)
