"""Publish candidate sets, exact insertion bounds and a conservative all-unit hierarchy.

Compare published single-study trees only after construction. Numeric candidate
bounds describe supplements relative to an anchor position. A new version
never overwrites the hierarchy that supplied the original anchor set.
"""
import argparse
from collections import Counter
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE),str(HERE.parent)]
from tibo.systematics import DATA,rows,dump,tsv,ensure,check_file
from tibo.systematics.tree import Index
from tibo.systematics.insertion import register,choices,describe,coverage,unpack
from tibo.systematics.extensions import Universe,limits,anchor_map,fixed,agreed
from tibo.validate import read
from score_loci import writer

TREATMENTS=("primary","all_fits","hull")


def stores(path,table):
    with writer(path) as f:
        first=True
        for r in table:
            if first:
                f.writerow(r.keys())
                first=False
            f.writerow(r.values())
    ensure(not first,"empty "+path.name)


def files(base,positions,series):
    yield "solution",base/"scores/candidate.tsv.gz",positions
    if series==11:
        from crown_series import latest,variants
        from score_inferred import flowering
        from replay_inference import topology
        for label,file in variants(latest(base)):
            folder=positions/label
            t=topology(file)
            table,_=flowering(t,series=series)
            path=base/"scores/candidate.tsv.gz" if label=="solution" else folder/"anchor.tsv.gz"
            for a,b in zip(rows(path),table.values(),strict=True):
                ensure(all(a[k]==b[k] for k in ("id","parent","sample")),"tied optimum differs from reference")
            if label!="solution":
                yield label,path,folder


def boundary_records(t,domain,keys,basis,keep):
    for v,pair in limits(t,domain):
        mask=keys[v]
        if mask in basis:
            keep[mask]=pair
        lo,hi,stem_lo,stem_hi=pair
        yield dict(node=v,screened=basis.get(mask,("",""))[1],
                   strict_min=lo.bit_count(),strict_max=hi.bit_count(),incl_min=stem_lo.bit_count(),incl_max=stem_hi.bit_count(),
                   d_min=hex(lo),d_max=hex(hi),i_min=hex(stem_lo),i_max=hex(stem_hi))


def study(dest,base,positions,series,extent=None):
    units,records=register(extent)
    universe=Universe(units,extent)
    source=extent or DATA/"extent"
    basis=None
    audit=[]
    tests={k:[] for k in TREATMENTS}
    for label,file,folder in files(base,positions,series):
        t=Index(rows(file))
        keys=anchor_map(t,universe.labels)
        if basis is None:
            hierarchy=Index(rows(base/"hierarchy.tsv.gz"))
            basis={keys[r["source"]]:(r["source"],r["id"]) for r in hierarchy.records.values()}
            ensure(len(basis)==len(hierarchy.pre),"duplicate anchor sets")
            record_map={r["record"]:r["sample"] for r in records.values() if r["focal"]}
            identities=anchor_map(hierarchy,{r:universe.labels[s] for r,s in record_map.items()})
            ensure(all(identities[j]==m for m,(k,j) in basis.items()),"screened anchor hierarchy changed")
        table=[describe(*item,t) for item in choices(folder,t,check_file(file),units,records,source/"roster.tsv.gz")]
        ensure([r["unit"] for r in table]==universe.queries,"inconsistent supplementary register")
        stores(dest/(label+"-choices.tsv.gz"),table)
        stats=coverage(table)
        audit.append(dict(label=label,anchor=check_file(file),**stats))
        print(label,stats,flush=True)
        for key in TREATMENTS:
            domain=[unpack(r[key]) for r in table]
            proof={}
            traces=boundary_records(t,domain,keys,basis,proof)
            if key=="hull":
                stores(dest/(label+"-bounds.tsv.gz"),traces)
            else:
                for _ in traces:
                    pass
            ensure(proof.keys()==basis.keys(),"missing anchor in an alternative fit")
            tests[key].append(proof)
    treatments=[]
    for key,alternatives in tests.items():
        results=list(universe.decisions(basis,alternatives))
        decisions=[r for r,_ in results]
        stores(dest/(key+"-decisions.tsv.gz"),decisions)
        table=list(universe.hierarchy(results))
        tree=Index(table)
        ensure(set(tree.tips)==units.keys() and len(tree.pre)==len(tree.tips)+
               sum(r["decision"]!="peer_crossing" for r in decisions),"incomplete or duplicate unit tree")
        for r,group in results:
            if r["decision"]!="peer_crossing":
                ensure(group==set(tree.descendants(r["id"])),"candidate has different descendants")
        if key=="hull":
            stores(dest/"hierarchy.tsv.gz",table)
            def summary():
                for mask,(source,uid) in basis.items():
                    data=[trial[mask] for trial in alternatives]
                    witnesses=agreed(data)
                    yield dict(anchor=source,anchor_id=uid,anchors=mask.bit_count(),
                        distinct_images=len(witnesses),universal=",".join(hex(i) for i in sorted(witnesses)),
                        priority=";".join(witnesses.values()),max_crossings_d=max((a^b).bit_count() for a,b,_,_ in data),
                        max_crossings_i=max((c^d).bit_count() for _,_,c,d in data))
            stores(dest/"anchors.tsv.gz",summary())
        retained=[r for r in decisions if r["decision"]=="retained"]
        report=dict(treatment=key,candidates=len(results)-1,retained=len(retained),
              omitted_crossing=sum(r["decision"]=="peer_crossing" for r in decisions),
              with_queries=sum(bool(r["additions"]) for r in retained),
              terminal_extensions=sum(r["anchors"]==1 for r in retained),
              shared_g8=sum(r["previous"] for r in retained),
              new_vs_g8=sum(not r["previous"] for r in retained),
              nodes=len(tree.pre),multifurcations=sum(len(v)>2 for v in tree.children.values()),
              largest_fan=max(map(len,tree.children.values())))
        treatments.append(report)
        print(report,flush=True)
    (dest/"summary.json").write_text(dump(dict(method="edge-domain-1",anchor_series=series,
        hierarchy=check_file(base/"hierarchy.tsv.gz"),terminal_order="unit_id_ascending",
        unit_table=check_file(source/"units.tsv.gz"),representatives=audit,
        sampled_units=len(units),observations=len(records),anchor_nodes=len(basis),treatments=treatments)))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("series",type=int,choices=(10,11))
    p.add_argument("--archive",type=Path)
    p.add_argument("--positions",type=Path)
    p.add_argument("--output",type=Path)
    p.add_argument("--verify",type=Path)
    a=p.parse_args()
    folder="g"+str(a.series)
    base=a.archive or DATA/("inference" if a.series==10 else "regraft")
    positions=a.positions or DATA/"positions"/folder
    archived=a.verify or DATA/"extensions"/folder
    ensure(not (a.verify and a.output),"supply either --output or --verify")
    with TemporaryDirectory() as d:
        dest=a.output or Path(d)/"candidate"
        dest.mkdir()
        study(dest,base,positions,a.series)
        if not a.output:
            ensure({f.name:check_file(f) for f in dest.iterdir()}=={f.name:check_file(f) for f in archived.iterdir()},
                   "all-unit archive differs")
            print("all extension files matched")


if __name__=="__main__":
    main()
