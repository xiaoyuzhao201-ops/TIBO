"""Versioned offline release. The web prototype has its own historical publisher."""
from collections import Counter
from contextlib import closing
from pathlib import Path
import sqlite3

from jsonschema import Draft202012Validator
from . import ROOT
from .build import write,pretty
from .extended import run_model
from .fieldwork import alternatives,experiments,influence,four_states,execute
from .graph import Tree
from .lifeform import sensitivity as lifeform_check
from .notation import encode, read_document
from .research import assemble_current, linked, RELEASE, verify_resources
from .schema import SCHEMA
from .sensitivity import scan,summary
from .store import ingest,connect,export,digest
from .systematics import rows,tsv,check_file,DATA
from .systematics.classify import Classification
from .systematics.output import publish_classification
from .validate import canonical,require,read


def database(dbpath,doc):
    dbpath=Path(dbpath)
    dbpath.parent.mkdir(parents=True,exist_ok=True)
    with connect(dbpath) as db:
        for p in sorted((DATA/"history").glob("*.tel.json.gz")):
            old=read_document(p)
            require(old["dataset"]=="literature" and p.name==old["release"]+".tel.json.gz","history drift")
            ingest(db,old)
        ingest(db,doc)
        require(db.execute("PRAGMA integrity_check").fetchone()==("ok",) and
                not db.execute("PRAGMA foreign_key_check").fetchall(),"corrupt scientific database")
        current=export(db,doc["release"])
        require(current==doc,"release export changed content")
        return current


def publish_science(out,dbpath,c):
    from .revisions import verify_diagnostics
    verify_diagnostics(out.parent/"angiosperms/core")
    verify_diagnostics(out.parent/"angiosperms/ena")
    Draft202012Validator.check_schema(SCHEMA)
    require(read(ROOT/"docs/tel/tel.schema.json")==SCHEMA,"published schema drift")
    compiled=assemble_current()
    verify_resources(compiled)
    doc=database(dbpath,compiled)
    files={}
    def emit(name,body):
        write(out/name,body)
        files[name]=check_file(out/name)
    from .systematics.locus_report import publication as locus_outputs
    for name,body in locus_outputs(out.parent/"angiosperms"/"ena"):
        emit(name,body)
    from .systematics.inference_report import publication as inferred_outputs
    for name,body in inferred_outputs(out.parent/"angiosperms"/"inferred"):
        emit(name,body)
    from .systematics.panel_report import publication as panel_outputs
    for name,body in panel_outputs(c):
        emit(name,body)
    from .systematics.paired import publication as pair_outputs
    for name,body in pair_outputs():
        emit(name,body)
    from .systematics.transfer import publication as concordance_outputs
    for name,body in concordance_outputs(c):
        emit(name,body)
    from .polyploidy_report import publication as duplication_outputs
    for name,body in duplication_outputs(c):
        emit(name,body)
    emit("current.tel.json",pretty(doc))
    emit("current.tel",encode(doc))
    from .timeline import timeline
    emit("event-time.json",pretty(timeline(doc)))
    require(read_document(out/"current.tel")==doc,"TEL Lines round trip")
    labels={r["id"]:r["latin"] for r in doc["taxa"]}
    for tree in doc["trees"]:
        key=tree["id"]
        emit(f"trees/{key}.nwk",Tree(doc,key).newick(labels)+"\n")
    cases=scan(doc)
    emit("ma-sensitivity.tsv",tsv(summary(cases)))
    emit("ma-histories.json",pretty(cases))
    cache,matrices=linked(doc)
    from .plastome import publication as plastome_outputs
    from .janssens import publication as local_outputs
    for name,body in plastome_outputs(doc,c,matrices):
        emit(name,body)
    for name,body in local_outputs():
        emit(name,body)
    from .joint_resources import families
    from .joint_science import check_result,diagnostics
    joint=families(doc,cache,matrices,ROOT)
    del cache
    cohort=joint["joint.main"]
    joint_grid=list(cohort.grid())
    emit("joint-classes.tsv",tsv(joint_grid))
    for path,body in diagnostics(cohort):
        emit(path,body)
    from .clock_model import summaries
    from .casebridge import publication,state_table
    for name,content in publication(doc,c):
        emit(name,content)
    emit("time-map.tsv",tsv(dict(source_node=r["source_node"],id=r["id"]) for r in
        rows(DATA/"dates"/"tree.tsv.gz") if r["source_node"]))
    clocks=[]
    resolved={}
    records=[]
    for m in doc["reconstructions"]:
        k=m["id"]
        if k in joint:
            result=joint[k].compute(m)
            check_result(result)
        else:
            result=(execute(m,matrices[m["matrix"]]) if "matrix" in m else run_model(doc,k))
        emit(f"models/{k}.json",pretty(result))
        records.extend(state_table(m,result))
        if m["method"]=="binary_refinements":
            resolved[k]=result
        if m["method"]=="symmetric_ctmc":
            clocks.extend(summaries(result))
    emit("case-states.tsv",tsv(records))
    emit("clock.tsv",tsv(clocks))
    from .soft_science import grid,verify_classes
    verify_classes(resolved)
    aligned={s["id"]:matrices.pop(s["id"]) for s in doc["matrices"] if "sourceMatrix" in s}
    soft=list(grid(aligned))
    emit("refinement-classes.tsv",tsv(soft))
    matrices={s["id"]:matrices[s["id"]] for s in doc["matrices"] if s["format"]=="habitat-tsv-1"}
    profiles=list(experiments(matrices))
    contrasts=list(alternatives(matrices,c))
    masked=list(influence(matrices))
    modes=four_states(matrices["matrix.chen"])
    emit("habitat.tsv",tsv(profiles))
    emit("topology.tsv",tsv(contrasts))
    emit("masked-tip.tsv",tsv(masked))
    extra,clock_extra=lifeform_check(matrices,c)
    emit("lifeform-test.tsv",tsv(extra))
    emit("lifeform-clock.tsv",tsv(clock_extra))
    emit("chen-four.json",pretty(modes))
    emit("chen-four.tsv",tsv(dict(mode=k,coded=r["coded"],cost=r["cost"],histories=r["count"],
         gains_losses_count=" ".join(f"{x['gains']}/{x['losses']}x{x['histories']}" for x in r["spectrum"]))
         for k,r in modes.items()))
    emit("event-register.tsv",tsv(dict(id=e["id"],level=e["level"],knowledge=e["knowledge"],
        title=e["title"]["zh"],claim=e["claim"]["zh"],gap=e["gap"]["zh"],
        evidence=",".join(e["evidence"])) for e in doc["events"]))
    report=dict(release=doc["release"],tel=doc["tel"],dataset=doc["dataset"],
        digest=digest(canonical(doc)),counts={k:len(v) for k,v in doc.items() if type(v)==list},
        knowledge=dict(Counter(e["knowledge"] for e in doc["events"])),
        models=dict(ma=len(cases),enumerated=sum(m["enumerated"] for m in cases),
             habitat=len(profiles),topology=len(contrasts),masked=len(masked),four_state=len(modes),
             soft_settings=len({tuple(r[k] for k in ("matrix","field","scope","root","gain","loss")) for r in soft}),
             refinement_classes=len(soft),joint_classes=len(joint_grid),
             joint_settings=len({tuple(r[k] for k in ("mode","field","scope","root","gain","loss")) for r in joint_grid}),
             lifeform=len(extra),lifeform_clocks=len(clock_extra)//2),
        inputs={p.relative_to(ROOT).as_posix():check_file(p) for p in sorted(DATA.rglob("*"))
                if p.is_file() and not p.name.startswith(".") and p.suffix in (".tsv",".gz",".json",".psv",".nwk",".txt")},
        outputs=files)
    if doc.get("researchBundles"):
        from .study_release import FOLDER, JSON_FILE, LINES_FILE, stats
        from .study_files import INVENTORY
        report["studies"]=stats(doc)
        for key in [INVENTORY,*(FOLDER+"/"+f for f in (JSON_FILE,LINES_FILE,"manifest.json")),
                    *(f["file"] for f in doc["evidenceFiles"])]:
            report["inputs"][key]=check_file(ROOT/key)
    write(out/"manifest.json",pretty(report))
    return report


def build(output,dbpath):
    out=Path(output)
    old=publish_classification(out/"classification")
    expanded=Classification("kew4")
    current=publish_classification(out/"angiosperms",expanded)
    from .systematics.lexicon import build as index_names
    names=index_names(out/"angiosperms"/"reference")
    report=publish_science(out/"research",dbpath,expanded)
    indices=("classification/tibo.sqlite","angiosperms/tibo.sqlite","angiosperms/reference/names.sqlite")
    write(out/"indices.json",pretty({name:check_file(out/name) for name in indices}))
    return dict(release=report["release"],tel=report["tel"],digest=report["digest"],
                working=current["inferred"]["release"],registered=current["ena"]["release"],extent=current["extent"]["release"],balanced=current["balanced"]["release"],synthesis=current["synthesis"]["release"],literal=current["core"]["release"],samples=current["subjects"]["inferred"]["samples"],
                expanded={k:v["overview"] for k,v in current["integrated"].items()},
                runs=current["genetic"]["release"],
                joint=current["release"],
                previous=old["release"],reference_names=names["scope"]["within"],events=report["knowledge"],models=report["models"],
                output=str(out.resolve()))


def verify(output,dbpath):
    out=Path(output)
    counts={}
    indices=read(out/"indices.json")
    require(set(indices)=={"classification/tibo.sqlite","angiosperms/tibo.sqlite","angiosperms/reference/names.sqlite"},
            "missing index digest")
    for key,sha in indices.items():
        require(check_file(out/key)==sha,"cached SQL index drift "+key)
    for name in ("classification","angiosperms","research"):
        folder=out/name
        meta=read(folder/"manifest.json")
        for where,root in (("inputs",ROOT),("outputs",folder)):
            for key,value in meta.get(where,{}).items():
                path=(root/key).resolve()
                require(path.is_relative_to(root.resolve()) and check_file(path)==value,"file drift "+key)
        counts[name]=len(meta["outputs"])
        if name=="research":
            continue
        with closing(sqlite3.connect((folder/"tibo.sqlite").resolve().as_uri()+"?mode=ro",uri=True)) as db:
            require(db.execute("PRAGMA integrity_check").fetchone()==("ok",),"genetic database integrity")
            require(db.execute("select payload from info where key='manifest'").fetchone()[0]==pretty(meta),
                    "database does not match classification manifest")
            require(db.execute("select count(*) from hierarchy").fetchone()[0]==meta["subjects"]["tibo"]["nodes"],
                    "incomplete classification")
            if "genetic" in meta:
                from .systematics.extent_view import validate_index
                validate_index(db)
                from .systematics.integrated import validate_index as check_expanded
                check_expanded(db)
                from .systematics import DERIVATIONS
                for study in DERIVATIONS:
                    require(db.execute(f"select count(*) from {study}_hierarchy").fetchone()[0]==
                            meta["subjects"][study]["nodes"],"incomplete genetic hierarchy")
    doc=read_document(out/"research/current.tel.json")
    from .revisions import verify_diagnostics
    verify_diagnostics(out/"angiosperms/core")
    verify_diagnostics(out/"angiosperms/ena")
    require(doc["release"]==RELEASE and doc==read_document(out/"research/current.tel")==assemble_current(),
            "TEL artifacts differ")
    require(digest(canonical(doc))==meta["digest"],"release digest")
    require(Path(dbpath).is_file(),"missing research database")
    with connect(dbpath) as db:
        require(export(db,RELEASE)==doc,"SQLite roundtrip")
        require(db.execute("PRAGMA integrity_check").fetchone()==("ok",) and
                not db.execute("PRAGMA foreign_key_check").fetchall(),"scientific database integrity")
        releases=[k for k, in db.execute("select id from releases order by id")]
        frozen={p.name.removesuffix(".tel.json.gz"):p for p in (DATA/"history").glob("*.tel.json.gz")}
        require(set(frozen)<=set(releases),"missing TEL history")
        for k in releases:
            restored=export(db,k)
            if k in frozen:
                require(restored==read_document(frozen[k]),"frozen history mismatch "+k)
    from .systematics.lexicon import validate as validate_names
    scope=validate_names(out/"angiosperms"/"reference"/"names.sqlite")
    return dict(files=counts,releases=releases,links=verify_resources(doc),names=scope,status="OK")
