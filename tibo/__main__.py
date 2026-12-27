"""Offline TIBO and TEL commands. All data and scripts operate on local files."""
import argparse
from pathlib import Path
import sqlite3
import sys
from . import ROOT
from .build import pretty, write, publish
from .event_ops import EventAlgebra
from .extended import run_model
from .graph import Tree
from .notation import encode, read_document
from .research import RELEASE, assemble_current, upgrade, verify_resources
from .schema import SCHEMA
from .sensitivity import scan, summary
from .store import backup, connect, export, ingest, trace
from .validate import validate,require
from .systematics.query import LATEST, open_index, timeslice


def parser():
    p=argparse.ArgumentParser(prog="python -m tibo",description="Local genetic classifications and TEL evidence")
    p.add_argument("--db",type=Path,help="TEL history database (default build/tibo.sqlite)")
    p.add_argument("--index",type=Path,default=LATEST,help="classification directory (default build/angiosperms)")
    cmds=p.add_subparsers(dest="cmd",required=True)
    for task,desc in (("build","regenerate ten genetic classifications, TEL, models and indices"),
                      ("verify","check local digests, databases, identities, models and TEL round trips"),
                      ("atlas","rebuild the archived r20261226.3 web prototype")):
        cmds.add_parser(task,help=desc).add_argument("--out",type=Path,default=ROOT/("dist" if task=="atlas" else "build"))
    from .atlas import configure
    configure(cmds.add_parser("supplement",help="query, compare or export the G20–G22 classifications"))
    cmds.add_parser("schema",help="regenerate the published JSON Schema")
    cmds.add_parser("experiment",help="list the 72 small sample scenarios")
    q=cmds.add_parser("search",help="exact Chinese, Latin, name IDs, sample and clade search")
    q.add_argument("term")
    from .systematics.integrated import BASES
    from .systematics.integrated import JOINT_BASES
    q=cmds.add_parser("jointfit",help="search all supplemental tips together. Query an old clade, a retained group, MRCA or unit")
    q.add_argument("terms",nargs="*")
    q.add_argument("--basis",choices=JOINT_BASES,default=JOINT_BASES[-1])
    q.add_argument("--offset",type=int,default=0)
    q.add_argument("--limit",type=int,default=25)
    q.add_argument("--members",action="store_true")
    q.add_argument("--newick",action="store_true")
    from .systematics.joint_review import marine_options
    marine_options(cmds.add_parser("marine",help="conditional transition histories, tied regimes and one-entry certificates"))
    q=cmds.add_parser("dense",help="independently fitted G14 subset, coverage, label comparison or branch decision")
    q.add_argument("term",nargs="?",help="node, sample, label, root, omitted or restricted")
    q.add_argument("--members",action="store_true")
    q.add_argument("--limit",type=int,default=40)
    q.add_argument("--offset",type=int,default=0)
    q=cmds.add_parser("compromise",help="multi-study score trade-offs, endpoints and exact weight sensitivity")
    q.add_argument("term",nargs="?",help="supplementary unit, record, study sample or group")
    q.add_argument("--basis",choices=BASES,default=BASES[-1])
    q.add_argument("--variant",help="solution or alternative-N, defaults to all")
    q.add_argument("--panels",help="comma-separated treatment keys, e.g. chen,z24")
    q.add_argument("--weights",help="positive rational weights in the same order, e.g. 60,1")
    for name,desc in (("integrated","all units, strict, conditional, compatible or co-insertion. Look up a clade, MRCA or named comparison"),
                      ("placements","full candidate positions and evidence per unit or focal branch")):
        q=cmds.add_parser(name,help=desc)
        q.add_argument("--basis",choices=BASES,default=BASES[-1])
        q.add_argument("--offset",type=int,default=0)
        q.add_argument("--limit",type=int,default=25)
        modes=q.add_mutually_exclusive_group()
        modes.add_argument("--bundled",choices=("wide","guarded","compatible"),
                           help="co-insert feasible groups on a common edge, conditional on the named domain")
        modes.add_argument("--compatible",action="store_true",help="maximal study support per treatment combination")
        if name=="integrated":
            q.add_argument("terms",nargs="+",help="root, unit, occurrence, clade or reference label")
            modes.add_argument("--conditional",action="store_true",help="conditional supplemental groups only as an addition")
            q.add_argument("--members",action="store_true")
            q.add_argument("--newick",action="store_true")
        else:
            q.add_argument("term",help="record, unit, sample, anchor or internal branch")
            q.add_argument("--unit",help="show a specific supplemental unit at the supplied anchor")
            q.add_argument("--variant",help="solution or alternative-N, defaults to all")
    from .systematics.extent import SCOPES
    for name,desc in (("universe","browse G8 by nuclear occurrence, unit or node, or find a shared group"),
                      ("extent","additional records certain or possible at a G7 ancestor"),
                      ("position","which G7 groups must or may include a peer record")):
        q=cmds.add_parser(name,help=desc)
        if name=="universe":
            q.add_argument("terms",nargs="+",help="root, tbg/tbu/tbm ID or unambiguous nuclear sample code")
        else:
            q.add_argument("term")
            q.add_argument("--mode",choices=SCOPES,default="all")
        if name=="extent":
            q.add_argument("--status",choices=("must","may_only","both"),default="both")
        q.add_argument("--offset",type=int,default=0)
        q.add_argument("--limit",type=int,default=30)
    from .systematics.panels import PANELS
    q=cmds.add_parser("loci",help="exact quartet counts around an internal source edge")
    q.add_argument("--panel",choices=("kew4","candidate",*PANELS),help="defaults to kew4, candidate for i10- keys")
    q.add_argument("term",help="non-root internal node, matching clade ID or resolvable group on the selected reference")
    q.add_argument("--grouped",action="store_true",help="list locus identifiers by split status")
    choice=q.add_mutually_exclusive_group()
    choice.add_argument("--gene",help="show counts, proportions, URL and checksum for one locus")
    choice.add_argument("--all-genes",action="store_true",help="all exact count rows in the selected panel")
    q=cmds.add_parser("concordance",help="cumulative and per-locus comparison of one target against all reference triples")
    q.add_argument("term",nargs="?",help="sample code, permanent unit, occurrence or exact name")
    q.add_argument("--gene",help="one locus ID, e.g. 5257")
    q.add_argument("--panel",choices=("z24","z24raw","z24retained","z24cut"),default="z24")
    q.add_argument("--roster",choices=("controls","contrast"),help="omit to display both")
    q=cmds.add_parser("paired",help="Kew v4 and Z24, same registered materials at 353 matched loci")
    q.add_argument("--gene",help="numeric locus ID, e.g. 4471")
    q.add_argument("--sample",help="registered sample, tbm or tbu code, e.g. s18323")
    q=cmds.add_parser("forest",help="Janssens 2020 within-block trees and marker registry")
    q.add_argument("terms",nargs="*",help="sample, label, block, accession or branch. Several terms request the MRCA")
    q.add_argument("--view",choices=("common","dated"),default="common")
    q.add_argument("--limit",type=int,default=30)
    q.add_argument("--offset",type=int,default=0)
    q.add_argument("--newick",action="store_true",help="include the entire requested component, never join blocks")
    q=cmds.add_parser("plastome",help="Li et al. (2023) plastid tree, inversion marks, coded states and conflicting reports")
    q.add_argument("term",nargs="?",help="sample, accession, taxon label, original branch or inversion mark")
    q=cmds.add_parser("wgd",help="OneKP duplication reports, traceable source evidence and projected branches")
    q.add_argument("term",nargs="?",help="case-sensitive OneKP ID such as SALAα, table number or TEL occurrence")
    q.add_argument("--sample",help="source terminal or 1KP code for its path of reported candidates")
    q=cmds.add_parser("triplet",help="test the implications of eight joint nuclear profiles on three occurrences")
    q.add_argument("terms",nargs=3,help="three tbm IDs or exact source sample codes")
    q.add_argument("--mode",choices=("all","screen_exact","screen_overlap","raw_exact","raw_overlap"),default="all")
    q.add_argument("--basis",choices=("prior","simultaneous","both"),default="both")
    q.add_argument("--details",action="store_true",help="include successive component restrictions")
    q=cmds.add_parser("locate",help="all compatible G4/G5/G9/G10 placements of one external nuclear sample")
    q.add_argument("term",help="registered tbm ID or original sample code")
    q.add_argument("--tree",choices=("inferred","locus","ena","core"))
    q.add_argument("--scheme",choices=("full","exact","screened"),default="full")
    q.add_argument("--offset",type=int,default=0)
    q.add_argument("--limit",type=int,default=40)
    q=cmds.add_parser("names",help="name candidates, accepted reference parents, aliases and children")
    q.add_argument("term")
    q.add_argument("--limit",type=int,default=30)
    q.add_argument("--offset",type=int,default=0)
    for name in ("clade","mrca"):
        q=cmds.add_parser(name,help="sampled parentage and children" if name=="clade" else "compare two or more sampled lineages")
        q.add_argument("--tree",help="inferred (preferred), candidate, locus, ena, balanced, synthesis, core (literal identifiers), genetic (runs), tibo (joint audit), kew4, nuclear, plastid, chen, onekp")
        if name=="clade":
            q.add_argument("term")
            q.add_argument("--limit",type=int,default=40)
            q.add_argument("--offset",type=int,default=0)
        else:
            q.add_argument("terms",nargs="+")
    q=cmds.add_parser("profile",help="source states, placement candidates and evidence for a sampled clade")
    q.add_argument("term")
    q.add_argument("--tree",help="inferred, candidate, locus, ena, balanced, synthesis, core, genetic, tibo or a source tree")
    q=cmds.add_parser("time",help="slice a dated sample tree, before present in Ma")
    q.add_argument("ma",type=float)
    q.add_argument("--model",type=int,required=True,choices=(154,247))
    q.add_argument("--focus",help="dated node ID or study sample")
    q.add_argument("--summary",action="store_true")
    for task in ("validate","ingest","backup","convert","upgrade"):
        q=cmds.add_parser(task,help={"validate":"TEL syntax and semantics, optionally check external resources",
             "ingest":"immutable import","backup":"make and verify a new SQLite backup",
             "convert":"lossless TEL Lines / JSON conversion","upgrade":"migrate a legacy document to a new release"}[task])
        q.add_argument("file",type=Path)
        if task in ("validate","ingest"):
            q.add_argument("--resources",type=Path,help="also verify all external tables relative to this folder")
        if task=="upgrade":
            q.add_argument("new_release")
        if task in ("convert","upgrade"):
            q.add_argument("--format",choices=("lines","json"),required=task=="convert",default="json")
    for task in ("export","trace","event","compare","reconstruct","project","object"):
        q=cmds.add_parser(task,help={"export":"export a TEL release","trace":"evidence for a record",
            "event":"event decomposition including unresolved reports","compare":"compare two case-study taxa and histories",
            "reconstruct":"execute one registered character model","project":"test a sampled node on another case tree",
            "object":"look up a TEL object and its incoming references"}[task])
        q.add_argument("--release",default=RELEASE)
        if task=="export":
            q.add_argument("--format",choices=("lines","json"),default="json")
        elif task=="compare":
            q.add_argument("tree")
            q.add_argument("left")
            q.add_argument("right")
        else:
            q.add_argument("identifier")
        if task=="project":
            q.add_argument("other_tree")
        if task=="reconstruct":
            q.add_argument("--summary",action="store_true")
            q.add_argument("--resources",type=Path,default=ROOT)
    q=cmds.add_parser("timeline",help="relative ages, direct placements and open order questions")
    q.add_argument("--release",default=RELEASE)
    q.add_argument("--tree",help="inline TEL tree ID")
    q.add_argument("--taxon",help="inline TEL taxon ID")
    q=cmds.add_parser("diff",help="compare scientific versions, never biological event counts")
    q.add_argument("old")
    q.add_argument("new",nargs="?",default=RELEASE)
    return p


def show(obj):
    print(pretty(obj),end="")


def output(doc,fmt):
    print(encode(doc) if fmt=="lines" else pretty(doc),end="")


def main():
    cli=parser()
    args=cli.parse_args()
    task=args.cmd
    if task=="supplement":
        from .atlas import run
        return run(cli,args)
    dbpath=args.db or (args.out if task in ("build","verify") else ROOT/"build")/"tibo.sqlite"
    if task in ("build","verify"):
        from .release import build,verify
        show((build if task=="build" else verify)(args.out,dbpath))
    elif task=="atlas":
        show(publish(dbpath,args.out))
    elif task=="schema":
        write(ROOT/"docs/tel/tel.schema.json",pretty(SCHEMA))
    elif task=="experiment":
        show(list(summary(scan(assemble_current()))))
    elif task=="time":
        answer=timeslice(args.ma,args.model,args.focus)
        if args.summary:
            answer.pop("branches")
        show(answer)
    elif task=="names":
        from .systematics.lexicon import relatives
        with open_index(args.index) as q:
            show(relatives(q,args.term,args.limit,args.offset))
    elif task=="jointfit":
        from .systematics.domain_query import integrated
        from .systematics.joint_review import overview
        with open_index(args.index) as q:
            if args.terms:
                show(integrated(q,args.basis,args.terms,members=args.members,offset=args.offset,
                                limit=args.limit,newick=args.newick,jointfit=True))
            else:
                show(overview(q,args.basis))
    elif task=="marine":
        from .systematics.joint_review import history
        with open_index(args.index) as q:
            show(history(q,args))
    elif task=="dense":
        from .systematics.observed_report import query as observed_query
        with open_index(args.index) as q:
            show(observed_query(q,args.term,args.offset,args.limit,args.members))
    elif task=="compromise":
        from .systematics.score_review import query as score_review
        with open_index(args.index) as q:
            show(score_review(q,args.basis,args.term,args.variant,args.panels,args.weights))
    elif task in ("integrated","placements"):
        from .systematics.domain_query import integrated,placements
        with open_index(args.index) as q:
            if task=="integrated":
                show(integrated(q,args.basis,args.terms,args.conditional,args.members,args.offset,args.limit,args.newick,args.compatible,args.bundled))
            else:
                show(placements(q,args.basis,args.term,args.unit,args.variant,args.offset,args.limit,args.compatible,args.bundled))
    elif task in ("universe","extent","position"):
        from .systematics.extent_query import universe,extent,position
        with open_index(args.index) as q:
            if task=="universe":
                show(universe(q,args.terms,args.offset,args.limit))
            elif task=="extent":
                show(extent(q,args.term,args.mode,args.status,args.offset,args.limit))
            else:
                show(position(q,args.term,args.mode,args.offset,args.limit))
    elif task=="loci":
        from .systematics.locus_query import detail
        with open_index(args.index) as q:
            if args.panel in (None,"kew4","candidate"):
                show(detail(q,args.index.parent/"research",args.term,args.gene,args.grouped,args.all_genes,args.panel))
            else:
                from .systematics.panel_query import detail as panel_detail
                show(panel_detail(q,args.index.parent/"research",args.term,args.panel,args.gene,args.grouped,args.all_genes))
    elif task=="concordance":
        from .systematics.transfer import query
        show(query(args.index.parent/"research",args.term,args.gene,args.panel,args.roster))
    elif task=="paired":
        from .systematics.paired import query
        show(query(args.index.parent/"research",args.gene,args.sample))
    elif task=="forest":
        from .janssens import query as forest_query
        show(forest_query(args.terms,args.view,args.limit,args.offset,args.newick))
    elif task=="plastome":
        from .plastome import Panel
        show(Panel().lookup(args.term))
    elif task=="wgd":
        from .polyploidy_report import Reports
        show(Reports(args.index.parent/"research").lookup(args.term,args.sample))
    elif task=="triplet":
        from .systematics.interrogate import triplet
        with open_index(args.index) as q:
            show(triplet(q,args.index,args.terms,args.mode,args.details,args.basis))
    elif task=="locate":
        from .systematics.placement import locate
        with open_index(args.index) as q:
            show(locate(q,args.term,args.scheme,args.offset,args.limit,args.tree))
    elif task=="profile":
        from .profile import Profiles
        with open_index(args.index) as q:
            show(Profiles(q,args.index.parent/"research").detail(args.term,args.tree))
    elif task in ("search","clade","mrca"):
        with open_index(args.index) as q:
            if task=="search":
                show(q.search(args.term))
            elif task=="clade":
                result=q.inspect(args.term,args.tree,args.offset,args.limit)
                node=result["node"]
                report="inference" if node["node"].startswith("i10-") else "loci"
                if (node["source"]=="kew4" and node["node"].startswith(("k4-n","i10-n"))
                    and not node["sample"] and node["parent"] and (args.index.parent/"research"/report/"branches.tsv").is_file()):
                    from .systematics.locus_query import branch_info
                    result["source_loci"]=branch_info(args.index.parent/"research",node["node"])
                if node["source"] in {"nuclear","chen","onekp"} and not node["sample"] and node["parent"]:
                    from .systematics.panel_query import context
                    result["source_loci"]=context(q,args.index.parent/"research",node["source"],node["node"])
                show(result)
            else:
                show(q.compare(args.terms,args.tree))
    elif task in ("validate","convert","upgrade","ingest"):
        doc=read_document(args.file)
        if task in ("validate","ingest"):
            checks=verify_resources(doc,args.resources) if args.resources else None
            status="OK"
            if task=="ingest":
                dbpath.parent.mkdir(parents=True,exist_ok=True)
                with connect(dbpath) as db:
                    status="inserted" if ingest(db,doc) else "unchanged"
            show(dict(status=status,release=doc["release"],dataset=doc["dataset"],tel=doc["tel"],resources=checks))
        else:
            if task=="upgrade":
                doc=validate(upgrade(doc,args.new_release))
            output(doc,args.format)
    else:
        require(dbpath.is_file(),"database missing, run build or provide --db")
        with connect(dbpath) as db:
            if task=="backup":
                backup(db,args.file)
                print("verified",args.file)
            elif task=="diff":
                export(db,args.old)
                export(db,args.new)
                show(db.execute("""SELECT status,kind,id FROM scientific_diff
                    WHERE old_release=? AND new_release=? ORDER BY kind,id""",(args.old,args.new)).fetchall())
            elif task=="trace":
                show(trace(db,args.release,args.identifier))
            else:
                doc=export(db,args.release)
                if task=="timeline":
                    from .timeline import timeline
                    show(timeline(doc,args.tree,args.taxon))
                elif task=="export":
                    output(doc,args.format)
                elif task=="compare":
                    show(EventAlgebra(doc).compare_taxa(args.tree,args.left,args.right))
                elif task=="event":
                    model=EventAlgebra(doc).decompose(args.identifier)
                    model["reports"]=[r for r in doc.get("structures",[]) if set(r.get("events",()))&set(model["events"])]
                    model["claims"]=[e for e in doc["events"] if e["id"] in model["events"]]
                    show(model)
                elif task=="project":
                    tid=next((r["tree"] for r in doc["nodes"] if r["id"]==args.identifier),None)
                    require(tid,"unknown source node")
                    show(Tree(doc,tid).project(args.identifier,Tree(doc,args.other_tree)))
                elif task=="reconstruct":
                    require("reconstructions" in doc,"no registered models in this revision")
                    res=run_model(doc,args.identifier,args.resources)
                    if args.summary and res.get("method")=="joint_binary":
                        res["profiles"]=len(res.pop("settings"))
                    elif args.summary:
                        res["coded"]=len(res.pop("observed_tips"))
                        res["root_states"]=res["nodes"][res["root"]]
                        for key in ("nodes","edges"):
                            res.pop(key)
                        for event in res.get("origins",{}).values():
                            event.pop("edges")
                    show(res)
                else:
                    obj=next((r for records in doc.values() if isinstance(records,list) for r in records
                              if r["id"]==args.identifier),None)
                    require(obj,"unknown TEL ID")
                    inbound=db.execute("SELECT subject,predicate FROM links WHERE release=? AND object=? ORDER BY subject,predicate",
                                       (args.release,args.identifier)).fetchall()
                    show(dict(record=obj,incoming=inbound))


if __name__=="__main__":
    try:
        main()
    except (ValueError,OSError,sqlite3.Error,EOFError) as e:
        print("TIBO",e,file=sys.stderr)
        sys.exit(1)
