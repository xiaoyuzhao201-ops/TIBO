"""Map a TEL extension to portable artifact files and reproduce its placement domains."""
from collections import defaultdict
from . import ROOT
from .systematics import check_file,rows,DATA
from .systematics.insertion import collapse,diagnostics,describe,TESTS
from .systematics.panels import PANELS
from .validate import read,require


def inventory(series):
    name="g"+str(series)
    for item in read(DATA/"extensions"/name/"summary.json")["representatives"]:
        label=item["label"]
        sub="" if label=="solution" else label
        positions=DATA/"positions"/name/sub
        def link(section,owner,file):
            return dict(fit=label,section=section,owner=owner,role=file.name,
                        file=file.relative_to(ROOT).as_posix(),digest=check_file(file))
        for ref in sorted({r[1] for r in PANELS.values()}):
            for suffix in ("-registry.tsv","-positions.tsv.gz","-tree.tsv"):
                yield link("mapping",ref,positions/(ref+suffix))
        for panel in PANELS:
            for suffix in (".json",".tsv"):
                yield link("fit",panel,positions/(panel+suffix))
            for family in ("ports","mobile"):
                for path in sorted((DATA/family/name/sub/panel).iterdir()):
                    if not path.name.startswith("."):
                        yield link(family,panel,path)


def artifacts(base,o,idx,file):
    from .domain_science import path_ok,short
    resources={}
    allowed={v["key"] for v in o["variants"]}
    peers={short(x) for x in o["inputs"] if x!=o["reference"]}
    panels={short(x) for x in o["panels"]}
    needed=set()
    for label in allowed:
        for ref in peers:
            needed.update((label,"mapping",ref,ref+x) for x in ("-registry.tsv","-positions.tsv.gz","-tree.tsv"))
        for p in panels:
            needed.update((label,"fit",p,p+x) for x in (".json",".tsv"))
            if "conditioned" in o:
                needed.update((label,"ports",p,x) for x in ("branches.tsv.gz",p+".tsv.gz","groups.tsv",
                              "summary.json","tests.tsv.gz","tree.tsv.gz","winners.tsv.gz"))
                needed.update((label,"mobile",p,x) for x in ("paths.tsv.gz","scores.tsv.gz","solution.nwk",
                              "summary.json","summary.tsv"))
    for r in rows(file):
        ident=(r["fit"],r["section"],r["owner"],r["role"])
        require(ident in needed and path_ok(r["file"]),"unexpected or repeated placement resource")
        needed.remove(ident)
        obj=(base/r["file"]).resolve()
        require(obj.is_relative_to(base) and obj.is_file() and check_file(obj)==r["digest"],
                "missing or changed placement artifact")
        resources[ident]=obj
    require(not needed,"missing placement resources")
    return resources


def project(o,world,tree,ref,folder,ext):
    from .domain_science import short
    study=short(ref)
    original=world.by[o["reference"]]
    peer=world.by[ref]
    labels={original[u] for u in peer if u in original}
    order,branches,image=collapse(tree,labels)
    ids=folder[study+"-registry.tsv"]
    projections=folder[study+"-positions.tsv.gz"]
    for r,row in zip(branches,rows(folder[study+"-tree.tsv"]),strict=True):
        require({k:str(v) for k,v in r.items()}==row,"invalid projection")
    inverse=defaultdict(set)
    for i,(v,r) in enumerate(zip(tree.pre,rows(projections),strict=True),1):
        require(v==r["node"] and r["edge"]==str(image[v]),"invalid inverse arc")
        inverse[image[v]].add(i)
    queries={}
    for i,(s,r) in enumerate(zip(world.peers[ref].tips,rows(ids),strict=True),1):
        u=r["unit"]
        target=original.get(u,"")
        if target:
            expected=order[target]
        else:
            queries[u]=len(queries)+1
            expected=len(labels)+ext+queries[u]
        require(r["sample"]==s==peer.get(u) and str(i)==r["entry"] and r["anchor"]==target and
                str(expected)==r["local"] and r["query"]==str(queries.get(u,"")) and
                r["record"]==world.occurrence[ref,u],"invalid placement register")
    return queries,inverse


def reproduce(o,idx,world,tree,variant,resources,base,*,ballots=None):
    from .domain_science import short
    label=variant["key"]
    by=defaultdict(dict)
    projected={}
    for item in o["panels"]:
        spec=idx[item]
        ref=spec["reference"]
        panel=short(item)
        study=short(ref)
        folder={k[3]:path for k,path in resources.items() if k[:3]==(label,"mapping",study)}
        if ref not in projected:
            projected[ref]=(*project(o,world,tree,ref,folder,spec["externalCount"]),spec["externalCount"])
        queries,inverse,ext=projected[ref]
        info=read(resources[label,"fit",panel,panel+".json"])
        require(ext==spec["externalCount"] and info["panel"]==panel and info["input"]==spec["files"]["topologies"]["digest"]
                and info["reference_tree"]==variant["files"]["tree"]["digest"]
                and info["materials"]==o["files"]["registry"]["digest"]
                and info["membership"]==check_file(folder[study+"-registry.tsv"]) and
                info["positions"]==len(tree.pre) and info["projected"]==len(inverse) and
                info["queries"]==len(queries),"wrong placement sources")
        file=(base/spec["files"]["manifest"]["file"]).resolve()
        require(file.is_relative_to(base) and file.is_file() and check_file(file)==spec["files"]["manifest"]["digest"],
                "wrong locus register")
        genes={r["locus"] for r in rows(file)}
        require(len(genes)==spec["locusCount"],"wrong locus count")
        seen=set()
        for r in rows(resources[label,"fit",panel,panel+".tsv"]):
            u=r["unit"]
            require(u in queries and u not in seen and r["sample"]==world.by[ref][u] and r["panel"]==panel
                    and r["record"]==world.occurrence[ref,u] and r["query"]==str(queries[u]),"invalid fit record")
            seen.add(u)
            ballot=None if ballots is None else ballots[u][study]
            by[u][panel]=diagnostics(r,genes,inverse,ballot=ballot)
        require(seen==queries.keys(),"missing fit record")
    for u in world.queries:
        sources=by.pop(u)
        panels=list(sources)
        main=[short(k) for k in o["primary"] if short(k) in sources]
        bests=[sources[k]["optima"] for k in main]
        expanded=[v[x] for v in sources.values() for x in TESTS]
        joint=[v[x] for v in sources.values() for x in (*TESTS[:-1],"intersection")]
        sets=dict(primary=set.union(*bests),shared=set.intersection(*bests),
                  all_fits=set.union(*(v["optima"] for v in sources.values())),
                  core=set.intersection(*joint),hull=set.union(*expanded))
        yield {k:str(v) for k,v in describe(u,main,panels,sets,tree).items()}
    require(not by,"wrong supplemental universe")
