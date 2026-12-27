"""TEL assertions about conditional joint fits and transition-count sets.

A tree shared by the projections is a witness. The intersection of clades
over all displaying trees is a different object. The screened hierarchy
need not itself display the original projections.
"""
from collections import Counter,defaultdict
from math import gcd
from pathlib import Path
import re
from .catalog import pair
from .domain_science import Mapping,path_ok,short
from .inference_science import resource
from .locus_science import checked_paths
from .systematics import DATA,rows,check_file
from .systematics.tree import Index
from .systematics.common import mapped,Profile,strict
from .systematics.compare import signature
from .systematics.extensions import peer_test
from .systematics.focus_profile import FOCUS
from .systematics.joint_review import CASES,OLD,TRIALS,FOLDER
from .validate import require,read

AREA=DATA/"jointfit"
ECOLOGY=DATA/"marine"
METRICS=("marine.binary","immersed.binary","author.form")
PATHS=dict(summary="summary.json",initial="initial.nwk",solution="solution.nwk",
           rounds="rounds.tsv",positions="choices.tsv.gz",scores="scores.tsv.gz")
KERNEL=dict(consensus="summary.json",kernel="kernel.tsv.gz",alternatives="optional.tsv.gz",ties="ties.tsv.gz")
TRAITS=("coding","profile","binary","ratios","four")
EXTRAS=("masked","triples")
DIAGNOSTICS=("single","offshoots","certificate","example","relaxed","projected","sides",
             "support","counts","paired","pairsSummary")


def studies(doc):
    return {r["id"]:r for name in ("genealogies","ensembles","extensions","assemblies","extents","matrices","traits","reconstructions")
            for r in doc.get(name,())}


def artifacts(r):
    files=list(r["files"].values())
    for v in r["trials"]:
        files.extend(v["files"].values())
        files.extend(x["tree"] for x in v.get("projections",()))
    paths={a["file"] for a in files}
    require(len(paths)==len(files) and all(map(path_ok,paths)),"reused or unsafe study resource")


def declarations(doc,idx):
    for r in doc.get("assemblies",()):
        artifacts(r)
        e=idx[r["domains"]]
        t=idx[r["consensus"]]
        n=r["units"]
        m=r["supplements"]
        require(r["reference"]==e["focal"] and r["panels"]==e["primary"] and "conditioned" in e
                and n==t["sampleCount"]==idx[e["consensus"]]["sampleCount"]
                and n-m==idx[r["reference"]]["sampleCount"] and 0<m<n
                and t["scope"]=="derived" and n+1+r["groups"]==t["nodeCount"]
                and r["groups"]<=r["shared"]<=n-2 and t["sampleDigest"]==idx[e["consensus"]]["sampleDigest"]
                and {r["reference"],e["anchor"],e["conditioned"],*e["inputs"]}<=set(t.get("uses",())),
                "invalid joint fit roster, count or derivation")
        trials=r["trials"]
        require(len(trials)==len(CASES) and set(CASES)=={s["key"] for s in trials},"need all four joint fits")
        for v in trials:
            require(v["key"]==v["start"]+"-"+v["weights"] and r["shared"]<=v["mandatory"]<=n-2
                    and v["tests"]==v["scans"]*m*(2*n-3) and v["scans"]-1<=v["moves"]<=(v["scans"]-1)*m
                    and v["plateau"]<=m*(2*n-4) and [f["panel"] for f in v["projections"]]==r["panels"],
                    "invalid joint trial declaration")
    for r in doc.get("spectra",()):
        artifacts(r)
        a=idx[r["assembly"]]
        ext=idx[r["extent"]]
        basis=idx[a["domains"]]
        trials={v["key"]:v for v in r["trials"]}
        model=idx[r["control"]]
        require(model["method"]=="joint_binary" and model["extent"]==r["extent"] and model["anchor"]==r["group"]
                and model["field"]=="marine" and model["scope"]=="all" and model["matrices"]==r["matrices"]
                and model["trait"]==r["traits"][0],"incorrect archived control")
        require(ext["inputs"]==basis["inputs"] and len(trials)==len(r["trials"])
                and set(trials)==set(TRIALS) and len(r["traits"])==3 and
                [len(idx[t]["domain"]) for t in r["traits"]]==[2,2,4] and
                set(idx[k]["genealogy"] for k in r["matrices"])<=set(ext["inputs"]),
                "inconsistent transition spectrum sources")
        for k,v in trials.items():
            group="required" if k in CASES else "archived" if k in OLD else "published"
            require(v["kind"]==group and 0<v["positive"]<=v["coded"]<=v["size"]<=a["units"]
                    and v["singleEntryExits"]<=v["coded"]-v["positive"] and
                    set(v["files"])=={"summary",*TRAITS,*(() if group=="published" else EXTRAS)},
                    "invalid conditional trial size or diagnostic declaration")


def case(folder,key,panels):
    d=folder/"fits"/key
    k=folder/"kernels"/key
    run=read(d/"summary.json")
    counts=read(k/"summary.json")
    files={name:resource(d/file) for name,file in PATHS.items()}
    files.update({name:resource(k/file) for name,file in KERNEL.items()})
    start,weights=key.split("-")
    return dict(key=key,start=start,weights=weights,scans=run["scans"],moves=run["moves"],tests=run["tested"],
                mandatory=counts["stable"],plateau=counts["other_positions"],files=files,
                projections=[dict(panel=p,tree=resource(d/(short(p)+".nwk"))) for p in panels])


def declare(doc,citation,evidence):
    from .marine import FORMS
    idx=studies(doc)
    d=idx["domains.g10"]
    src="tibo.assembly"
    ref=d["focal"]
    origin=AREA/"g10"
    folder=origin/"comparison"
    consensus="gen.jointfit10"
    report=read(folder/"summary.json")
    panels=d["primary"]
    cases=[case(origin,key,panels) for key in CASES]
    citation(doc,src,"TIBO joint supplement search and projection tests","TIBO project",2026,
        "urn:tibo:g20261226.18","g20261226.18","Derived data. Source terms retained.",
        ("固定锚材料之间的关系。两种起点与两种权重下分别反复尝试单端移接，再求各研究相同投影的必需组。",
         "Hold anchor relationships fixed. Perform repeated one-tip moves for two starts and two weightings, "
         "then certify groups mandatory under the observed projections."),
        ("22,729 个被子植物材料单位，含 2,254 个补入单位。","22,729 angiosperm units including 2,254 supplements."),
        "tibo",("tibo.domains10","tibo.extent","tibo.z24","tibo.poly"))
    evidence(doc,"ev.jointfit",src,"tools/combined_fit.py · tools/joint_kernel.py · tools/joint_groups.py",
        (f"四个末树投影各自要求的分组中有 {report['shared']:,} 个共同组。经锚组、补入组与跨研究筛选保留 {report['groups']:,} 个。",
         f"{report['shared']:,} groups are mandatory across the four projected solutions. "
         f"{report['groups']:,} survive anchor, supplement and peer checks."),extraction="programmatic")
    current=idx[d["consensus"]]
    tree=resource(folder/"hierarchy.tsv.gz")
    doc["genealogies"].append(dict(id=consensus,title=pair("G18 四种联合搜索后的共同组","G18 shared joint-fit clades"),
        scope="derived",uses=[ref,d["anchor"],d["conditioned"],*d["inputs"]],
        sampleFile=current["sampleFile"],sampleDigest=current["sampleDigest"],sampleCount=current["sampleCount"],
        nodeCount=current["sampleCount"]+1+report["groups"],treeFile=tree["file"],treeDigest=tree["digest"],
        evidence=["ev.jointfit"],interpretation=pair(
            "固定完整候选锚树。所有共同分组仍受起点与目标限制，折叠未通过筛选的分支。",
            "Conditional on the complete anchor candidate. The starts and objective constrain all retained groups.")))
    doc["assemblies"].append(dict(id="assembly.g10",format="joint-placements-1",reference=ref,domains=d["id"],
        panels=panels,consensus=consensus,units=current["sampleCount"],supplements=current["sampleCount"]-idx[ref]["sampleCount"],
        shared=report["shared"],groups=report["groups"],trials=cases,criterion="no_strict_gain_single_tip",
        retention="projection_intersection_anchored_peer_checked",evidence=["ev.jointfit","ev.mobile10","ev.domains10"],
        assumptions=pair("局部停机。研究可能重复利用材料及位点。缺测或多叉不提供方向。",
                         "Local stationarity. Studies may share accessions and loci. Missing and unresolved data cast no directional vote."),
        files=dict(summary=resource(folder/"summary.json"),
                   **{k:resource(folder/(k+".tsv.gz")) for k in ("decisions","comparisons","witnesses")})))
    src="tibo.spectra"
    citation(doc,src,"TIBO conditional transition spectra in Alismatales","TIBO project",2026,
        "urn:tibo:g20261226.19","g20261226.19","Derived data. Source terms retained.",
        ("在相容二叉树上分别求全部最简史所允许的转变次数，四种生活型及二态重编码分开。",
         "Separate optima for each displaying binary tree. Keep all transition counts under four-state and binary coding."),
        ("388 个单位的投影与 Chen 的原始 91 端对照。","388 focal units and the 91-tip Chen comparison."),
        "tibo",("tibo.assembly","tibo.extent","chen"))
    evidence(doc,"ev.marine",src,"tools/constrained_marine.py · data/marine/g10/",
        ("狭义海草编码、根固定非海生、进出同代价。并列允许多种进入与退出次数。不能按最优组合数推断概率。",
         "Narrow coding, non-marine root and equal costs permit multiple tied counts. Their frequencies are not probabilities."),
        extraction="programmatic")
    evidence(doc,"ev.stratiotes",src,"tools/one_origin.py · tools/focal_quartets.py · tools/matched_flanks.py",
        ("探索性诊断。三项投影共用一个锚点约束。一起收缩后单次进入模型可对应十次或十一次退出。",
         "Post hoc diagnostic. Releasing the common constraint in three projections admits ten or eleven exits after a single gain."),
        extraction="programmatic")
    doc["traits"].append(dict(id="author.form",label=pair("原研究生活型","Study life form"),domain=[name.lower() for name in FORMS],
        definition=pair("保留来源的四类编码，未知不补值。无直接盐度含义。","Source coding. Missing states remain free. No direct salinity measurement."),
        evidence=["ev.hab","ev.matrix"]))
    out=[]
    for r in rows(FOLDER/"single.tsv"):
        label=r["trial"]
        path=ECOLOGY/"g10"/label
        s=read(path/"summary.json")
        items=(*TRAITS,*(() if label=="chen" else EXTRAS))
        out.append(dict(key=label,kind=s["scope"],size=s["units"],coded=int(r["positive"])+int(r["negative"]),
                        positive=int(r["positive"]),singleEntryExits=int(r["lower"]),
                        files=dict(summary=resource(path/"summary.json"),
                                   **{k:resource(path/(k+".tsv")) for k in items})))
    doc["spectra"].append(dict(id="spectrum.g10",format="profile-transition-1",assembly="assembly.g10",
        extent="bounds.g7",control="joint.main",group=FOCUS,matrices=["matrix.chen","matrix.nuclear","matrix.kew4"],traits=list(METRICS),
        trials=out,conditioning="own_optimum_per_binary_refinement",missing="unobserved_free",
        evidence=["ev.marine","ev.stratiotes","ev.matrix","ev.g8"],
        files={k:resource(FOLDER/(("pairs-summary" if k=="pairsSummary" else k)+".tsv")) for k in DIAGNOSTICS},
        assumptions=pair("逐树保留并列。二态进入与退出权重为正，四态使用等成本或有序距离。根状态按试验指定。",
             "Ties retained per tree. Positive binary gain/loss costs, equal or ordered four-state costs, explicit root assumptions.")))
def binary_tree(file,samples):
    """Read a canonical binary tree with the last label as exterior."""
    text=file.read_text(encoding="ascii")
    end=",x"+str(len(samples)+1)+");\n"
    require(text.startswith("((") and text.endswith(end),"unexpected joint tree envelope")
    body=text[1:-len(end)]
    stack=[]
    records=[]
    need=True
    i=0
    while i<len(body):
        char=body[i]
        i+=1
        if need:
            key="v"+str(len(records))
            entry=dict(id=key,parent=stack[-1][0] if stack else "",sample="")
            records.append(entry)
            if char=="(":
                stack.append((key,1))
                continue
            require(char=="x" and i<len(body) and body[i] in "123456789","unexpected tree label")
            j=i
            while i<len(body) and body[i].isdigit():
                i+=1
            k=int(body[j:i])
            require(0<k<=len(samples),"tree label out of range")
            entry["sample"]=samples[k-1]
            need=False
        elif char==",":
            require(stack and stack[-1][1]==1,"non-binary trial")
            stack[-1]=(stack[-1][0],2)
            need=True
        else:
            require(char==")" and stack and stack.pop()[1]==2,"unbalanced trial")
    require(not stack and not need and len(records)==2*len(samples)-1,"truncated joint tree")
    return Index(records)


def round_checks(v,p,run,summary,panels,world):
    scores=list(rows(p["rounds"]))
    require(len(scores)==v["scans"]==run["scans"] and
            [int(x["step"]) for x in scores]==list(range(len(scores))) and
            scores[-1]["tree"]==summary["tree"]==check_file(p["solution"]) and
            scores[0]["tree"]==check_file(p["initial"]) and v["tests"]==run["tested"] and
            int(scores[0]["total"])==run["first"] and int(scores[-1]["total"])==run["last"] and
            run["last"]-run["first"]==run["gain"]>=0 and
            v["moves"]==run["moves"]==sum(int(x["moved"]) for x in scores),"incorrect trajectory or objective change")
    keys=list(map(short,panels))
    weights=run["weights"]
    require(set(keys)==weights.keys()==run["opportunities"].keys() and all(type(w) is int and w>0 for w in weights.values())
            and gcd(*weights.values())==1 and
            (set(weights.values())=={1} if v["weights"]=="pooled" else
             len({weights[k]*run["opportunities"][k] for k in keys})==1),"inconsistent weighting scheme")
    details=Counter()
    seen=set()
    for r in rows(p["scores"]):
        step=int(r["step"])
        key=r["panel"]
        locus=step,key,r["locus"]
        a,b,u,n=(int(r[k]) for k in ("agree","differ","unresolved","opportunities"))
        require(0<=step<len(scores) and key in keys and locus not in seen and min(a,b,u)>=0 and a+b+u==n,
                "invalid per-locus objective")
        seen.add(locus)
        details[step,key]+=a
    expected={(i,short(k),locus) for i in range(len(scores)) for k in panels for locus in panels[k]}
    require(seen==expected,"missing per-locus joint scores")
    for i,s in enumerate(scores):
        require(all(details[i,k]==int(s[k]) for k in keys) and
                sum(int(s[k])*weights[k] for k in keys)==int(s["total"]),"incorrect study or weighted score")
        if i:
            require(int(s["total"])-int(scores[i-1]["total"])==int(scores[i-1]["gain"])>0,"non-improving step")
    require(scores[-1]["positive"]==scores[-1]["moved"]==scores[-1]["gain"]=="0" and
            int(scores[-1]["extra"])==v["plateau"]==summary["other_positions"]==run["extra"] and
            summary["different"]==0 and not summary["alternatives"],"unaccounted plateau placements")
    choices=set()
    counts=defaultdict(Counter)
    tied={}
    queries=set(world.queries)
    names=sorted(world.source)
    for r in rows(p["positions"]):
        i=int(r["step"])
        sample=r["unit"]
        key=i,sample
        plus=int(r["gain"])
        ties=int(r["ties"])
        moved=int(r["move"])
        require(0<=i<len(scores) and sample in queries and key not in choices
                and 1<=int(r["tip"])<=len(names) and names[int(r["tip"])-1]==sample
                and 1<=ties<=2*len(names)-3 and plus>=0 and 0<=moved<=int(plus>0)
                and sum(int(r[k] or "0")*weights[k] for k in keys)==plus,"invalid choice proposal")
        choices.add(key)
        counts[i].update({"moved":moved,"positive":int(plus>0),"gain":plus*moved,
                          "tied":int(ties>1),"extra":ties-1})
        if i==len(scores)-1 and ties>1:
            tied[sample]=ties-1
    require(len(choices)==len(queries)*len(scores) and
            all(all(int(scores[i][f])==n for f,n in c.items()) for i,c in counts.items()),"incomplete or inconsistent moves")
    saved=Counter()
    for r in rows(p["ties"]):
        require(r["changed"]=="0" and int(r["count"])>0 and not any(r[k] for k in keys),"changed tied projection")
        saved[r["unit"]]+=int(r["count"])
    require(dict(saved)==tied,"wrong tied-placement inventory")


def ids(t,world):
    assigned={}
    for k in t.pre:
        if t.children[k] and k!=t.root:
            terms=frozenset(t.descendants(k))
            tag="tbg"+signature(world.members(terms))
            require(tag not in assigned,"group ID collision")
            assigned[tag]=terms
    return assigned


def solve_trial(v,p,world,a,e,cache,idx,base,panels):
    run=read(p["summary"])
    counts=read(p["consensus"])
    require(run["case"]==v["key"] and a["units"]==run["terminals"] and a["supplements"]==run["queries"]
            and run["inputs"]["base"]==idx[a["reference"]]["treeDigest"]
            and run["inputs"]["units"]==idx[a["consensus"]]["sampleDigest"],"changed joint-search input")
    round_checks(v,p,run,counts,panels,world)
    anchor=mapped(cache[a["reference"]][0],world.anchors)
    names=sorted(world.source)
    initial=binary_tree(p["initial"],names)
    final=binary_tree(p["solution"],names)
    trees={"kew4":anchor}
    subset={x:x for x in anchor.tips}
    require(initial.projected_splits(subset).keys()==anchor.projected_splits(subset).keys(),
            "joint initial tree changed the reference")
    projected=checked_paths({"files":{x["panel"]:x["tree"] for x in v["projections"]}},base)
    for key,table in projected.items():
        ref=idx[key]["reference"]
        raw=cache[ref][0]
        mapping={t:u for u,t in world.by[ref].items()}
        require(run["inputs"][short(key)]["topologies.tsv.gz"]==idx[key]["files"]["topologies"]["digest"],
                "wrong source ensemble digest")
        trees[short(key)]=binary_tree(table,[mapping[t] for t in raw.tips])
    profile=Profile(trees)
    profile.verify(final)
    build=Index(profile.build())
    profile.verify(build)
    kernel,optional,stats=strict(profile,build)
    force=ids(kernel,world)
    recorded=Index(rows(p["kernel"]))
    saved=ids(recorded,world)
    require(all(k==r["sample"] if r["sample"] else k==recorded.root or
                saved.get(k)==frozenset(recorded.descendants(k)) for k,r in recorded.records.items())
            and all(r["kept"]=="1" and int(r["units"])==recorded.n(k) for k,r in recorded.records.items())
            and force==saved and len(force)==counts["stable"]==v["mandatory"]
            and all(stats[k]==counts[k] for k in stats)
            and len(list(rows(p["alternatives"])))==len(optional),"projection intersection mismatch")
    return force,trees
def prior_groups(e,cache):
    labels={"strict":"consensus","conditional":"conditioned","compatible":"compatible",
            "bundled":"bundled","guarded":"guarded","combined":"combined"}
    old={}
    pure=set()
    for label,key in labels.items():
        if key not in e:
            continue
        t=cache[e[key]][0]
        for k in t.pre:
            if k==t.root or not t.children[k]:
                continue
            bits=frozenset(t.descendants(k))
            members,settings=old.setdefault(k,(bits,[]))
            require(members==bits,"different members for a shared ID")
            settings.append(label)
            if label=="conditional" and t.records[k].get("endpoint")=="P":
                pure.add(k)
    return old,pure


def check_projections(p,v,previous,trees,force,seen,witness):
    for k,(members,_) in previous.items():
        mode=p[k][v]
        if k in force:
            require(force[k]==members and mode=="forced","incorrect shared placement")
        elif k in seen:
            require(mode=="displayed_optional","misclassified optional clade")
        else:
            require(mode in ("refuted","absent"),"unwitnessed placement")
            if mode=="refuted":
                block=witness.pop((k,v))
                t=trees[block["study"]]
                a,b,c=(block[u] for u in ("inside","intruder","other"))
                require(a in members and c in members and b not in members and a!=c and
                        t.mrca([a,b])!=t.mrca([a,b,c]),"incorrect conflict witness")
            else:
                for t in trees.values():
                    projected=members & t.leaf.keys()
                    require(len(projected)<2 or t.n(t.mrca(projected))==len(projected),
                            "hidden projection conflict")


def audit_groups(r,e,files,shared,prior,pure,world,cache):
    tag=r["consensus"]
    tree=cache[tag][0]
    raw=cache[e["focal"]][0]
    accepted={v["source"] for v in world.tree.records.values()}
    basis=e["reference"]
    root=tree.root
    require(root=="tbg"+signature(world.members(world.source)) and set(tree.tips)==world.source.keys(),
            "unknown joint roster or root")
    known={}
    selected=set()
    for rec in rows(files["decisions"]):
        key=rec["id"]
        require(key not in known and (key==root or key in shared),"reused or non-mandatory decision")
        members=world.source.keys() if key==root else shared[key]
        labels=[world.by[basis][u] for u in members if u in world.by[basis]]
        n=len(labels)
        k=raw.mrca(labels) if labels else ""
        require((not n or raw.n(k)==n) and k==rec["anchor"] and n==int(rec["anchors"])
                and len(members)==int(rec["units"]) and int(rec["additions"])==len(members)-n
                and len(world.members(members))==int(rec["occurrences"]) and rec["endpoint"]==("J" if n else "P")
                and rec["previous"]==",".join(prior.get(key,(None,[]))[1]),"invalid joint placement or prior")
        if key==root:
            expected="root"
        else:
            screening={short(s):peer_test(t,members,world.by[s])[0] for s,t in world.peers.items()}
            require(all(rec[s]==status for s,status in screening.items()),"incorrect joint cross-study test")
            expected=("unsupported_pure" if not n and key not in pure else
                      "unscreened_anchor" if n and k not in accepted else
                      "peer_crossing" if "crossing" in screening.values() else "retained")
        require(rec["decision"]==expected,"incorrect joint retention decision")
        known[key]=expected
        if expected=="retained":
            require(key in tree.records and members==frozenset(tree.descendants(key)),"incorrect cluster under joint ID")
            selected.add(key)
    actual={k for k in tree.pre if k!=root and tree.children[k]}
    require(known.keys()==shared.keys()|{root} and selected==actual and len(selected)==r["groups"],
            "joint hierarchy does not realize the decisions")
    stats=read(files["summary"])
    require(stats["groups"]==r["groups"] and stats["shared"]==len(shared)==r["shared"]
            and stats["screening"]==Counter(known[k] for k in shared) and
            stats["additional"]==len(selected-prior.keys()) and stats["pure"]==len(selected&pure),
            "wrong joint-filter summary")
    return known


def check_assembly(r,idx,cache,base,focus):
    from .systematics.focus_profile import restrict
    e=idx[r["domains"]]
    roster=checked_paths(e,base)["registry"]
    world=Mapping(e,cache,roster)
    prior,pure=prior_groups(e,cache)
    files=checked_paths(r,base)
    panel={k:{g["locus"] for g in rows(checked_paths(idx[k],base)["manifest"])} for k in r["panels"]}
    previous={p["id"]:p for p in rows(files["comparisons"])}
    conflicts={(p["id"],p["case"]):p for p in rows(files["witnesses"])}
    require(previous.keys()==prior.keys() and len(conflicts)==read(files["summary"])["witnesses"] and
            all(len(members)==int(previous[k]["units"]) and ",".join(labels)==previous[k]["previous"]
                for k,(members,labels) in prior.items()),"incorrect prior assembly inventory")
    shared=None
    small={}
    for v in r["trials"]:
        p=checked_paths(v,base)
        force,trees=solve_trial(v,p,world,r,e,cache,idx,base,panel)
        small[v["key"]]={}
        for k in focus:
            require(k in force,"not a replaceable whole-subtree witness")
            projections={s:restrict(tree,force[k]) for s,tree in trees.items()}
            witness=restrict(binary_tree(p["solution"],sorted(world.source)),force[k])
            small[v["key"]][k]=projections,witness
        seen=ids(binary_tree(p["solution"],sorted(world.source)),world)
        check_projections(previous,v["key"],prior,trees,force,seen,conflicts)
        if shared is None:
            shared=force
        else:
            shared={k:group for k,group in shared.items() if k in force}
            require(all(force[k]==group for k,group in shared.items()),"changed joint members")
    require(not conflicts,"unused joint witness")
    statuses=audit_groups(r,e,files,shared,prior,pure,world,cache)
    for k,entry in previous.items():
        values={entry[case] for case in CASES}
        status=next((t for t in ("refuted","absent","displayed_optional") if t in values),statuses.get(k))
        require(entry["result"]==status,"wrong prior-clade comparison")
    return small


def linked(doc,cache,base):
    from .spectrum_science import audit
    idx=studies(doc)
    for r in doc.get("assemblies",()):
        specs=[x for x in doc.get("spectra",()) if x["assembly"]==r["id"]]
        small=check_assembly(r,idx,cache,base,{x["group"] for x in specs})
        for x in specs:
            audit(x,idx,cache,base,small)
