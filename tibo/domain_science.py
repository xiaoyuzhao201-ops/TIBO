"""TEL edge-domain extensions. Check conditional claims separately from the universal set."""
from collections import Counter,defaultdict
from pathlib import PurePosixPath
import re
from . import ROOT
from .catalog import pair
from .inference_science import resource
from .locus_science import checked_paths
from .systematics import DATA,rows,check_file
from .systematics.tree import Index
from .systematics.insertion import packed,unpack
from .systematics.extensions import agreed,anchor_map,bits,limits,peer_test
from .systematics.compare import signature
from .validate import read,require


def path_ok(name):
    p=PurePosixPath(name)
    return bool(p.parts and p.as_posix()==name and not p.is_absolute() and ".." not in p.parts
                and ":" not in name and chr(92) not in name and chr(0) not in name)


def short(name):
    return name.rsplit(".",1)[-1]


def declarations(doc,idx):
    seen=set()
    for o in doc["extensions"]:
        ref,raw,anchor,combined=[idx[o[k]] for k in ("reference","focal","anchor","consensus")]
        n=ref["sampleCount"]
        inputs=set(o["inputs"])
        require(o["reference"] in inputs and o["consensus"] not in inputs and
                o["anchor"]!=o["consensus"] and {o["anchor"],*inputs}<=set(combined.get("uses",())) and
                combined["scope"]=="derived" and o["recordCount"]==sum(idx[k]["sampleCount"] for k in inputs)
                and n==anchor["sampleCount"]==raw["sampleCount"] and raw["nodeCount"]==2*n-1
                and max(idx[k]["sampleCount"] for k in inputs)<=combined["sampleCount"]<=o["recordCount"]
                and combined["sampleCount"]>n,"extension coverage or derivation")
        require(not any(idx[g].get("format")=="disjoint-blocks-1" for g in (*inputs,o["focal"],o["anchor"])),
                "a single rooted projection is required")
        peers=inputs-{o["reference"]}
        keys=[short(k) for k in o["panels"]]
        require(len(set(keys))==len(keys) and set(o["primary"])<=set(o["panels"]) and
                Counter(idx[k]["reference"] for k in o["primary"])==Counter(peers) and
                {idx[k]["reference"] for k in o["panels"]}==peers,"need one primary panel per comparison")
        labels=[v["key"] for v in o["variants"]]
        require(labels==["solution",*("alternative-"+str(i) for i in range(1,len(labels)))] and
                o["variants"][0]["files"]["tree"]==dict(file=raw["treeFile"],digest=raw["treeDigest"]),
                "first domain variant must be the focal tree")
        if "fit" in o:
            fit=idx[o["fit"]]
            panel=idx[fit["ensemble"]]
            origin=idx[panel["recountOf"]] if "recountOf" in panel else panel
            require(fit["screened"]==o["anchor"] and panel["reference"]==o["focal"] and
                    origin["reference"]==o["reference"] and fit["solutions"]==len(labels)
                    and set(fit["comparisons"])==peers,"variants do not cover the declared fit")
        require(("conditioned" in o)==("supplement" in o),"missing supplement proof or tree")
        outputs={o["consensus"]}
        if "conditioned" in o:
            sup=idx[o["conditioned"]]
            require(o["conditioned"] not in inputs and o["consensus"] in sup.get("uses",()) and
                    sup["scope"]=="derived" and sup["nodeCount"]>=combined["nodeCount"] and
                    all(sup[k]==combined[k] for k in ("sampleCount","sampleDigest","sampleFile"))
                    and "artifacts" in o["files"],"conditional tree must refine the same sample universe")
            outputs.add(o["conditioned"])
        require(("compatible" in o)==("agreement" in o),"missing agreement proof or tree")
        if "agreement" in o:
            from .domain_agreement import declaration
            declaration(o,idx,outputs,labels)
            outputs.add(o["compatible"])
        if any(k in o for k in ("bundled","guarded","combined","coinsertions")):
            from .domain_bundles import declaration
            declaration(o,idx,outputs,labels)
        require(outputs.isdisjoint(seen),"multiple extension claims on the same result")
        seen.update(outputs)
        for section in [o,*o["variants"],*([o["supplement"]] if "supplement" in o else [])]:
            require(all(path_ok(r["file"]) for r in section["files"].values()),"unsafe extension resource")


class Mapping:
    """A single material unit can have at most one terminal from each input study."""
    def __init__(self,o,cache,roster):
        self.source=defaultdict(set)
        self.occurrence={}
        self.by={g:{} for g in o["inputs"]}
        self.anchors={}
        focal={}
        required={g:set(cache[g][0].leaf) for g in o["inputs"]}
        seen=set()
        for r in rows(roster):
            require(set(r)=={"record","genealogy","sample","unit","focal"},"invalid extension roster columns")
            m,s,x,u,f=(r[k] for k in ("record","genealogy","sample","unit","focal"))
            require(re.fullmatch("[a-z][a-z0-9._-]{1,79}",m) and m not in seen and s in required
                    and x in required[s] and u not in self.by[s],"duplicate or unknown occurrence")
            seen.add(m)
            required[s].remove(x)
            self.source[u].add(m)
            self.by[s][u]=x
            self.occurrence[s,u]=m
            if s==o["reference"]:
                require(f and f not in focal,"invalid reference register")
                focal[f]=x
                self.anchors[x]=u
            else:
                require(not f,"reference label on supplement")
        self.world,register=cache[o["consensus"]]
        self.tree,labels=cache[o["anchor"]]
        require(len(seen)==o["recordCount"] and not any(required.values()) and
                self.source.keys()==register.keys() and focal.keys()==labels.keys() and
                all(labels[x].get("source",x)==s for x,s in focal.items()) and
                all(register[k].get("materials")==",".join(sorted(seq)) for k,seq in self.source.items()),
                "incomplete material linkage")
        self.order=sorted(self.anchors)
        self.labels={s:i for i,s in enumerate(self.order)}
        self.queries=sorted(set(register)-set(self.anchors.values()))
        self.keys=anchor_map(self.tree,{f:self.labels[x] for f,x in focal.items()})
        self.id_by={m:v for v,m in self.keys.items()}
        self.peers={k:cache[k][0] for k in self.by if k!=o["reference"]}

    def candidates(self,anchor,query):
        return {self.anchors[self.order[i]] for i in bits(anchor)}|{self.queries[i] for i in bits(query)}

    def members(self,group):
        return [m for k in group for m in self.source[k]]


def interval(cell,n):
    # Bound the expansion before materialising a possibly malformed range.
    require(not cell or all(re.fullmatch("[1-9][0-9]*",item) and int(item)<=n
                            for item in re.split("[,-]",cell)),"invalid range endpoint")
    seq=unpack(cell)
    require(packed(seq)==cell,"noncanonical range")
    return seq


def domains(o,idx,tree,world,table):
    for u,r in zip(world.queries,rows(table),strict=True):
        fits=[short(k) for k in o["panels"] if u in world.by[idx[k]["reference"]]]
        studies=[short(k) for k in o["primary"] if u in world.by[idx[k]["reference"]]]
        require(u==r["unit"] and studies and r["studies"]==",".join(studies) and r["panels"]==",".join(fits),
                "inconsistent placement evidence")
        d={}
        for k in ("primary","shared","all_fits","core","hull"):
            d[k]=interval(r[k],len(tree.pre))
            require(r[k+"_n"]==str(len(d[k])),"invalid position count")
        fixed=tree.pre[next(iter(d["hull"]))-1] if len(d["hull"])==1 else ""
        require(d["primary"] and d["core"]<=d["shared"]<=d["primary"]<=d["all_fits"]<=d["hull"] and
                r["fixed_position"]==fixed,"inconsistent hull or fixed position")
        yield d["hull"]


def proof(o,idx,world,files,first,variant,resources,base,*,tested=None):
    tree=Index(rows(files["tree"]))
    require(tree.leaf.keys()==world.anchors.keys() and len(tree.pre)==2*len(tree.tips)-1,
            "wrong placement backbone")
    keys=anchor_map(tree,world.labels)
    ballots=defaultdict(lambda:defaultdict(set)) if tested is not None else None
    if resources:
        from .domain_sources import reproduce
        for original,derived in zip(rows(files["choices"]),reproduce(o,idx,world,tree,variant,resources,base,ballots=ballots),strict=True):
            require(original==derived,"placement choices differ from source treatments")
    cases=list(domains(o,idx,tree,world,files["choices"]))
    if tested is not None:
        from .domain_agreement import audit
        audit(o,world,base,tree,keys,cases,ballots,tested)
    return boundary_table(tree,keys,world,cases,first,rows(files["bounds"]))


def boundary_table(tree,keys,world,cases,first,proof_rows=None):
    result={}
    if proof_rows is None:
        for v,bounds in limits(tree,cases):
            if keys[v] in world.id_by:
                result[keys[v]]=(v,bounds)
        require(result.keys()==world.id_by.keys(),"unrepresented screened branch")
        return result
    for (v,bounds),r in zip(limits(tree,cases),proof_rows,strict=True):
        key=keys[v]
        held=world.id_by.get(key,"")
        require(r["node"]==v and r["screened"]==held and
                all(r[k]==hex(x) for k,x in zip(("d_min","d_max","i_min","i_max"),bounds)) and
                all(r[k]==str(x.bit_count()) for k,x in zip(("strict_min","strict_max","incl_min","incl_max"),bounds)),
                "incorrect inclusion bounds")
        if held:
            result[key]=(v,bounds)
            if first:
                require(world.tree.records[held].get("source",v)==v,"incorrect anchor mapping")
    require(result.keys()==world.id_by.keys(),"screened anchor missing in a variant")
    return result


def compare(o,world,trials,table,*,check_tree=True,tree=None,other=()):
    common=tree if tree is not None else world.world
    decisions={r["id"]:r for r in rows(table)}
    require(len(decisions)==sum(1 for _ in rows(table)),"duplicate extension claim")
    selected=set()
    for key,held in world.id_by.items():
        for addition,witness in agreed([trial[key][1] for trial in trials]).items():
            group=world.candidates(key,addition)
            if len(group)==1:
                continue
            members=world.members(group)
            k="tbg"+signature(members)
            r=decisions.pop(k,None)
            require(r and (r["anchor_id"],r["anchor"],r["endpoint"])==(held,trials[0][key][0],witness) and
                    [r[f] for f in ("anchors","additions","units","occurrences")]==list(map(str,
                     (key.bit_count(),addition.bit_count(),len(group),len(members)))),"missing universal cluster")
            conflict=False
            for name,t in world.peers.items():
                test=peer_test(t,group,world.by[name])
                require([r[short(name)+s] for s in ("","_tips","_mrca","_crossing")]==list(map(str,test)),
                        "incorrect peer comparison")
                conflict|=test[0]=="crossing"
            expected="root" if len(group)==len(world.source) else "peer_crossing" if conflict else "retained"
            require(r["decision"]==expected,"wrong extension decision")
            if expected!="peer_crossing":
                require(not check_tree or k in common.records and common.n(k)==len(group) and set(common.descendants(k))==group
                        and all(common.records[k].get(f)==r[f] for f in ("anchor","endpoint","units","occurrences")),
                        "missing group or changed membership in extension")
                selected.add(k)
    require(not decisions and (not check_tree or (selected|set(other))=={k for k in common.pre if common.children[k]}),
            "unexpected universal group")
    return selected
def check_extensions(doc,cache,base):
    from .domain_sources import artifacts
    from .domain_trials import supplements
    idx={r["id"]:r for r in doc["ensembles"]}
    for o in doc["extensions"]:
        paths=checked_paths(o,base)
        world=Mapping(o,cache,paths["registry"])
        resources=artifacts(base,o,idx,paths["artifacts"]) if "artifacts" in paths else {}
        tested=defaultdict(list) if "agreement" in o else None
        trials=[proof(o,idx,world,checked_paths(v,base),j==0,v,resources,base,tested=tested)
                for j,v in enumerate(o["variants"])]
        held=compare(o,world,trials,paths["decisions"])
        if tested is not None:
            from .domain_agreement import verify
            verify(o,world,base,tested,held,cache[o["compatible"]][0])
        if "conditioned" in o:
            supplements(o,idx,world,resources,checked_paths(o["supplement"],base),cache[o["conditioned"]][0],held)


        if "coinsertions" in o:
            from .domain_bundles import verify
            verify(o,world,base,cache,held,trials,tested["compatible"])


def add_extension(doc,citation,evidence,series):
    from .systematics.panels import PANELS
    from .systematics.insertion import PRIMARY
    name="g"+str(series)
    code=str(series)
    raw,anchor,prior=("gen.candidate","gen.inferred","tibo.inferred") if series==10 else (
                       "gen.refit","gen.backbone","tibo.backbone")
    d=DATA/"extensions"/name
    loc=DATA/"conditional"/name
    screened=DATA/"screened"/name
    inv=DATA/"domains"/(name+".tsv.gz")
    info=read(d/"summary.json")
    result=read(screened/"summary.json")
    count=info["treatments"][-1]["retained"]
    extra=result["conditional"]
    require(info["treatments"][-1]["treatment"]=="hull" and result["internal"]==count+extra,
            "unrecognised domain analysis")
    peers=["gen.nuclear","gen.chen","gen.onekp"]
    inputs=["gen.kew4",*peers]
    main="gen.extended10" if series==10 else "gen.integrated"
    con="gen.conditional"+code
    src="tibo.domains"+code
    ev="ev.domains"+code
    aux="ev.mobile"+code
    citation(doc,src,"TIBO sample insertion domains and conditional groups, G"+code+" basis","TIBO project",2026,
        "urn:tibo:domains-"+name+"-1","domains-"+name+"-1","Local analysis. Underlying data retain source terms.",
        ("在每棵并列骨架上重算位置，报告独立补位的共同分组，另列边内与单移检验。",
         "Recompute placements for each tied backbone. Separate universal groups from fixed-edge and relocation tests."),
        ("四套核树，三套补入研究，八种处理。","Four nuclear trees, three supplemental studies, eight treatments."),
        "tibo",(prior,"tibo.extent","tibo.poly","tibo.z24"))
    evidence(doc,ev,src,"data/extensions/"+name+" · data/positions/"+name+" · tools/extend_roster.py",
        (f"22,729 个单位中有 {count:,} 个非根内部分组通过端点全称检验及其他核树交叉检查。",
         f"{count:,} proper non-singleton groups among 22,729 units pass the endpoint and peer tests."),
        extraction="programmatic")
    evidence(doc,aux,src,"data/screened/"+name+" · data/mobile/"+name+" · tools/mobile_groups.py",
        (f"另有 {extra} 个仅含补入单位的条件组通过固定边细化与单叶移动复核。未穷尽多叶移动。",
         f"{extra} additional all-supplemental groups pass fixed-edge and terminal relocation tests. Joint moves not exhausted."),
        extraction="programmatic")
    def genealogy(id,folder,labels,uses,lines,note):
        file=folder/"hierarchy.tsv.gz"
        units=DATA/"extent/units.tsv.gz"
        doc["genealogies"].append(dict(id=id,title=pair(*labels),scope="derived",evidence=lines,uses=uses,
            sampleCount=info["sampled_units"],nodeCount=sum(1 for _ in rows(file)),
            treeFile=resource(file)["file"],treeDigest=check_file(file),sampleFile=resource(units)["file"],
            sampleDigest=check_file(units),interpretation=pair(*note)))
    genealogy(main,d,(f"G{code} 基础上的全材料分组",f"Universal extensions of G{code}"),[anchor,*inputs],[ev],
              ("按独立补入模型取共同组，未通过的位置保留多叉。",
               "Common groups under independent insertions. Unresolved relationships remain multifurcations."))
    genealogy(con,screened,(f"G{code} 基础上的有条件补充分组",f"Conditional supplements to G{code}"),[main,*peers],[aux,ev],
              ("固定补位后独立求边内关系，再以重新落边否决。不可当作独立补位所强制。",
               "Edge-local relationships screened by relocation. Not forced by independent insertions."))
    archive="inference" if series==10 else "regraft"
    variants=[]
    for item in info["representatives"]:
        label=item["label"]
        tree=(DATA/archive/"scores/candidate.tsv.gz" if label=="solution" else
              DATA/"positions"/name/label/"anchor.tsv.gz")
        variants.append(dict(key=label,files=dict(tree=resource(tree),choices=resource(d/(label+"-choices.tsv.gz")),
            bounds=resource(d/(label+"-bounds.tsv.gz")))))
    supplemental=dict(criterion="fixed_port_and_mobile_veto",
        files=dict(candidates=resource(loc/"decisions.tsv.gz"),support=resource(loc/"evidence.tsv.gz"),
                   checks=resource(screened/"checks.tsv.gz"),verdicts=resource(screened/"decisions.tsv.gz")))
    doc["extensions"].append(dict(id="domains."+name,format="edge-domain-1",reference="gen.kew4",focal=raw,
        anchor=anchor,inputs=inputs,panels=["loci."+k for k in PANELS],primary=["loci."+k for k in PRIMARY],
        consensus=main,recordCount=info["observations"],fit="fit."+name,conditioned=con,supplement=supplemental,
        candidateSet="independent_hull",retention="universal_endpoints_no_peer_crossing",variants=variants,
        interpretation=pair("每套处理和删减检验的最优边取并。共同组还要通过全部并列骨架与核树对读。",
                            "Union of optimal arcs across treatments and deletions. Compare all tied backbones and peers."),
        files=dict(registry=resource(DATA/"extent/roster.tsv.gz"),decisions=resource(d/"hull-decisions.tsv.gz"),
                   artifacts=resource(inv)),evidence=[ev,aux,"ev.g8"]))
    from .domain_agreement import declare
    declare(doc,name,genealogy,src,evidence,ev)
    from .domain_bundles import declare as declare_bundles
    declare_bundles(doc,name,genealogy,src,evidence,ev)
    from .systematics.score_review import declare as declare_scores
    declare_scores(doc,name,src,evidence)
