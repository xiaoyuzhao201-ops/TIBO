"""Project study-local WGD hypotheses onto alternative trees with literal material links."""
from collections import Counter,defaultdict
from . import ROOT
from .casebridge import location
from .systematics import DATA,rows,dump,tsv,ensure,check_file
from .systematics.tree import Index
from .polyploidy import Published,event_id,lineage_id,DIRECTORY
from .validate import read


def map_branch(target,correspondence,group):
    """Report every edge with exactly this restriction to the shared material set."""
    ensure(len(correspondence)==len(set(correspondence.values())),"one-to-many projection")
    shared=sorted(group&correspondence.keys())
    ids={correspondence[x] for x in shared}
    state,path=location(target,correspondence,group)
    if state=="terminal_label":
        state="terminal_record"
    full=len(shared)==len(group)
    if len(path)==1 and full and target.n(path[0])==len(group):
        state="equal_material"
    ensure(target.root not in path,"do not treat a root as an incoming edge")
    return dict(status=state,linked=len(shared),outside=len(correspondence)-len(shared),
        source_tips=len(group),unmatched=len(group)-len(shared),positions=len(path),
        edges=",".join(path),counts=",".join(str(target.n(k)) for k in path),
        mrca=target.mrca(ids) if ids else "",retention="unknown")


def projections(c,panel):
    pairs={p:k for k,p in c.inferred.complete["onekp"].items()}
    units={r["sample"]:r["unit"] for r in rows(DATA/"extent/roster.tsv.gz") if r["genealogy"]=="gen.onekp"}
    universe=Index(rows(DATA/"extent/hierarchy.tsv.gz"))
    ensure(set(units)==c.trees["onekp"].leaf.keys() and len(pairs)==383,"unexpected OneKP registration")
    for study,target,link in (("inferred",c.inferred.tree,pairs),("candidate",c.inferred.raw,pairs),
                     ("locus",c.locus.tree,pairs),("kew4",c.trees["kew4"],pairs),("extent",universe,units)):
        for code,r in panel.events.items():
            group=set(panel.tree.descendants(r["node"]))
            scope=r["scope"]
            status=map_branch(target,link,group)
            if scope!="within":
                ensure(not status["edges"],"deep or external branch localized from uninformative tips")
            yield dict(study=study,event=event_id(r),code=code,source=r["node"],scope=scope,**status)


def ancestry(panel):
    by_position=defaultdict(list)
    for k,r in panel.events.items():
        by_position[r["node"]].append(k)
    for sid in sorted(panel.terms):
        sample=panel.terms[sid]
        nodes=[n for n in panel.tree.path(panel.tree.leaf[sid]) if n in by_position]
        groups=[sorted(by_position[v]) for v in nodes]
        codes=[x for g in groups for x in g]
        yield dict(sample=sid,code=sample["code"],label=sample["printed"],hypotheses=len(codes),
            marked_edges=len(nodes),edges=",".join(nodes),events=",".join(event_id(panel.events[c]) for c in codes),
            groups=" ".join("+".join(g) for g in groups),retention="unknown")


def publication(c):
    panel=Published()
    mapped=list(projections(c,panel))
    paths=list(ancestry(panel))
    yield "duplications/positions.tsv",tsv(mapped)
    yield "duplications/path.tsv",tsv(paths)
    register=[dict(event=event_id(r),lineage=lineage_id(r),**r,
        **{k:v for k,v in panel.links[r["code"]].items() if k not in r})
        for r in sorted(panel.events.values(),key=lambda x:int(x["index"]))]
    yield "duplications/events.tsv",tsv(register)
    yield "duplications/signals.tsv",tsv(panel.signals.values())
    statuses=defaultdict(Counter)
    for r in mapped:
        if r["scope"]=="within":
            statuses[r["study"]][r["status"]]+=1
    yield "duplications/summary.json",dump(dict(events=len(register),signals=len(panel.signals),
        scopes=dict(Counter(r["scope"] for r in register)),
        projection_within={k:dict(sorted(v.items())) for k,v in statuses.items()},
        source_samples=len(paths),coverage=dict(Counter(p["hypotheses"] for p in paths)),
        interpretation="每项是作者在原入边提出的加倍假说。仅比较共同材料，不将候选自动转成其他树上的已知事件。"))


class Reports:
    def __init__(self,root,manifest=None):
        self.root=root
        self.manifest=manifest or read(root/"manifest.json")

    def file(self,name):
        key="duplications/"+name
        p=self.root/key
        ensure(self.manifest["outputs"].get(key)==check_file(p),"rebuild duplication report")
        return p

    def positions(self):
        return rows(self.file("positions.tsv"))

    def one(self,query):
        for name in ("markers","links","divergence","peaks","maps","samples","figure","summary"):
            f=DIRECTORY/(name+(".json" if name=="summary" else ".tsv"))
            key=f.relative_to(ROOT).as_posix()
            ensure(check_file(f)==self.manifest["inputs"].get(key),"changed duplication resource")
        answer=Published().detail(query)
        answer["projections"]=[x for x in self.positions() if x["event"]==answer["event"]]
        return answer

    def sample(self,key):
        rec=next((r for r in rows(self.file("path.tsv")) if key in (r["sample"],r["code"])),None)
        ensure(rec is not None,"need a unique source code from the OneKP figure")
        result={**rec,"candidates":[]}
        lookup={r["event"]:r for r in rows(self.file("events.tsv"))}
        for eid in rec["events"].split(",") if rec["events"] else []:
            entry=lookup[eid]
            result["candidates"].append({k:entry[k] for k in ("code","event","scope","style","node","symbol_group","label_mode")})
        result["interpretation"]="沿原图从根读向末端。加号连接同一支上的无序候选。不能据此计算样本当前倍性。"
        return result

    def lookup(self,term=None,sample=None):
        ensure(not (term and sample),"select an event or a sample")
        if term:
            return self.one(term)
        if sample:
            return self.sample(sample)
        return read(self.file("summary.json"))

    def context(self,info,study):
        key=info["node"]
        sid=info["sample"]
        data=[]
        if study=="onekp":
            for x in rows(self.file("events.tsv")):
                if x["one_kp"]==key:
                    data.append(dict(code=x["code"],event=x["event"],position="source_set",
                        source=x["node"],label_mode=x["label_mode"]))
        elif study in ("candidate","inferred","locus","kew4"):
            for x in self.positions():
                if x["study"]==study and key in x["edges"].split(","):
                    data.append(dict(code=x["code"],event=x["event"],position=x["status"],
                        source=x["source"],edges=int(x["positions"]),shared=int(x["linked"])))
        peer=sid if study=="onekp" else None
        if sid and info["source"]=="kew4":
            peer=next((x["peer"] for x in info.get("material_links",()) if x["study"]=="onekp" and str(x["same_set"])=="1"),None)
        return dict(branch_candidates=data,registered_sample_path=self.sample(peer) if peer else None,
                    retention="unknown",interpretation="只比较原图样本或有共同材料标识的取样范围。无匹配不代表没有加倍。")
