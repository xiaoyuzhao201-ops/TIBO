"""Replay conditional placements with rooted ordered children, without search binaries."""
from collections import defaultdict
from itertools import groupby
from .systematics import check_file,rows
from .systematics.tree import Index
from .systematics.extensions import peer_test
from .systematics.ports import fixed_position
from .systematics.compare import signature
from .validate import read,require


class Trial:
    """Use the source register number as leaf ID. Zero denotes the virtual parent."""
    def __init__(self,source,reg):
        self.n=len(source.tips)
        leaf={r["sample"]:int(r["entry"]) for r in reg}
        self.query={int(r["query"]):leaf[r["sample"]] for r in reg if r["query"]}
        self.unit={r["unit"]:leaf[r["sample"]] for r in reg}
        self.initial_edge={x:int(source.records[source.leaf[s]]["edge"]) for s,x in leaf.items()}
        self.fixed=set(leaf.values())-set(self.query.values())
        index={v:leaf[source.records[v]["sample"]] if source.records[v]["sample"] else -i
               for i,v in enumerate(source.pre,1)}
        self.ch={index[v]:[index[k] for k in source.children[v]] for v in source.pre}
        self.ch[0]=[index[source.root]]
        self.parent={c:p for p,children in self.ch.items() for c in children}
        self.sync()
        self.reference=self.projection()

    def sync(self):
        order=[0]
        for v in order:
            order.extend(self.ch[v])
            require(len(order)<=2*self.n,"cycle during reattachment")
        require(len(set(order))==len(order)==2*self.n,"invalid decorated coverage")
        minimum={}
        leaves={}
        for v in reversed(order[1:]):
            children=self.ch[v]
            if children:
                require(len(children)==2 and v<0,"relocation requires a binary reference")
                children.sort(key=minimum.__getitem__)
                minimum[v]=minimum[children[0]]
                leaves[v]=sum(leaves[k] for k in children)
            else:
                minimum[v]=v
                leaves[v]=1
        self.pre=[0]
        stack=self.ch[0].copy()
        while stack:
            v=stack.pop()
            self.pre.append(v)
            stack.extend(reversed(self.ch[v]))
        self.rank={v:i for i,v in enumerate(self.pre)}
        self.end={v:self.rank[v]+2*leaves[v]-2 for v in self.pre[1:]}

    def projection(self):
        labels={}
        arcs={}
        for v in reversed(self.pre[1:]):
            if v>0:
                labels[v]=v if v in self.fixed else 0
            else:
                active=sorted(labels[k] for k in self.ch[v] if labels[k])
                labels[v]=v if len(active)==2 else next(iter(active),0)
                if len(active)==2:
                    arcs[v]=tuple(active)
        return arcs

    def change(self,selected):
        for x,edge in selected:
            old=self.parent[x]
            y=next(v for v in self.ch[old] if v!=x)
            p=self.parent[old]
            v=self.pre[edge]
            j=self.parent[v]
            require(old!=v and j!=old and v!=x,"invalid positive move")
            self.ch[p][self.ch[p].index(old)]=y
            self.parent[y]=p
            self.ch[j][self.ch[j].index(v)]=old
            self.parent[old]=j
            self.ch[old]=[x,v]
            self.parent[v]=old
        self.sync()
        require(self.projection()==self.reference,"relocation changed the backbone")

    def test(self,ids,other):
        a=min(self.rank[v] for v in ids)
        b=max(self.rank[v] for v in ids)
        v=self.pre[a]
        while self.end[v]<b:
            v=self.parent[v]
        a,b=self.rank[v],self.end[v]
        present=int(b-a==2*len(ids)-2)
        moves=[]
        if present:
            for x,e in other:
                violates=not a<=e<=b if x in ids else a<e<=b
                if violates:
                    moves.append((x,e))
        return dict(ancestor=a,last=b,observed=present,other_optima=len(other),disrupting=len(moves),
                    tip=moves[0][0] if moves else "",target=moves[0][1] if moves else "")

    def decode(self,table):
        other=[]
        selected=[]
        total=0
        positive=0
        ties=0
        for q,r in zip(range(1,len(self.query)+1),table,strict=True):
            x=self.query[q]
            e=int(r["original"])
            gain=int(r["gain"])
            choices=list(map(int,r["best"].split(",")))
            require(r["query"]==str(q) and r["tip"]==str(x) and int(r["base"])==self.initial_edge[x]
                    and self.rank[self.parent[x]]==e and choices==sorted(set(choices))
                    and r["best_edge"]==str(choices[0]) and all(1<=i<len(self.pre) and
                    self.parent[self.pre[i]]!=self.parent[x] for i in choices),"invalid mobile query")
            require(gain>=0 and ((gain==0)==(e in choices)) and r["move"] in ("0","1"),"invalid mobile gain")
            ties+=int(len(choices)>1)
            positive+=int(gain>0)
            other.extend((x,i) for i in choices if i!=e)
            if r["move"]=="1":
                require(gain,"non-improving move")
                selected.append((x,choices[0]))
                total+=gain
        return other,selected,total,positive,ties

    def newick(self):
        text={}
        for v in reversed(self.pre[1:]):
            text[v]="x"+str(v) if v>0 else "("+",".join(text.pop(c) for c in self.ch[v])+")"
        return "("+text[self.ch[0][0]]+",x"+str(self.n+1)+");"


def mobile(trial,group,label,panel,files,stream,failures,loci):
    tests={k:{trial.unit[u] for u in members if u in trial.unit} for k,members in group.items()}
    visible={k:ids for k,ids in tests.items() if len(ids)>1}
    history=groupby(rows(files["paths.tsv.gz"]),key=lambda r:int(r["step"]))
    totals=groupby(rows(files["scores.tsv.gz"]),key=lambda r:int(r["step"]))
    report=read(files["summary.json"])
    score=report["first"]
    scans=report["scans"]
    fixed=None
    require(scans>0 and report["panel"]==panel and report["loci"]==loci,"wrong relocation count")
    for step,r,(j,proposals),(s,cells) in zip(range(scans),rows(files["summary.tsv"]),history,totals,strict=True):
        require(step==int(r["step"])==s==j and int(r["score"])==score,"broken score trajectory")
        raw=list(cells)
        by=[(v["locus"],v["tips"],v["opportunities"],v["unresolved"]) for v in raw]
        require((fixed is None or fixed==by) and len(by)==loci==len({x[0] for x in by}) and
                sum(int(x["agree"]) for x in raw)==score and all(min(int(x[k]) for k in
                ("agree","differ","unresolved"))>=0 and int(x["agree"])+int(x["differ"])+int(x["unresolved"])==
                int(x["opportunities"]) for x in raw),"wrong agreement trajectory")
        fixed=by
        other,selected,gain,positive,ties=trial.decode(proposals)
        require([len(selected),gain,positive,ties]==[int(r[k]) for k in ("moved","gain","positive","ties")]
                and (not gain)==(step+1==scans)==(not positive),"invalid relocation stopping rule")
        for k,ids in visible.items():
            verdict=trial.test(ids,other)
            expected=dict(id=k,fit=label,panel=panel,step=step,tips=len(ids),
                          complete=int(len(ids)==len(group[k])),**verdict)
            require({k:str(v) for k,v in expected.items()}==next(stream,None),"wrong mobile evidence")
            if not verdict["observed"]:
                failures[k].add("mobile_crossing")
            if verdict["disrupting"]:
                failures[k].add("optimal_move_breaks")
        trial.change(selected)
        score+=gain
    require(score==report["last"]==report["first"]+report["gain"] and
            trial.newick()==files["solution.nwk"].read_text().strip(),"incorrect relocation endpoint")
def sections(o,idx,world,resources,proposal,tests,failures):
    from .domain_science import short
    expected={}
    found=set()
    same_edge={}
    for v in o["variants"]:
        label=v["key"]
        for p in o["panels"]:
            panel=short(p)
            spec=idx[p]
            ref=spec["reference"]
            study=short(ref)
            reg=resources[label,"mapping",study,study+"-registry.tsv"]
            fits=resources[label,"fit",panel,panel+".tsv"]
            port={k[3]:path for k,path in resources.items() if k[:3]==(label,"ports",panel)}
            raw={k[3]:path for k,path in resources.items() if k[:3]==(label,"mobile",panel)}
            summary=read(port["summary.json"])
            heads=read(raw["summary.json"])
            fixed=Index(rows(port["tree.tsv.gz"]))
            require(summary["ties"]==1 and summary["panel"]==panel and heads["labels"]==summary["labels"]==check_file(reg)
                    and summary["placements"]==check_file(fits) and heads["tree"]==check_file(port["tree.tsv.gz"])
                    and heads["inputs"]==summary["topologies"]==spec["files"]["topologies"]["digest"] and
                    fixed.leaf.keys()==world.peers[ref].leaf.keys(),"changed decoration evidence")
            queries={int(r["query"]):r for r in rows(fits)}
            groups=defaultdict(list)
            for i,r in queries.items():
                groups[r["optima"]].append(i)
            pure={}
            for r in rows(port["branches.tsv.gz"]):
                order=sorted(groups[r["edge"]])
                mask=int(r["mask"])
                n=spec["locusCount"]
                require(0<mask<1<<(len(order)+2) and not mask&1 and mask.bit_count()>=2 and
                        (r["kind"]=="pure")==bool(not mask&2) and r["forced"]==r["solutions"]==r["uses"]=="1"
                        and len(r["halves"])==2 and len(r["loo"])==n and
                        r["single_stable"]==str(r["loo"].count("F")) and
                        r["stable"]==str(int(set(r["halves"]+r["loo"])=={"F"})) and
                        r["edge_placements_stable"]==str(int(all(fixed_position(queries[x]) for x in order))),
                        "incorrect conditional split test")
                if r["kind"]!="pure":
                    continue
                units=[queries[x]["unit"] for j,x in enumerate(order,2) if mask>>j&1]
                node="tbg"+signature(world.members(units))
                require(node not in pure and node in proposal and set(units)==proposal[node] and
                        ",".join(units)==r["local_units"] and r["group"]=="tpu"+signature(units)
                        and {world.by[ref][k] for k in units}==set(fixed.descendants(r["node"])),
                        "changed pure supplemental group")
                found.add(node)
                pure[node]=r
            for k,members in proposal.items():
                status,n,ancestor,cross=peer_test(fixed,members,world.by[ref])
                rec=pure.get(k,{})
                if status=="crossing":
                    failures[k].add("decorated_crossing")
                if n==len(members):
                    require((status=="same")==bool(rec),"incomplete coverage of a displayed group")
                    if not rec:
                        failures[k].add("absent_in_treatment")
                    else:
                        if rec["stable"]!="1":
                            failures[k].add("unstable_order")
                        if rec["edge_placements_stable"]!="1":
                            failures[k].add("unstable_edge")
                        if same_edge.setdefault((k,label,ref),rec["edge"])!=rec["edge"]:
                            failures[k].add("different_edges")
                expected[k,label,panel]=dict(id=k,fit=label,panel=panel,status=status,tips=str(n),ancestor=ancestor,
                    crossing=cross,**{x:rec.get(x,"") for x in
                        ("edge","mask","forced","halves","single_stable","stable","edge_placements_stable")})
            mobile(Trial(fixed,list(rows(reg))),proposal,label,panel,raw,tests[0],tests[1],spec["locusCount"])
    require(found==proposal.keys() and next(tests[0],None) is None,"incomplete supplemental register")
    return expected


def supplements(o,idx,world,resources,files,tree,held):
    from .domain_science import short
    proposal={}
    records={}
    failures=defaultdict(set)
    checks=defaultdict(set)
    only=set(world.queries)
    identity={u:u for u in world.source}
    for r in rows(files["candidates"]):
        k=r["id"]
        members=set(r["members"].split(","))
        require(k not in proposal and len(members)>=2 and members<=only and
                r["members"]==",".join(sorted(members)) and r["units"]==str(len(members)) and
                k=="tbg"+signature(world.members(members)),"invalid conditional group")
        complete=set()
        for peer,t in world.peers.items():
            status,n,ancestor,cross=peer_test(t,members,world.by[peer])
            label=short(peer)
            require([status,str(n),cross]==[r[label+x] for x in ("","_tips","_crossing")],"changed peer test")
            if n==len(members):
                complete.add(label)
            if status=="crossing":
                failures[k].add("published_crossing")
        status,n,ancestor,cross=peer_test(world.world,members,identity)
        require([status,ancestor,cross]==[r[x] for x in ("prior","prior_mrca","prior_crossing")] and
                complete and sorted(r["complete"].split(","))==sorted(complete),"missing complete peer")
        if status=="crossing":
            failures[k].add("prior_crossing")
        proposal[k]=members
        records[k]=r
    expected=sections(o,idx,world,resources,proposal,(iter(rows(files["checks"])),checks),failures)
    for r in rows(files["support"]):
        require(expected.pop((r["id"],r["fit"],r["panel"]),None)==r,"changed supplemental support")
    require(not expected,"missing supplemental support")
    eligible=sorted(k for k in proposal if not failures[k])
    matches=defaultdict(set)
    for i,k in enumerate(eligible):
        for other in eligible[:i]:
            a,b=proposal[k],proposal[other]
            if a&b and a-b and b-a:
                for x,y in ((k,other),(other,k)):
                    failures[x].add("mutual_crossing")
                    matches[x].add(y)
    selected=set()
    for r in rows(files["verdicts"]):
        k=r["id"]
        entry=records.pop(k,None)
        initial="withheld" if failures[k] else "conditional"
        final="withheld" if checks[k] else initial
        require(entry and entry["failures"]==",".join(sorted(failures[k])) and
                entry["opposing"]==",".join(sorted(matches[k])) and r["failures"]==",".join(sorted(checks[k]))
                and entry["decision"]==r["preliminary"]==initial and r["decision"]==final,"changed supplement decision")
        if final=="conditional":
            selected.add(k)
    require(not records and held|selected=={k for k in tree.pre if tree.children[k]},"incorrect conditional clade set")
    for v in held|selected:
        group=proposal[v] if v in selected else set(world.world.descendants(v))
        record=tree.records[v]
        require(set(tree.descendants(v))==group and record["units"]==str(len(group)) and
                record["occurrences"]==str(len(world.members(group))) and
                (record["endpoint"],record["anchor"])==(("P","") if v in selected else (
                    world.world.records[v]["endpoint"],world.world.records[v]["anchor"])),
                "conditional refinement changed sample membership")
