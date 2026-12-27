"""Queries over complete and partially identified membership in the genetic classification."""
from collections import defaultdict
import json
from . import DATA,ROOT,rows,check_file,ensure
from .tree import Index
from .extent_query import occurrence,_details
from .extensions import bits
from .insertion import unpack
from .integrated import BASES,VIEWS,BUNDLES,view_path
from .panels import PANELS
from ..validate import read


def verified(q,path):
    target=path.relative_to(ROOT).as_posix()
    ensure(target in q.info["inputs"] and check_file(path)==q.info["inputs"][target],"index source mismatch "+target)
    return path


def check(q,basis,offset,limit):
    ensure(basis in BASES and basis in q.info.get("integrated",{}),"requires the current all-unit index")
    ensure(offset>=0 and 1<=limit<=500,"page size must be in 1..500, offset nonnegative")


def unit_of(q,term):
    if q.select("select 1 from extent_units where sample=?",term):
        return term
    return occurrence(q,term)["unit"]


def detail(q,u):
    item,=q.select("select * from extent_units where sample=?",u)
    label,=q.select("select * from integrated_labels where unit=?",u)
    return dict(**label,occurrences=_details(q,item["materials"].split(",")))


def tree_query(q,basis,view):
    return Index(q.select("SELECT * FROM integrated_nodes WHERE basis=? AND model=? ORDER BY position",basis,view))


def references(q,basis,view,term):
    labels={}
    for label in q.terms(term):
        for hit in q.select("SELECT * FROM integrated_names WHERE basis=? AND model=? AND name=? COLLATE NOCASE",
                            basis,view,label):
            labels[hit["name"]]=hit
    ensure(len(labels)<=1,"ambiguous reference. Supply the exact Latin name")
    return next(iter(labels.values()),None)


def model(conditional=False,compatible=False,bundled=None):
    ensure((bool(conditional)+bool(compatible)+bool(bundled)<=1) and
           (bundled is None or bundled in BUNDLES.values()),"choose one model at a time")
    return next((key for key,v in BUNDLES.items() if v==bundled),
                "conditional" if conditional else "compatible" if compatible else "strict")


def co_scope(choice):
    return {"wide":"起点为宽范围。","guarded":"每个单位可独立撤去一项多来源信息，再合并余下位置。",
        "compatible":"先收窄到各处理组合中研究支持集合不被严格包含的位置。"}[choice]+(
        "假设可共同实现的纯补入组成立。最外层组共用一条原始边。多组可依赖同一条件。")


def evidence(q,basis,record,view):
    k=record["id"]
    if view=="jointfit":
        from .joint_review import support
        return support(q,basis,k)
    if record["kind"]=="supplemental":
        data={}
        for family,base,name in (("initial","conditional","decisions"),("verdict","screened","decisions"),
                                 ("support","conditional","evidence"),("mobile","screened","checks")):
            file=verified(q,DATA/base/basis/(name+".tsv.gz"))
            values=[r for r in rows(file) if r["id"]==k]
            if family=="mobile":
                data["trajectory_tests"]=len(values)
                data["trajectory_failures"]=[x for x in values if x["observed"]!="1" or int(x["disrupting"])]
            elif family=="support":
                data[family]=values
            else:
                data[family],=values
        if view in BUNDLES:
            from .bundle_report import impact
            folder=view_path(basis,view)
            for f in ("solution-groups","dependence"):
                verified(q,folder/(f+".tsv.gz"))
            data["impact"],=[x for x in impact(folder) if x["id"]==k]
            data["impact_note"]="仅计因此失去保证的含锚组。individual 只撤这一个组。component 同时撤掉内嵌组，只在最外层组上计算。"
            data["common_edges"]=[]
            for fit in q.info["integrated"][basis]["anchors"]["representatives"]:
                label=fit["label"]
                path=view_path(basis,view)/(label+"-groups.tsv.gz")
                line,=[x for x in rows(verified(q,path)) if x["id"]==k]
                data["common_edges"].append(dict(fit=label,**line))
        return data
    if view in BUNDLES:
        folder=view_path(basis,view)
        decision,=[r for r in rows(verified(q,folder/"decisions.tsv.gz")) if r["id"]==k]
        status,=[r for r in rows(verified(q,folder.parent/"comparison.tsv.gz")) if r["id"]==k]
        decision["assumptions"]=status
        if record["kind"]=="co_insertion":
            terms,=[r for r in rows(verified(q,folder/"dependence.tsv.gz")) if r["id"]==k]
            for f in ("conditions","components"):
                terms[f]=json.loads(terms[f])
            decision["dependence"]=terms
            decision["meaning"]=("对每棵骨架至少满足 D 或 I 一项。所选项中每个跨界单位至少需要所列一个纯补入组。"
                "components 只列最外层组的最小充分组合。essential 逐一撤去单个假设，其余不动时会失去该组。")
        return decision
    mode="compatible" if view=="compatible" else "strict"
    folder=DATA/VIEWS[mode]/basis
    source="compatible" if mode=="compatible" else "hull"
    decision,=[r for r in rows(verified(q,folder/(source+"-decisions.tsv.gz"))) if r["id"]==k]
    if mode=="compatible":
        decision["sensitivity"],=[r for r in rows(verified(q,folder/"sensitivity.tsv.gz")) if r["id"]==k]
    return decision


def integrated(q,basis,terms,conditional=False,members=False,offset=0,limit=25,newick=False,compatible=False,bundled=None,*,jointfit=False):
    check(q,basis,offset,limit)
    view=model(conditional,compatible,bundled)
    if jointfit:
        from .integrated import JOINT_BASES
        ensure(basis in JOINT_BASES and view=="strict","no joint search with that basis or options")
        view="jointfit"
    tree=tree_query(q,basis,view)
    result=dict(basis=basis,model=view,claim="domains."+basis,
        scope="每叶为登记单位。同一物种可含多个单位。未解多叉不证明同时分化。")
    if jointfit:
        result["claim"]="assembly."+basis
        result["scope"]+=" 固定原始锚树。四个联合搜索的局部解经投影与支持核验后取共同分组。"
        if len(terms)==1 and terms[0].startswith("tbg") and terms[0] not in tree.records:
            from .joint_review import support
            return dict(**result,absent=terms[0],evidence=support(q,basis,terms[0]))
    if compatible:
        result["scope"]+=" 相容版收窄了补位范围。sensitivity 只撤去多来源单位的一项补位信息，骨架和其他核树对照不变。"
    if bundled:
        result["scope"]+=" "+co_scope(bundled)
    terms=list(terms)
    ensure(terms,"need at least one lookup")
    query=references(q,basis,view,terms[0]) if len(terms)==1 and terms[0]!="root" and terms[0] not in tree.records else None
    wanted=set()
    if query:
        result["reference_test"]=query
        result["interpretation"]="仅在各来源一致标注的单位上对照名称。共同祖先可能还含大量其他单位。"
        field="ref_order" if query["rank"]=="order" else "ref_family"
        lookup="orders" if field=="ref_order" else "families"
        label=query["name"]
        wanted={r["unit"] for r in q.select("select unit from integrated_labels where "+field+"=?",label)}
        partial=q.select("select * from integrated_labels where "+field+"='' and instr(','||"+lookup+"||',',','||?||',')>0 order by unit",label)
        result["excluded_labels"]=dict(n=len(partial),example=partial[:min(10,limit)])
        if query["other"]:
            result["counterexample"]=detail(q,query["other"])
            from .label_sensitivity import diagnostic
            result["sensitivity"]=list(diagnostic(tree,q.select("select * from integrated_labels"),query))
            result["interpretation"]+=" 交叉诊断求最少移开多少个已标注单位才相容，至少保留两个目标和一个对照。未实际删除样本。"
        if not wanted:
            return result
        ensure(tree.mrca(wanted)==query["mrca"],"reference projection drift")
        k=query["mrca"]
    else:
        for term in terms:
            ensure(term=="root" or term in tree.records or not term.startswith("tbg"),
                   "group absent in this version. Try --conditional, --compatible, --bundled, another --basis or universe")
            v=tree.root if term=="root" else term if term in tree.records else unit_of(q,term)
            wanted.update(tree.descendants(v))
        k=tree.mrca(wanted)
    node=tree.records[k]
    result["node"]=node
    result["path"]=[dict(id=v,units=tree.n(v),kind=tree.records[v]["kind"]) for v in tree.path(k)]
    result["matches"]=len(wanted)
    result["additional"]=tree.n(k)-len(wanted)
    result["other_views"]=q.select("select basis,model,id,parent,kind from integrated_nodes where id=? order by basis,model",k)
    result["in_g8"]=bool(q.select("select 1 from extent_tree where id=?",k))
    if node["sample"]:
        result["unit"]=detail(q,node["sample"])
        if jointfit:
            from .joint_review import trajectory
            result["placement"]=trajectory(q,basis,node["sample"])
    else:
        result["evidence"]=evidence(q,basis,node,view)
    if members:
        content=sorted(wanted,key=tree.position.__getitem__) if query else tree.descendants(k)
    else:
        content=tree.children[k]
        if query:
            content=[v for v in content if not wanted.isdisjoint(tree.descendants(v))]
    labels={r["unit"]:r["lookup"] for r in q.select("select unit,lookup from integrated_labels")}
    page=[]
    for v in content[offset:offset+limit]:
        r=tree.records[v]
        page.append(dict(id=v,kind=r["kind"],units=tree.n(v),matches=len(wanted.intersection(tree.descendants(v))),
                         start=labels[tree.tips[tree.bounds[v][0]]],end=labels[tree.tips[tree.bounds[v][1]]]))
    result["page"]=dict(kind="members" if members else "children",total=len(content),offset=offset,items=page)
    if newick:
        subtree=Index(dict(tree.records[v],parent=tree.parent[v] if v!=k else "") for v in tree.pre
                      if node["position"]<=tree.records[v]["position"] and tree.bounds[v][1]<=tree.bounds[k][1])
        ensure(subtree.tips==tree.descendants(k),"invalid branch export")
        result["newick"]=subtree.newick()
    return result


def named_files(q,basis,variant):
    items=q.info["integrated"][basis]["anchors"]["representatives"]
    all_keys=[r["label"] for r in items]
    ensure(not variant or variant in all_keys,"unknown variant. Use "+" / ".join(all_keys))
    for label in ([variant] if variant else all_keys):
        sub=label if label!="solution" else ""
        path=DATA/"positions"/basis/sub
        group="inference" if basis=="g10" else "regraft"
        tree=DATA/group/"scores/candidate.tsv.gz" if label=="solution" else path/"anchor.tsv.gz"
        yield label,Index(rows(verified(q,tree))),path,DATA/"mobile"/basis/sub


def options(q,basis,label,u,compatible,bundled=None):
    if bundled:
        folder=DATA/"bundled"/basis/bundled
        row,=[r for r in rows(verified(q,folder/(label+"-units.tsv.gz"))) if r["unit"]==u]
        return row,sorted(unpack(row["positions"]))
    folder=DATA/("compatible" if compatible else "extensions")/basis
    suffix="-profiles.tsv.gz" if compatible else "-choices.tsv.gz"
    row,=[r for r in rows(verified(q,folder/(label+suffix))) if r["unit"]==u]
    return row,sorted(unpack(row["compatible" if compatible else "hull"]))


def unit_options(q,basis,u,variant,offset,limit,compatible=False,bundled=None):
    d=DATA/"extensions"/basis
    result=[]
    for label,tree,folder,mobile in named_files(q,basis,variant):
        row,=[r for r in rows(verified(q,d/(label+"-choices.tsv.gz"))) if r["unit"]==u]
        if compatible or bundled:
            votes,allowed=options(q,basis,label,u,compatible,bundled)
        else:
            allowed=sorted(unpack(row["hull"]))
        tests=[]
        for key in row["panels"].split(","):
            study=PANELS[key][1]
            evidence,=[r for r in rows(verified(q,folder/(key+".tsv"))) if r["unit"]==u]
            steps=[r for r in rows(verified(q,mobile/key/"paths.tsv.gz")) if r["query"]==evidence["query"]]
            nodes={r["edge"]:r["node"] for r in rows(verified(q,folder/(study+"-tree.tsv")))}
            tests.append(dict(panel=key,study=study,full=evidence["optima"],final=steps[-1]["edge"],
                node=nodes[steps[-1]["edge"]],moved=sum(int(x["move"]) for x in steps),
                changed=evidence["optima"]!=steps[-1]["edge"],relocations=steps,evidence=evidence))
        result.append(dict(variant=label,summary=row,panels=tests,total=len(allowed),offset=offset,
                positions=[dict(position=i,node=tree.pre[i-1],ancestor=tree.parent[tree.pre[i-1]],
                                tips=tree.n(tree.pre[i-1]),sample=tree.records[tree.pre[i-1]]["sample"])
                           for i in allowed[offset:offset+limit]]))
        if compatible:
            result[-1]["profile"]=votes
        if bundled:
            result[-1]["bundle"]=votes
    return result
def shown(q,queries,mask,offset,limit):
    page=list(bits(mask))[offset:offset+limit]
    units=[queries[i] for i in page]
    labels={}
    if units:
        labels={r["unit"]:r["lookup"] for r in q.select("select unit,lookup from integrated_labels where unit in ("+
                ",".join("?" for _ in units)+")",*units)}
    return dict(total=mask.bit_count(),offset=offset,items=[dict(unit=u,name=labels[u]) for u in units])


def co_bounds(q,folder,label,tree,queries,node):
    from .extensions import limits
    values=[]
    for x,r in zip(queries,rows(verified(q,folder/(label+"-units.tsv.gz"))),strict=True):
        ensure(x==r["unit"],"incorrect order in co-insertions")
        values.append(unpack(r["positions"],len(tree.pre)))
    for k,masks in limits(tree,values):
        if node==k:
            return dict(node=k,**{field:hex(mask) for field,mask in
                   zip(("d_min","d_max","i_min","i_max"),masks)},
                   **{field:str(mask.bit_count()) for field,mask in
                   zip(("strict_min","strict_max","incl_min","incl_max"),masks)})
    raise ValueError("missing anchor in co-insertion")


def placements(q,basis,term,unit=None,variant=None,offset=0,limit=25,compatible=False,bundled=None):
    check(q,basis,offset,limit)
    d=DATA/"extensions"/basis
    mode=model(False,compatible,bundled)
    folder=view_path(basis,mode)
    field="compatible" if compatible else "hull"
    info=q.info["integrated"][basis]["anchors"]
    queries=[r["unit"] for r in q.select("select unit from integrated_labels where anchor='' order by unit")]
    ensure(len(queries)==info["representatives"][0]["units"],"misaligned unit register")
    result=dict(basis=basis,model=mode,claim="domains."+basis,request=term,
             rule=("收窄到每套来源组合中支持集合不被严格包含的位置，再对这些组合取并。" if compatible else
                   "保留每种研究处理及敏感性情形的全部最优位置。"),
             interpretation="D 为严格在冠点以下，I 另含该节点的入边。必入和可入均为模型中的逐单位界限。")
    if bundled:
        result["rule"]=co_scope(bundled)
    if term.startswith("tbg"):
        hit=q.select("select distinct anchor from integrated_nodes where basis=? and id=?",basis,term)
        ensure(hit and hit[0]["anchor"],"not an anchor-bearing group. Use integrated --conditional")
        term=hit[0]["anchor"]
    if term=="root":
        term="i"+basis[1:]+"-n00001"
    if not (term.startswith("tbc") or term.startswith("i"+basis[1:]+"-")):
        u=unit_of(q,term)
        result["unit"]=detail(q,u)
        if u in queries:
            ensure(unit is None,"--unit requires an anchor as first argument")
            result["fits"]=unit_options(q,basis,u,variant,offset,limit,compatible,bundled)
            result["interpretation"]=("summary 中的范围按各骨架前序编号，1 为根干。panels 的边号仅用于该研究的投影树，"
                "relocations 的 best 按各轮重新编号。final 为末轮投影边。位点处理共享数据，不能当作独立重复。")
            return result
        term=q.select("select focal from extent_roster where unit=? and focal<>''",u)[0]["focal"]
    if unit:
        target=unit_of(q,unit)
        ensure(target in queries,"--unit expects a supplementary unit")
        bit=1<<queries.index(target)
        result["test"]=detail(q,target)
    basis_map=next((r for r in rows(verified(q,d/"anchors.tsv.gz"))
                    if term in (r["anchor"],r["anchor_id"])),None)
    if basis_map:
        result["anchor"]=basis_map
        result["candidates"]=[r for r in rows(verified(q,folder/("decisions.tsv.gz" if bundled else field+"-decisions.tsv.gz")))
                              if r["anchor_id"]==basis_map["anchor_id"]]
    else:
        result["screening"]="未经保留的候选分支。只报告首棵代表的范围。"
        ensure(variant in (None,"solution"),"unscreened candidates have no cross-fit key")
        variant="solution"
    trials=[]
    bounds=[]
    for label,tree,_,_ in named_files(q,basis,variant):
        matches=[r for r in rows(verified(q,(d if bundled else folder)/(label+"-bounds.tsv.gz")))
                 if (r["screened"]==basis_map["anchor_id"] if basis_map else r["node"]==term)]
        ensure(len(matches)==1,"unknown or ambiguous anchor")
        record=matches[0]
        node=record["node"]
        if bundled:
            record=co_bounds(q,folder,label,tree,queries,node)
        masks=[int(record[k],16) for k in ("d_min","d_max","i_min","i_max")]
        bounds.append(masks)
        trial=dict(variant=label,node=node,anchor_tips=tree.n(node),
                   counts={k:record[k] for k in ("strict_min","strict_max","incl_min","incl_max")})
        if unit:
            opt,allowed=options(q,basis,label,target,compatible,bundled)
            if compatible:
                trial["profile"]=opt
            if bundled:
                trial["bundle"]=opt
            part=defaultdict(list)
            left,right=tree.bounds[node]
            for pos in allowed:
                v=tree.pre[pos-1]
                a,b=tree.bounds[v]
                area="stem" if node==v else "descendant" if left<=a<=b<=right else "outside"
                part[area].append(v)
            trial["unit"]={r:dict(n=len(ns),items=ns[offset:offset+limit]) for r,ns in part.items()}
            trial["membership"]={k:bool(m&bit) for k,m in zip(("d_min","d_max","i_min","i_max"),masks)}
        trials.append(trial)
    result["tests"]=trials
    result["limits"]={}
    for name,index in (("D",0),("I",2)):
        lower=bounds[0][index]
        upper=0
        for row in bounds:
            lower&=row[index]
            upper|=row[index+1]
        result["limits"][name]=dict(must=shown(q,queries,lower,offset,limit),
                optional=shown(q,queries,upper^lower,offset,limit),excluded=len(queries)-upper.bit_count())
    return result
