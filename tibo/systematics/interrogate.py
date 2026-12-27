"""Query a registered triplet without resolving by spelling or by published ranks."""
import json
from . import ensure,rows,check_file
from .common import Profile,mapped,prune,implication
from .materials import STUDIES
from .placement import screened
from .synthesis import MODES
from .balanced import VERSION
from .tree import Index


def observation(tree,abc):
    if not all(abc):
        return dict(state="partial",matched=sum(bool(x) for x in abc))
    root=tree.mrca(abc)
    for i,j,z in ((0,1,"ab|c"),(0,2,"ac|b"),(1,2,"bc|a")):
        group=tree.mrca((abc[i],abc[j]))
        if group!=root:
            return dict(state=z,ancestor=root,pair_ancestor=group,pair_scope=tree.n(group),
                        original_support=tree.confidence(group))
    return dict(state="fan",ancestor=root)


def read_trees(q):
    for study in (*STUDIES,"ena","synthesis","balanced"):
        def records():
            for r in q.db.execute("""SELECT node,parent,sample,raw FROM branches WHERE study=?
                                     ORDER BY leaf_l,depth""",(study,)):
                yield json.loads(r["raw"]) if r["raw"] else dict(id=r["node"],parent=r["parent"],sample=r["sample"])
        yield study,Index(records())


def triplet(q,folder,terms,mode="all",details=False,basis="both"):
    ensure(q.info.get("balanced",{}).get("release")==VERSION,"requires G7 files and index")
    ensure(mode in (*MODES,"all") and len(terms)==3,"unknown profile or wrong number of terms")
    occurrences=[]
    for x in terms:
        match=q.select("SELECT id,study,sample,scientific_name FROM material WHERE sample=? OR id=?",x,x)
        ensure(len(match)==1 and match[0]["study"] in STUDIES,
               "use a tbm ID or an exact nuclear source code from search")
        occurrences.append(match[0])
    ensure(len({v["id"] for v in occurrences})==3,"repeated occurrence")
    trees=dict(read_trees(q))

    def checked(path,edition="synthesis"):
        rel=edition+"/"+path
        ensure(q.info["outputs"].get(rel)==check_file(folder/rel),"unverified synthesis table "+rel)
        return rows(folder/rel)

    output={}
    ensure(basis in ("both","prior","simultaneous"),"unknown treatment")
    initial=Index(trees["kew4"].contraction(trees["kew4"].screen()))
    cases=[(label,key,params[1]) for key,params in MODES.items()
           for label in ("prior","simultaneous") if basis in (label,"both")]
    for label,key,screen in cases:
        edition="balanced" if label=="simultaneous" else "synthesis"
        original=initial if label=="simultaneous" else trees["ena"]
        case=label+"_"+key
        if mode!="all" and key!=mode:
            continue
        units=list(checked(key+"/units.tsv"))
        location={x:r for r in units for x in r["materials"].split(",")}
        record=[location[x["id"]] for x in occurrences]
        abc=tuple(v["unit"] for v in record)
        if len(set(abc))<3:
            output[case]=dict(status="same_comparison_unit",units=record)
            continue
        normalized={}
        raw={}
        for study in STUDIES:
            links={r[study]:r["unit"] for r in units if r[study]}
            tree=original if study=="kew4" else (screened(study,trees[study]) if screen else trees[study])
            normalized[study]=mapped(tree,links)
            raw[study]=observation(trees[study],[x[study] for x in record])
        restricted,excluded=prune(normalized,checked(key+"/conflicts.tsv",edition))
        p=Profile(restricted)
        solution=Index(checked(key+"/witness.tsv",edition))
        p.verify(solution)
        conclusion=implication(p,abc)
        if not details:
            conclusion.pop("path")
        display=observation(solution,abc)["state"]
        ensure(display in conclusion["possible"],"witness contradiction")
        raw["ena"]=observation(trees["ena"],[x["kew4"] for x in record])
        raw["balanced"]=observation(trees["balanced"],[x["kew4"] for x in record])
        raw["synthesis"]=observation(trees["synthesis"],[x["kew4"] for x in record])
        output[case]=dict(status="evaluated",units=record,published_and_derived=raw,
            retained={s:observation(t,[x["unit"] if x[s] else "" for x in record]) for s,t in restricted.items()},
            one_witness=display,**conclusion)
    possible={v.get("required") for v in output.values()}
    consistent=possible.pop() if len(possible)==1 else None
    return dict(release=VERSION,required_in_selected=consistent,query=dict(zip("abc",occurrences)),scenarios=output,
        note="ab|c 表示 a 和 b 在三者中更近。required 只相对于该方案的保留约束。fan 表示可保留三分叉。"
             "原始支持值属于整条来源枝，不能作为三元关系的置信度。")
