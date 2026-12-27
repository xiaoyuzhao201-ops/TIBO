"""Compile the curated files and archived extracts into a single TEL document."""
from . import ROOT
from .schema import LEGACY as COLLECTIONS
from .validate import read, validate, require

RELEASE = "r20261226.3"
BASE = ROOT / "data"
MODELS = {"young":"treePL · 154 Ma", "old":"treePL · 247 Ma"}
EXTRA = {"s05","s07","s08"}


def pair(zh,en):
    return {"zh":zh,"en":en}


def taxa():
    for row in (BASE/"taxa.psv").read_text().splitlines():
        if not row or row.startswith("#"):
            continue
        k, latin, zh, rank, evidence, aliases = row.split("|")
        out = dict(id=k, latin=latin, rank=rank, label=pair(zh or latin, latin),
                   evidence=evidence.split(), aliases=aliases.split(";") if aliases else [])
        if rank.startswith("f") and rank[1:].isdigit():
            out.update(rank="species",family=rank)
        yield out


def add_metric(doc, target, measure, value, axis, method, definition, evidence):
    doc["metrics"].append(dict(id=target+"."+measure.lower(),target=target,measure=measure,
                           value=value,axis=axis,method=method,definition=pair(*definition),evidence=[evidence]))


def assemble():
    doc = {k:[] for k in COLLECTIONS}
    doc.update(tel="0.1.3",release=RELEASE,dataset="literature",taxa=list(taxa()))
    doc.update(read(BASE/"sources.json"))
    doc.update(read(BASE/"claims.json"))
    byid = {t["id"]:t for t in doc["taxa"]}
    names = {a:t["id"] for t in doc["taxa"] for a in [t["latin"],*t["aliases"]]}
    cal = read(BASE/"calibrations.json")
    for tree in read(BASE/"trees.json"):
        tid = tree["id"]
        doc["trees"].append(tree)
        shape = tree.pop("shape",None)
        serial = 0

        def add(key, parent, label, **kw):
            nid = f"{tid}.{key}"
            doc["nodes"].append(dict(id=nid,tree=tid,parent=parent,label=label,**kw))
            return nid

        def manual(sub, parent):
            if isinstance(sub,str):
                return add(sub,parent,byid[sub]["label"],taxon=sub,
                           **({"extra":True} if sub in EXTRA else {}))
            key,*children = sub
            names_zh = {"cp":("两种海草的共同祖先","Cymodocea + Posidonia"),
                        "pz":("大叶藻与眼子菜属的共同祖先","Pondweed + eelgrass"),
                        "float":("两种漂浮植物的共同祖先","Floating pair"),
                        "tn":("水鳖科取样支","Sampled Hydrocharitaceae"),
                        "core":("核心类群取样支","Sampled core alismatids"),
                        "pair":("争议分支","Disputed grouping")}
            label = (pair("泽泻目取样根","Sampled Alismatales root") if not parent else
                     pair(*names_zh.get(key,("样本共同祖先","Sampled ancestor"))))
            node = add(key,parent,label,**({"disputed":True} if key=="pair" else {}))
            for kid in children:
                manual(kid,node)

        def imported(sub, parent, support=None):
            nonlocal serial
            serial += 1
            kids = sub["children"]
            info = {}
            if support:
                require(len(kids) == len(support["children"]) and sub["name"] == support["name"],
                        "calibration and support trees disagree")
            if tid == "ch18":
                dt = dict(estimate=sub["age"], model=tree["model"], evidence=["chen.archive"])
                if kids:
                    dt.update(younger=sub["younger"],older=sub["older"],interval="HPD95")
                info["times"] = [dt]
            else:
                info["times"] = [dict(estimate=sub[key],model=m,evidence=["pa.time","pa.model"])
                                 for key,m in MODELS.items()]
            if not kids:
                key = names[sub["name"]]
                label = byid[key]["label"]
                info["taxon"] = key
            else:
                key = f"n{serial:03}"
                label = pair("样本共同祖先","Sampled ancestor")
                if not parent:
                    label = pair("被子植物冠节点","Angiosperm crown") if tid=="pa70" else pair("泽泻目冠节点","Alismatales crown")
                if tid == "pa14" and parent == "pa14.n001" and len(kids) == 2:
                    label = pair("天南星科与核心泽泻类群","Araceae + core alismatids")
                    info["disputed"] = True
            node = add(key,parent,label,**info)
            if support and kids:
                for m in ("q1","q2","q3","pp1"):
                    is_pp = m == "pp1"
                    desc = (("主解析的局部后验概率","Local posterior of the main resolution") if is_pp else
                            ("原树该边的归一化四元组支持。q1 为主解析，q2、q3 为备选。",
                             "Normalized quartet support. q1 is the main resolution, q2 and q3 are alternatives."))
                    add_metric(doc,node,m,support[m],"topology" if is_pp else "concordance",
                               "ASTRAL-MP 5.15.5",desc,"pa.tree")
            for i,kid in enumerate(kids):
                imported(kid,node,support["children"][i] if support else None)

        if shape:
            manual(shape,None)
        elif tid == "pa14":
            imported(cal["families"],None,read(BASE/"paftol.json"))
        elif tid == "pa70":
            imported(cal["orders"],None)
        elif tid == "ch18":
            imported(read(BASE/"chen.json"),None)
    for m,value,method,zh,en in [
        ("BS",0,"RAxML","拼接树自举支持，尺度 0–100","Concatenation bootstrap, 0–100"),
        ("LPP",0.99,"ASTRAL","局部后验概率，尺度 0–1","Local posterior probability, 0–1"),
        ("ICA",0.3,"PhyParts","综合冲突二分的内部枝确定度","Internode certainty all"),
        ("QC",-0.24,"Quartet Sampling","四元组一致度","Quartet concordance"),
        ("QD",0.14,"Quartet Sampling","两种替代解析的均衡度","Quartet differential"),
        ("QI",0.99,"Quartet Sampling","信息性四元组比例","Quartet informativeness")]:
        add_metric(doc,"h0.pair",m,value,"topology" if m in ("BS","LPP") else "concordance",method,(zh,en),"chen.h0")
    return validate(doc)
