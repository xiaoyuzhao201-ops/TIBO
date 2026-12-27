"""Tip-conditioned quartet concordance across two dependent releases, never identity inference."""
from collections import Counter,defaultdict
from math import comb,fsum
import re
from . import DATA,ROOT,tsv,dump,rows,check_file,ensure
from .paired import PANELS,DIR,PRIMARY,TREATMENTS,path
from ..locus_science import content
from ..validate import read

FOLDER=DATA/"transfer"
FOCUS=("k4-s06578","k4-s06577","k4-s06575","k4-s06299","k4-s06300")
TYPES=("same","conflict","unresolved")
COUNTS=("loci","informative","opportunities",*TYPES)
ROSTERS=("controls","contrast")
CODES=("RR","Ts","Tr","star")


def roster(c):
    """Rebuild both rosters from the live occurrence tables after classification."""
    by=defaultdict(lambda:defaultdict(list))
    records={}
    units={r["record"]:r["unit"] for r in rows(DATA/"extent/roster.tsv.gz")}
    for key in ("kew4","nuclear"):
        for i,s in enumerate(c.trees[key].tips,1):
            r=c.samples[key][s]
            a=r["accepted_id"]
            records[s]=(str(i),r["id"],units[r["id"]],r["scientific_name"],a)
            if a:
                by[a][key].append(s)
    def pair(k,z):
        a,b=records[k],records[z]
        return dict(kew=k,nuclear=z,k=a[0],z=b[0],k_record=a[1],z_record=b[1],k_unit=a[2],z_unit=b[2],
                    k_name=a[3],z_name=b[3],k_accepted=a[4],z_accepted=b[4])
    linked=[pair(r["kew"],r["nuclear"]) for r in rows(DIR/"materials.tsv")]
    ensure(all(r["k_unit"]==r["z_unit"] for r in linked),"control pairing not corroborated by material index")
    names=[]
    ambiguous=[]
    for code in sorted(by,key=int):
        a,b=by[code]["kew4"],by[code]["nuclear"]
        if not a or not b or {records[k][2] for k in a}&{records[z][2] for z in b}:
            continue
        if len(a)==len(b)==1:
            names.append(pair(a[0],b[0]))
        else:
            ambiguous.append(dict(accepted=code,kew4=",".join(a),nuclear=",".join(b)))
    blocked=[r[k] for r in names for k in ("k_unit","z_unit")]
    forbidden=set(blocked)
    removed=[r for r in linked if r["k_unit"] in forbidden]
    overlap=sorted(k for k,n in Counter(blocked).items() if n>1)
    reduced=[r for r in linked if r["k_unit"] not in forbidden]
    ensure((len(linked),len(removed),len(names),len(ambiguous),len(forbidden))==(7401,9,1716,3,3431),
           "different controls or name-only pairs")
    def numbered(table):
        return [dict(pair=str(i),kind="control" if r["k_unit"]==r["z_unit"] else "name_only",**r)
                for i,r in enumerate(table,1)]
    result=dict(controls=numbered(linked),contrast=numbered(reduced+names))
    for file,table in dict(**result,removed=removed,nonunique=ambiguous).items():
        ensure(list(rows(FOLDER/(file+".tsv")))==table,"wrong pairing registry "+file)
    return result,overlap


def shares(r,pairs=1):
    a,b,c=(int(r[k]) for k in TYPES)
    total=a+b+c
    def ratio(x,n):
        return f"{x/n:.10f}" if n else ""
    ensure(min(a,b,c)>=0 and total==int(r["opportunities"]) and
           [r[k] for k in ("pooled","star_rate","resolved")]==[ratio(a,total),ratio(c,total),ratio(a,a+b)],
           "incorrect quartet totals or rates")
    n,d=int(r["loci"]),int(r["informative"])
    ensure(0<=d<=n<=353*pairs and (d>0)==bool(a+b) and (n>0)==bool(total),"invalid informative locus count")
    for field,num in (("mean",n),("mean_resolved",d)):
        ensure((num and 0<=float(r[field])<=1) or (not num and r[field]==""),"missing or invalid gene mean")


def association(n,a,b,c):
    ensure(n>=0 and min(a,b,c)>=0 and a+b+c==comb(n,3),"incorrect number of reference triples")
    return dict(references=n,same=a,conflict=b,unresolved=c,opportunities=a+b+c)


def review_panel(people,mode,panel):
    folder=FOLDER/mode/panel
    full=mode=="controls"
    meta=read(folder/"summary.json")
    ensure(meta["panel"]==panel and meta["left"]==check_file(PRIMARY/"topologies.tsv.gz")
           and meta["right"]==check_file(path(panel)/"topologies.tsv.gz"),"changed comparison input")
    markers={}
    expected=Counter()
    prior=DIR/PANELS[panel]
    for r,base in zip(rows(folder/"markers.tsv"),rows(prior/"loci.tsv"),strict=True):
        gene=r["locus"]
        numbers=[int(r[k]) for k in ("agreement","conflict","unresolved")]
        n,q=int(r["controls"]),int(r["queries"])
        ensure(base["locus"]==gene and gene not in markers and min(numbers)>=0 and n>=4 and
               0<=q<=(0 if full else 1716) and sum(numbers)==comb(n,4) and
               re.fullmatch("[0-9a-f]{64}",r["digest"]),"wrong locus tally")
        if full:
            ensure(n==int(base["tips"]) and numbers==[int(base[k]) for k in TYPES],
                   "control totals do not reproduce the original quartets")
        else:
            ensure(0<=int(base["tips"])-n<=9,"reference pool drift")
        markers[gene]=r
        expected.update({k:4*v for k,v in zip(TYPES,numbers)})
        expected["control"]+=n
        expected["name_only"]+=q
        expected["triples"]+=q*comb(n,3)
    ensure(len(markers)==353,"incomplete matched gene list")
    checked={r["pair"]:{} for r in people if r["kew"] in FOCUS}
    for r in rows(folder/"selected.tsv"):
        gene,i=r["locus"],r["pair"]
        ensure(i in checked and gene in markers and gene not in checked[i],"invalid focus item")
        t=people[int(i)-1]
        ensure((t["kew"],t["nuclear"])==(r["kew"],r["nuclear"]),"wrong focus registry")
        if r["both"]=="1":
            n=int(markers[gene]["controls"])-(t["kind"]=="control")
            ensure(int(r["references"])==n,"self counted in triple")
            checked[i][gene]=association(n,*(int(r[k]) for k in TYPES))
        else:
            ensure(r["both"]=="0" and all(r[k]=="" for k in ("references",*TYPES)),"missing marked as observed")
            checked[i][gene]=None
    grouped=defaultdict(list)
    groups=defaultdict(Counter)
    previous={r["kew"]:r for r in rows(prior/"materials.tsv")}
    output=[]
    for r,t in zip(rows(folder/"observations.tsv"),people,strict=True):
        i=r["pair"]
        ensure(i==t["pair"],"wrong terminal result order")
        shares(r)
        if t["kind"]=="control":
            ensure(r["loci"]==previous[t["kew"]]["both"],"incomplete tip coverage")
        if i in checked:
            ensure(checked[i].keys()==markers.keys(),"missing focus observation")
            hits=[v for v in checked[i].values() if v is not None]
            ensure(all(sum(v[k] for v in hits)==int(r[k]) for k in TYPES),"incorrect tip total")
            for mean,num,include in (("mean","loci",3),("mean_resolved","informative",2)):
                fractions=[v["same"]/d for v in hits if (d:=sum(v[k] for k in TYPES[:include]))]
                ensure(len(fractions)==int(r[num]) and
                       (not fractions or abs(float(r[mean])-fsum(fractions)/len(fractions))<1.01e-10),
                       "wrong focus average")
        grouped[t["kind"]].append(r)
        groups[t["kind"]].update({k:int(r[k]) for k in COUNTS})
        output.append({**t,**r})
    ensure(groups.keys()==meta["counts"].keys() and
           all(groups["control"][k]==expected[k] for k in TYPES) and
           all(t["loci"]==expected[k] for k,t in groups.items()),"invalid fourfold counts or locus totals")
    if not full:
        ensure(groups["name_only"]["opportunities"]==expected["triples"],"reference sample denominator drift")
    for k,t in groups.items():
        m=meta["counts"][k]
        shares(m,len(grouped[k]))
        ensure(t==Counter({field:m[field] for field in COUNTS}),"incorrect aggregated group")
        for f,h in (("mean","loci"),("mean_resolved","informative")):
            weight=fsum(float(r[f])*int(r[h]) for r in grouped[k] if r[f])
            ensure(abs(float(m[f])-weight/t[h])<1.01e-10,"incoherent group means")
    return output,meta["counts"],markers
def parse_graph(text,bound):
    """Only read previously validated, branch-length-free numeric Newick topologies."""
    ensure(text.startswith("(") and text.endswith(";"),"invalid numeric topology")
    stack=[]
    node=0
    graph=defaultdict(list)
    for s in re.findall(r"[(]|[)]|[0-9]+",text):
        if s==")":
            stack.pop()
        else:
            if s=="(":
                node-=1
                v=node
            else:
                v=int(s)
                ensure(0<v<=bound and v not in graph,"bad tip identifier")
            if stack:
                graph[stack[-1]].append(v)
                graph[v].append(stack[-1])
            if s=="(":
                stack.append(v)
    ensure(not stack and graph and all(len(adj)>=(1 if v>0 else 3) for v,adj in graph.items()),
           "incomplete numeric topology")
    return dict(graph)


def directions(tree,x):
    """Root at x. The other tips then induce all three-leaf comparisons incident to x."""
    route=[x]
    parent={x:None}
    for v in route:
        for k in tree[v]:
            if k!=parent[v]:
                ensure(k not in parent,"cyclic input tree")
                parent[k]=v
                route.append(k)
    ensure(len(parent)==len(tree),"unreachable vertex")
    return reversed(route[1:]),parent


def single(left,right,x,y,matching):
    """Match each resolved rooted triple once by the left cherry split and right third-leaf fork.

    A right child v contributes when two tips come from different left daughters and
    both sit in v, while the third comes from outside those daughters and is a sibling of v.
    Unobserved targets are retained as missing. Sums are integers throughout.
    """
    shared={i:j for i,j in matching.items() if i!=x and j!=y and i in left and j in right}
    n=len(shared)
    ensure(len(set(shared.values()))==n,"non-injective reference")
    exists=x in left and y in right
    result=dict(both=exists,left=x in left,right=y in right,common_references=n)
    if not exists:
        return result
    order,up=directions(right,y)
    count=Counter(shared.values())
    for k in order:
        count[up[k]]+=count[k]
    ensure(count[y]==n,"incorrect reference projection")
    resolved=sum(comb(count[v],2)*(count[p]-count[v]) for v,p in up.items() if p is not None)
    order,anc=directions(left,x)
    maps={}
    agree=0
    for k in order:
        if k in shared:
            cursor=shared[k]
            histogram={}
            while cursor is not None:
                histogram[cursor]=1
                cursor=up[cursor]
            maps[k]=histogram
            continue
        daughters=[maps.pop(c) for c in left[k] if c!=anc[k] and c in maps]
        if not daughters:
            continue
        if len(daughters)==1:
            maps[k]=daughters[0]
            continue
        ensure(len(daughters)==2,"left tree must resolve every triple")
        small,big=sorted(daughters,key=len)
        for v,pop in small.items():
            overlap=big.get(v,0)
            if v!=y and overlap:
                p=up[v]
                free=count[p]-count[v]-(small[p]-pop)-(big[p]-overlap)
                ensure(free>=0,"negative third-leaf count")
                agree+=pop*overlap*free
        for v,pop in small.items():
            big[v]=big.get(v,0)+pop
        maps[k]=big
    return {**result,**association(n,agree,resolved-agree,comb(n,3)-resolved)}


def local(people,counts):
    """Validate both the full fourth-leaf and the same-fourth-leaf comparisons."""
    d=FOLDER/"local"
    meta=read(d/"summary.json")
    focus=[next(r for r in people if r["kew"]==s) for s in FOCUS[:3]]
    ensure(meta["inputs"]==check_file(FOLDER/"contrast.tsv") and meta["labels"]==focus and
           [x["nuclear"] for x in focus]==["s03957","s14439","s18101"],"changed local group")
    singletons={}
    by_source=defaultdict(list)
    matched=defaultdict(list)
    paired=defaultdict(list)
    histogram=defaultdict(Counter)
    for row in rows(d/"single.tsv"):
        g,k=row["locus"],row["source"]
        ensure(k in ("kew",*PANELS) and g in counts["z24"] and (g,k) not in singletons and
               row["trio"] in ("0","1"),"wrong local roster")
        if row["trio"]=="1":
            vals=[int(row[c]) for c in CODES]
            ensure(min(vals)>=0 and sum(vals)==int(row["visible"]),"wrong fourth leaf total")
        else:
            ensure(not any(row[c] for c in CODES),"missing trio treated as a discordance")
            vals=[]
        singletons[g,k]=vals
        by_source[k].append(vals)
    seen=set()
    for row in rows(d/"paired.tsv"):
        g,k=row["locus"],row["panel"]
        ensure(k in PANELS and g in counts[k] and (g,k) not in seen,"repeated paired locus")
        seen.add((g,k))
        left,right=singletons[g,"kew"],singletons[g,k]
        n=int(row["fourth"])
        ensure(0<=int(counts[k][g]["controls"])-n<=1 and
               row["both"]==str(int(bool(left and right))),"wrong matched fourth leaf sample")
        if left and right:
            ensure(n==int(counts[k][g]["controls"])-1,"trio sample counted twice")
            table=[[int(row[a+"_"+b]) for b in CODES] for a in CODES]
            a=list(map(sum,table))
            b=list(map(sum,zip(*table)))
            ensure(min(map(min,table))>=0 and sum(a)==sum(b)==n and
                   all(x<=u and y<=v for x,u,y,v in zip(a,left,b,right)),"wrong paired projection")
            histogram[k].update(same=sum(table[j][j] for j in range(3)),
                                star=a[-1]+b[-1]-table[-1][-1],total=n)
        else:
            ensure(not any(row[a+"_"+b] for a in CODES for b in CODES),"false paired observation")
            a,b=[],[]
        matched[k].append(a)
        paired[k].append(b)
    def summary(data):
        active=[x for x in data if sum(x)]
        resolved=[x for x in active if sum(x[:3])]
        return dict(available=len(active),resolved_loci=len(resolved),
            pooled={k:sum(x[j] for x in active) for j,k in enumerate(CODES)},
            locus_mean_resolved={k:fsum(x[j]/sum(x[:3]) for x in resolved)/len(resolved) if resolved else None
                                 for j,k in enumerate(CODES[:3])},
            most={k:sum(x[j]>max(x[:j]+x[j+1:3]) for x in resolved) for j,k in enumerate(CODES[:3])})
    ensure(len(singletons)==353*5 and len(seen)==353*4 and
           {k:summary(v) for k,v in by_source.items()}==meta["single"] and
           {k:dict(kew=summary(matched[k]),**{k:summary(paired[k])}) for k in PANELS}==meta["paired"],
           "incorrect local statistics")
    for k,h in histogram.items():
        h["conflict"]=h["total"]-h["same"]-h["star"]
    return dict(**meta,matched_quartets=dict(histogram))
def publication(c):
    rosters,repeated=roster(c)
    report=dict(reused_units=repeated,counts={},evidence="ev.tip.versions",treatments=TREATMENTS)
    markers={}
    for mode,people in rosters.items():
        groups=report["counts"][mode]={}
        for panel in PANELS:
            table,totals,marker=review_panel(people,mode,panel)
            groups[panel]=totals
            if mode=="contrast":
                markers[panel]=marker
            yield f"concordance/{mode}/{panel}.tsv",tsv(table)
    report["local"]=local(rosters["contrast"],markers)
    from .discordant import audit
    links,checks=audit()
    report["substitutions"]=dict(targets=len(links),original=len({r["control"] for r in links.values()}),
              evidence="ev.tip.substitutions",categories={k:Counter(r["verdict"] for r in checks if r["panel"]==k)
                                                        for k in PANELS},
              consistent=Counter(r["across_treatments"] or "not_consistent" for r in checks if r["panel"]=="z24"))
    yield "concordance/substitutions.tsv",tsv({**links[r["id"]],**r} for r in checks)
    yield "concordance/summary.json",dump(report)
    yield "concordance/README.md",guide(report)


def guide(report):
    lines=["# 登记材料逐位点对读","",
        "每个目标与同时可见的任意三个共同参照组成四叶组，比较 Kew 4.0 与 Z24 同一编号的两棵基因树。"
        "同向、冲突、未解各计一次。全体和单材料的比例都不是身份正确概率。","",
        "完整控制组包含 7,401 对共同登记，所有目标的同向、冲突、未解整数和分别等于[全局统计](../paired/summary.json)的四倍。"
        "另在对照名册排除与同名目标重叠的 9 对，余下 7,392 对作为共同参照。"
        "同名对照的 1,716 对只是接受名编号相同，两个单位仍分开。共有 3,431 个不同单位，其中一份跨对复用。","",
        "| Z24 处理 | 对照类型 | 目标与位点组合 | 合并同向率 | 等权均值 | 已解中的同向率 | 未解率 |",
        "|---|---|---:|---:|---:|---:|---:|"]
    for panel in ("z24","z24raw","z24cut","z24retained"):
        for mode,k,tag in (("controls","control","全登记"),("contrast","control","扣除重叠"),("contrast","name_only","只同接受名")):
            r=report["counts"][mode][panel][k]
            lines.append(f"| [{TREATMENTS[panel]}]({mode}/{panel}.tsv) | {tag} | {r['loci']:,} | "+
                 " | ".join(f"{float(r[x]):.4%}" for x in ("pooled","mean","resolved","star_rate"))+" |")
    h=report["local"]["matched_quartets"]["z24"]
    lines.extend(["","合并比例按四叶组机会加权，等权均值以可比较的“目标、位点”组合为单位。"
        "同一棵树贡献很多重叠的四叶组，四种处理也共享资料。不能将分母当作独立观测次数。","",
        f"四心木及两份醋栗的主版比较共有 {h['total']:,} 个相同第四叶的组合，{h['same']:,} 个同向，"
        f"{h['conflict']:,} 个冲突，{h['star']:,} 个未解。[逐对及局部统计](summary.json)记录三种配对含义。","",
        "在项目根目录运行 `.venv/bin/python -m tibo concordance s03957 --gene 5257`。"
        "不加位点时列出该材料的累计结果，加位点则直接从数字拓扑重新计数。"
        "`--panel z24raw` 等参数选择处理，`--roster controls` 只看原共同登记。"])
    s=report["substitutions"]["consistent"]
    lines.extend(["","## 保持一端、同一位点、同一批参照不变","",
        "九个登记配对可构造十种[单端替换检验](substitutions.tsv)。比较原登记相连与另一个同接受名的对象，"
        "只保留两种配法都观测到的位点。以原登记同向率减同名同向率，low、high 是等权单删均值范围。"
        "每项处理内要求合并差值与每一次单删均值严格同号。","",
        f"四种处理均满足条件的比较中，{s.get('registered',0)} 项原登记同向率较高，"
        f"{s.get('accepted_name',0)} 项同接受名对象较高，另有 {s.get('not_consistent',0)} 项未满足跨处理条件。"
        "共用登记、位点与参照，不能当作身份鉴定或独立重复，不改动分类。","",
        "用 `.venv/bin/python -m tibo concordance s01068` 查看涉及该末端的替换，"
        "附加 `--gene 4471` 会同时显示该位点缺测或计数。"])
    return "\n".join(lines)+"\n"


def query(root,term=None,gene=None,panel="z24",roster=None):
    """Lookup cumulative evidence and recompute a requested tip × locus cell on demand."""
    manifest=read(root/"manifest.json")
    def verified(file,original=True):
        relative=file.relative_to(ROOT if original else root).as_posix()
        digests=manifest["inputs" if original else "outputs"]
        ensure(relative in digests and digests[relative]==check_file(file),"unverified comparison "+relative)
        return file
    ensure(panel in PANELS and (roster is None or roster in ROSTERS),"unknown comparison")
    report=read(verified(root/"concordance/summary.json",False))
    scopes={}
    result=dict(panel=panel,treatment=TREATMENTS[panel],term=term,gene=gene,evidence=report["evidence"],rosters=scopes,
        scope="每个目标与三个共同参照比较。controls 用全部共同登记，contrast 先移除与同接受名对照重叠的九对。"
        "同名材料保留不同登记，不能据一致率确认身份。不同处理、目标与四元组相互依赖。"
        "pooled 按四元组机会合并，mean 是有机会的目标与位点组合等权均值，resolved 排除未解。")
    if not term and not gene:
        result["rosters"]={m:totals[panel] for m,totals in report["counts"].items() if not roster or m==roster}
        if "substitutions" in report:
            result["substitutions"]=report["substitutions"]
        result["reused_units"]=report["reused_units"]
        result["local"]=report["local"]["matched_quartets"][panel]
        return result
    targets={}
    if term:
        term=term.strip()
        units={r["unit"] for r in rows(verified(DATA/"extent/roster.tsv.gz"))
               if term in (r["record"],r["unit"],r["sample"])}
        ensure(len(units)<=1,"ambiguous sample. Supply a permanent record or unit")
        def include(person):
            return term in (person["kew"],person["nuclear"],person["k_record"],person["z_record"]) or any(
                person[s+"_unit"] in units or person[s+"_name"].casefold()==term.casefold() for s in ("k","z"))
    for mode in ([roster] if roster else ROSTERS):
        folder=FOLDER/mode/panel
        people=list(rows(verified(root/"concordance"/mode/(panel+".tsv"),False)))
        matches=[t for t in people if include(t)] if term else []
        if term and not matches:
            continue
        item=scopes[mode]=dict(totals=report["counts"][mode][panel],pairs=matches)
        if gene is not None:
            marker=next((r for r in rows(verified(folder/"markers.tsv")) if r["locus"]==gene),None)
            ensure(marker is not None,"unknown matched locus")
            item["gene"]=marker
            if matches:
                targets[mode]=(people,folder)
    ensure(scopes,"no paired specimen or unambiguous name contrast for this input in the selected roster")
    if term and "substitutions" in report:
        hits={mode:{p["pair"] for p in payload["pairs"]} for mode,payload in scopes.items()}
        profiles=[r for r in rows(verified(root/"concordance/substitutions.tsv",False))
                  if r["panel"]==panel and any(r[field] in hits.get(mode,set())
                      for mode,field in (("controls","control"),("contrast","contrast")))]
        if profiles:
            result["substitutions"]=dict(evidence=report["substitutions"]["evidence"],profiles=profiles,
                interpretation="原登记同向率减同接受名替换的同向率。仅比较同号位点、相同参照。不判定样本身份。")
            if gene is not None:
                found={r["id"]:r for r in rows(verified(FOLDER/"substitutions"/(panel+".tsv"))) if r["locus"]==gene}
                for item in profiles:
                    item["locus_counts"]=found[item["id"]]
    if targets:
        def load(d,n):
            newick=next(t for g,t in content(verified(d/"topologies.tsv.gz"),"locus\ttree") if g==gene)
            return parse_graph(newick,n)
        a,b=load(PRIMARY,20485),load(path(panel),9524)
        for mode,(people,folder) in targets.items():
            ref={int(p["k"]):int(p["z"]) for p in people if p["kind"]=="control"}
            common={k:z for k,z in ref.items() if k in a and z in b}
            ensure(len(common)==int(scopes[mode]["gene"]["controls"]),"reference presence differs")
            examples={r["pair"]:r for r in rows(verified(folder/"selected.tsv")) if r["locus"]==gene}
            for p in scopes[mode]["pairs"]:
                k,z=int(p["k"]),int(p["z"])
                cell=p["locus_counts"]=single(a,b,k,z,common)
                if (prior:=examples.get(p["pair"])):
                    ensure(int(prior["both"])==cell["both"] and
                        (not cell["both"] or all(str(cell[f])==prior[f] for f in (*TYPES,"references"))),
                        "disagreement with saved fourth-leaf counts")
                if mode=="contrast" and p["kew"] in FOCUS[:3]:
                    result["trio"]=dict(labels=report["local"]["labels"],codes=report["local"]["codes"],
                        full=[r for r in rows(verified(FOLDER/"local/single.tsv")) if r["locus"]==gene and
                              r["source"] in ("kew",panel)],
                        matched=next(r for r in rows(verified(FOLDER/"local/paired.tsv")) if
                                     r["locus"]==gene and r["panel"]==panel))
    return result
