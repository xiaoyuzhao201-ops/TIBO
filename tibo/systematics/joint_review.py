"""Per-case evidence from joint nuclear fits and constrained trait reconstructions."""
from fractions import Fraction
from . import DATA,rows,ensure
from .domain_query import verified,check
from .integrated import JOINT_BASES,view_path
from ..validate import read
from ..fieldwork import COLUMNS,SCOPES

CASES=tuple(x+"-"+y for x in ("forward","reverse") for y in ("pooled","balanced"))
OLD=tuple(x+"_"+y+"_exact" for x in ("prior","simultaneous") for y in ("screen","raw"))
TRIALS=(*OLD,*CASES,"chen")
FOLDER=DATA/"diagnoses/stratiotes"


def overview(q,basis):
    check(q,basis,0,1)
    ensure(basis in JOINT_BASES,"not jointly estimated")
    root=view_path(basis,"jointfit").parent
    report=read(verified(q,root/"comparison/summary.json"))
    runs=[]
    for key in CASES:
        entry=read(verified(q,root/"fits"/key/"summary.json"))
        entry.pop("inputs")
        kernel=read(verified(q,root/"kernels"/key/"summary.json"))
        runs.append(dict(**entry,kernel=kernel))
    ensure(report==q.info["integrated"][basis]["jointfit"],"different joint results")
    return dict(claim="assembly."+basis,report=report,runs=runs,
                interpretation="局部搜索。只在这四种情景及其相同投影等价类中取交，无法代表全局最优或独立抽样。")


def trajectory(q,basis,unit):
    root=view_path(basis,"jointfit").parent
    cases={}
    for key in CASES:
        table=verified(q,root/"fits"/key/"choices.tsv.gz")
        moves=[r for r in rows(table) if r["unit"]==unit]
        if moves:
            cases[key]=moves
    ensure(len(cases) in (0,len(CASES)),"partial placement trajectory")
    if cases:
        return dict(fixed=False,cases=cases,explanation="位置序号依赖当轮树的前序。并列位置按研究投影核查。")
    return dict(fixed=True,explanation="锚材料诱导树在联合搜索中固定，不为每个研究单独优化。")


def support(q,basis,k):
    path=view_path(basis,"jointfit")
    def matches(name):
        return [r for r in rows(verified(q,path/(name+".tsv.gz"))) if r["id"]==k]
    decision=matches("decisions")
    prior=matches("comparisons")
    witnesses=matches("witnesses")
    ensure((decision or prior) and len(prior)<=1 and len(decision)<=1,"unknown group in joint comparisons")
    report=dict(decision=decision[0] if decision else None,prior=prior[0] if prior else None,witnesses=witnesses)
    if decision:
        report["occurrences"]=decision[0]["occurrences"]
    elif prior:
        report["interpretation"]={"refuted":"至少一种情景的局部最优树在可观察投影内有反例，不能由此断言生物学上不成立。",
          "absent":"至少一棵联合树没有这条边，所列投影没有直接交叉。",
          "displayed_optional":"有同样研究投影的树不显示此组。",
          "tie_sensitive":"并列补入位置改变了研究投影。"}[prior[0]["result"]]
    return report


def marine_options(q):
    q.add_argument("--case",choices=TRIALS,help="default compares all trials")
    q.add_argument("--field",choices=(*COLUMNS,"author_form"),default="marine")
    q.add_argument("--scope",choices=SCOPES,default="all")
    q.add_argument("--root",choices=("0","1","free","Emergent","Terrestrial"))
    q.add_argument("--ordered",action="store_true",help="ordered four-state costs for author_form")
    q.add_argument("--ratio",help="gain/loss, positive fraction or 'all'. Defaults to equal costs")
    q.add_argument("--audit",choices=("single","certificate","offshoots","relaxed","projected","support","paired","masked","triples"))


def accepts(r,weight):
    lower=Fraction(r["lower"])
    if r["kind"]=="tie":
        return lower==weight
    return lower<weight and (r["upper"]=="infinity" or weight<Fraction(r["upper"]))


def history(q,args):
    trials=(args.case,) if args.case else TRIALS
    if args.audit:
        ensure(args.field=="marine" and args.scope=="all" and not args.ordered and not args.root and not args.ratio,
               "audit has its own fixed coding and cost assumptions")
        if args.audit in ("support","paired"):
            ensure(not args.case,"observed quartet results pertain to all four joint trials")
            file="support" if args.audit=="support" else "pairs-summary"
            return dict(claim="ev.stratiotes",rows=list(rows(verified(q,FOLDER/(file+".tsv")))),
                note="A 是 Stratiotes，B 为其候选姊妹侧，C 为隔壁分支，D 为其余。U 表示未解。同一位点的四元组相互依赖。")
        if args.audit in ("masked","triples"):
            ensure(args.case!="chen","no 388-unit diagnostic for Chen alone")
            results={s:list(rows(verified(q,DATA/"marine/g10"/s/(args.audit+".tsv")))) for s in trials if s!="chen"}
            if args.audit=="masked":
                results={s:[r for r in items if r["changed"]=="1"] for s,items in results.items()}
            return dict(claim="ev.marine",audit=args.audit,cases=results,
                        note="只列改变等价最优组合的遮蔽，或预选的三叶。根固定非海生，进出等价。")
        table=verified(q,FOLDER/(args.audit+".tsv"))
        output=[r for r in rows(table) if r["trial"] in trials]
        ensure(output,"the requested diagnostic does not apply to this trial")
        note=("relaxed 表中 a、b、c 为 k4-s00100、k4-s00090、k4-s00102。"
              "certificate 表中每行是 a 与 b 比与 c 近的独立可核对约束。"
              "条件为狭义、根非海生、只允许一次进入。")
        return dict(claim="ev.stratiotes",audit=args.audit,rows=output,note=note)
    four=args.field=="author_form"
    condition=args.root or ("free" if four else "0")
    ensure(condition in (("free","Terrestrial","Emergent") if four else ("0","1","free")),"invalid root for this field")
    ensure(not (four and args.ratio) and not (not four and args.ordered),"wrong cost option for this field")
    suffix="four" if four else "ratios"
    ratio=args.ratio or "1"
    if ratio!="all":
        try:
            weight=Fraction(ratio)
        except (ValueError,ZeroDivisionError) as exc:
            raise ValueError("invalid gain/loss ratio") from exc
        ensure(weight>0,"strictly positive gain/loss required")
    output={}
    for s in trials:
        table=verified(q,DATA/"marine/g10"/s/(suffix+".tsv"))
        data=[r for r in rows(table) if r["scope"]==args.scope]
        if four:
            costs="ordered" if args.ordered else "equal"
            items=[r for r in data if r["start"]==condition and r["costs"]==costs]
        else:
            items=[r for r in data if r["field"]==args.field and r["root"]==condition
                   and (ratio=="all" or accepts(r,weight))]
        ensure(items,"no histories for this configuration")
        output[s]=items
    return dict(claim="spectrum.g10",field=args.field,scope=args.scope,root=condition,
        costs=costs if four else ratio,cases=output,
        note="每棵相容树分别求最小代价。不同最优组合的个数不表示概率。二态 pairs 内为进入次数/退出次数。")
