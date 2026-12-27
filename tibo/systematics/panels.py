"""Four-way unrooted counts. An unresolved quartet is never broken by tip order."""
from fractions import Fraction
from math import fsum,prod
from . import DATA,ensure

# Folder, reference, tips, terminals outside the reference, number of trees.
PANELS={
    "chen":("chen-loci","chen",91,4,1005),
    "chen50":("chen-contracted","chen",91,4,1005),
    "onekp":("onekp-loci","onekp",692,486,410),
    "onekpraw":("onekp-uncontracted","onekp",692,486,410),
    "z24raw":("z24-raw","nuclear",9512,12,353),
    "z24cut":("z24-contracted","nuclear",9512,12,353),
    "z24retained":("z24-retained","nuclear",9512,12,353),
    "z24":("z24-loci","nuclear",9512,12,353),
}
PAIR={"chen50":"chen","onekp":"onekpraw","z24cut":"z24raw","z24":"z24retained"}
INDUCED={"z24retained":"z24raw","z24":"z24cut"}
STATE_NAMES={".":"missing","1":"AB|CD","2":"AC|BD","3":"BC|AD","*":"mixed","?":"unresolved"}
DETAIL=("a","b","c","d","ab","ac","bc","u")
CODES=DETAIL[4:]


def path(panel):
    return DATA/PANELS[panel][0]


def mark(cell):
    a,b,c,d,x,y,z,u=cell
    n=a*b*c*d
    ensure(min(cell)>=0 and x+y+z+u==n,"invalid four-way partition")
    return "." if n==0 else "1" if x==n else "2" if y==n else "3" if z==n else "?" if u==n else "*"


def majority(useful,upper=False,omit=False):
    n=len(useful)-int(omit)
    if n<=0:
        return ""
    terms=[(r[4]+(r[7] if upper else 0),prod(r[:4])) for r in useful]
    parts=[x/y for x,y in terms]
    total=fsum(parts)-(max(parts) if omit else 0)
    if abs(total-n/2)>1e-10:
        return int(total>n/2)
    exact=[Fraction(x,y) for x,y in terms]
    return int(2*(sum(exact)-(max(exact) if omit else 0))>n)


def summary(node,records):
    marks="".join(map(mark,records))
    useful=[r for r,t in zip(records,marks,strict=True) if t!="."]
    n=len(useful)
    complete=[marks.count(str(i)) for i in (1,2,3)]
    ans=dict(node=node,genes=len(marks),decisive=n,ab=complete[0],ac=complete[1],bc=complete[2],
             other=n-sum(complete),only_unresolved=marks.count("?"),
             partly_unresolved=sum(0<r[7]<prod(r[:4]) for r in useful),states=marks)
    absolute=[sum(r[i] for r in useful) for i in range(4,8)]
    ans.update(zip(("quartets_"+x for x in CODES),absolute,strict=True))
    def ratio(x,den=1):
        return format(x/den,".15g") if den else ""
    terms=[[r[i]/prod(r[:4]) for r in useful] for i in range(4,8)]
    f=list(map(fsum,terms))
    for k,x in zip(CODES,f,strict=True):
        ans["f_"+k]=ratio(x) if n else ""
        ans["q_"+k]=ratio(x,n)
    # These conditional means have a different denominator. Do not treat
    # each fully unresolved tree as one third of a vote for each topology.
    partial=[r for r in useful if sum(r[4:7])]
    ans["any_resolved"]=len(partial)
    for i,k in enumerate(CODES[:3],4):
        ans["conditional_"+k]=ratio(fsum(r[i]/sum(r[4:7]) for r in partial),len(partial))
    ans["gcf"]=ratio(ans["ab"],n)
    ans["pooled_q_ab"]=ratio(absolute[0],sum(absolute))
    ans["upper_ab"]=ratio(f[0]+f[3],n)
    ans["min_without_one"]=ratio(f[0]-max(terms[0]),n-1) if n>1 else ""
    ans["max_without_one"]=ratio(f[0]-min(terms[0]),n-1) if n>1 else ""
    ans.update(strict_mean=majority(useful),strict_after_any_one=majority(useful,omit=True),
               possible_mean_bound=majority(useful,upper=True),
               possible_after_any_one_bound=majority(useful,upper=True,omit=True))
    return ans


def contraction(raw,reduced):
    ensure(len(raw)==len(reduced)==8 and raw[:4]==reduced[:4] and
           all(x>=y for x,y in zip(raw[4:7],reduced[4:7],strict=True)) and raw[7]<=reduced[7],
           "loss of resolution must not add a quartet, sample or conflict")
