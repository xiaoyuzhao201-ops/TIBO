"""One-to-one matched public run identifiers. Study-level accession numbers are excluded."""
from collections import defaultdict, Counter
import re
from . import ensure


def tokens(row):
    code=row.get("accession") or row.get("data_source","").lstrip("$")
    if re.fullmatch(r"[EDS]RR\d+(?:_[EDS]RR\d+)*",code):
        return set(code.split("_"))
    return set()


def pairs(left,right):
    by_run=defaultdict(set)
    for sample,r in right.items():
        for code in tokens(r):
            by_run[code].add(sample)
    edges=defaultdict(list)
    for sample,r in left.items():
        for code in sorted(tokens(r)):
            for peer in sorted(by_run[code]):
                edges[sample,peer].append(code)
    nl,nr=Counter(a for a,b in edges),Counter(b for a,b in edges)
    for (a,b),codes in sorted(edges.items()):
        l,r=left[a],right[b]
        unique=nl[a]==nr[b]==1
        flagged=bool(l.get("possible_issues") or r.get("possible_issues")
                     or l.get("review_flag") or r.get("review_flag"))
        yield dict(left=a,right=b,runs=",".join(codes),both_exclusive=int(unique),
                   left_name=l["scientific_name"],right_name=r["scientific_name"],
                   same_name=int(l["scientific_name"]==r["scientific_name"]),
                   same_set=int(tokens(l)==tokens(r)),flagged=int(flagged))


def link_runs(left,right,exclude_flags=False):
    """Only run overlap and an injectivity check. Identical identification is not required."""
    a,b={},{}
    for item in pairs(left,right):
        if item["both_exclusive"] and not (exclude_flags and item["flagged"]):
            a[item["left"]]=b[item["right"]]=item["runs"]
    ensure(len(set(a.values()))==len(a)==len(b),"run mapping is not injective")
    return a,b


def identity_sensitivity(c):
    """Remove name edges competing for a run-linked endpoint. Never merge the two graphs."""
    from .compare import overlap,compare,Crossings
    blocked=set(c.alternative_veto["runs"])
    dropped=[]
    for study in ("nuclear","chen","onekp","plastid"):
        meta=c.samples["kew4"],c.samples[study]
        a,b=overlap(*meta,"strict")
        if study in ("nuclear","chen"):
            u,v=link_runs(*meta)
            ai,bi,ui,vi=[{w:i for i,w in t.items()} for t in (a,b,u,v)]
            for wid in sorted(ai):
                k,r=ai[wid],bi[wid]
                via_left=vi.get(u.get(k))
                via_right=ui.get(v.get(r))
                if via_left not in (None,r) or via_right not in (None,k):
                    dropped.append(dict(peer=study,wcvp=wid,left=k,right=r,left_runs_with=via_left or "",
                                 right_runs_with=via_right or "",name=meta[0][k]["scientific_name"]))
                    del a[k],b[r]
        _,x,y=compare(c.trees["kew4"],c.trees[study],a,b)
        index=Crossings(y)
        for cluster,chain in x.items():
            if next(index.matches(cluster),None) is not None:
                blocked.update(chain)
    keep=c.majority-blocked
    standard=set(c.tibo.pre)
    notes=dict(removed_name_links=len(dropped),restored=sorted(keep-standard),
               newly_excluded=sorted(standard-keep),internal=len(keep)-len(c.tibo.tips)-1)
    return dropped,notes,keep
