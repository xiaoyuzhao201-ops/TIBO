"""G47 exact arithmetic cross-check. Classify all deletions from a capped-share threshold."""

import argparse
import gzip
import io
import sys
from collections import Counter
from hashlib import sha256
from math import lcm
from pathlib import Path

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[2]))
from tibo.boundary_counts import CELL,walk
from tibo.boundary_input import Design,SOURCES
from tibo.boundary_scores import checked_ledger,read_profiles
from tibo.systematics import dump,ensure,rows

FIELDS="panel position locus node unit question record tip n vote n0 half0 n1 half1".split()


def classify(series):
    """The sum removed on deleting j and the worst remaining locus equals max + min(j, second)."""
    n=len(series)
    if n<3:
        if not n:
            return "missing",{}
        if n==1:
            return "single",{series[0][0]:"missing"}
        winner="mixed"
        for k,name in enumerate("ABC",2):
            if all(2*r[k]>r[1] for r in series):
                winner=name
        return winner,{r[0]:"single" for r in series}
    scale=lcm(*(r[1] for r in series))
    incumbent=default="mixed"
    measures=[[],[],[]]
    for i,den,a,b,c in series:
        weight=scale//den
        for col,x in zip(measures,(a,b,c),strict=True):
            col.append(weight*x)
    conditional=[]
    for name,col in zip("ABC",measures,strict=True):
        big=max(col)
        total=sum(col)
        threshold=2*(total-big)-(n-2)*scale
        if threshold>scale:
            ensure(incumbent=="mixed","ambiguous original majority")
            incumbent=name
        if threshold<=0:
            continue
        if threshold>2*big:
            ensure(default=="mixed","impossible dual majority")
            default=name
            continue
        drop=col.index(big)
        second=max(max(col[:drop],default=0),max(col[drop+1:],default=0))
        if threshold>2*second:
            ensure(default=="mixed","impossible dual majority")
            default=name
        else:
            conditional.append((name,threshold,col))
    if default!="mixed":
        ensure(not any(any(2*x<t for x in col) for _,t,col in conditional),"overlapping majorities")
    if not conditional and default==incumbent:
        return incumbent,{}
    changes={}
    for j,row in enumerate(series):
        now=default
        for name,t,col in conditional:
            if 2*col[j]<t:
                ensure(now=="mixed","two deletion majorities")
                now=name
        if now!=incumbent:
            changes[row[0]]=now
    return incumbent,changes


def audit(series):
    even=[r for r in series if r[0]%2==0]
    odd=[r for r in series if r[0]%2==1]
    full,a=classify(series)
    left,b=classify(even)
    right,c=classify(odd)
    old=(len(series),full,len(even),left,len(odd),right)
    changes={}
    for i in sorted(a.keys()|b.keys()|c.keys()):
        changes[i]=(len(series)-1,a.get(i,full),len(even)-int(i%2==0),b.get(i,left),
                      len(odd)-i%2,c.get(i,right))
    return old,changes


def compute(directory,export,*,alternate=False):
    if alternate:
        from tibo.sensitivity_counts import Alternate,COUNTS,HOME,REPLACE
        from tibo.sensitivity_scores import SCORES
        d=Alternate()
        profiles=iter(read_profiles(SCORES))
        ledger=checked_ledger(COUNTS,HOME/"independent")
        panels=REPLACE
    else:
        d=Design()
        profiles=iter(read_profiles())
        ledger=checked_ledger()
        panels=SOURCES
    summary={}
    running=sha256()
    with export.open("xb") as f,gzip.GzipFile(filename="",fileobj=f,mode="wb",mtime=0) as dest:
        def write(cells):
            line=("\t".join(map(str,cells))+"\n").encode("ascii")
            running.update(line)
            dest.write(line)
        write(FIELDS)
        for panel in panels:
            stats=Counter()
            for j,(row,samples,genes,block) in enumerate(walk(directory,d,panel,ledger)):
                node,q=row["node"],row["question"]
                ledger.pop((node,panel,q))
                covered=[[] for _ in samples]
                for k,(x,z,y,v,a,b,c,u) in enumerate(CELL.iter_unpack(block)):
                    n=a+b+c+u
                    if n!=x*z*y*v:
                        raise ValueError("denominator")
                    if n:
                        loc,idx=divmod(k,len(samples))
                        covered[idx].append((loc,n,a,b,c))
                for (unit,(m,tip)),items in zip(samples.items(),covered,strict=True):
                    main,changes=audit(items)
                    check=next(profiles)
                    ensure(check==(node,panel,q,unit,m,tip,*main),"original profile differs")
                    stats["profiles"]+=1
                    stats["original_cells"]+=len(genes)
                    stats["observed"]+=len(items)
                    stats["changed_rows"]+=len(changes)
                    stats["affected_profiles"]+=int(bool(changes))
                    for i,values in changes.items():
                        write((panel,i,genes[i],node,unit,q,m,tip,*values))
                if j%4000==0:
                    print(panel,j,dict(stats),flush=True)
            summary[panel]=dict(stats)
    ensure(not ledger and next(profiles,None) is None,"unmatched reference")
    return {"sha256":running.hexdigest(),"by_panel":summary}


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cells",required=True,type=Path)
    parser.add_argument("--export",required=True,type=Path)
    parser.add_argument("--alternate",action="store_true",help="G49 five replacement panels")
    args=parser.parse_args()
    meta=compute(args.cells,args.export,alternate=args.alternate)
    print(dump(meta))
