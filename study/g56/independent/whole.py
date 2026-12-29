"""G56 post hoc cross-check. Address all G40 whole choices by bits, no Cartesian compression."""
import argparse
import sys
from collections import Counter,defaultdict
from fractions import Fraction
from hashlib import sha256
from math import prod
from pathlib import Path

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[2]))
from study.g56.independent.check import (LAYERS, PANELS, FOCUS,Universe,requests,baseline,branches,outermost,
     match,check,decode,index,read,read44,maximal,closed,layout_count,pattern_count,outside,powerset)
from study.g44.independent.check import components,outside as coordinates


def enumeration(whole,hard):
    """One bit per maximal whole-only plan, including plans not used by any tuple."""
    edges=whole.solve(hard).conflicts
    graph=defaultdict(set)
    for a,b in edges:
        graph[a].add(b)
        graph[b].add(a)
    fixed=hard-graph.keys()
    parts=[list(maximal(g,edges)) for g in components(graph)]
    it=coordinates(parts)
    full=next(it)
    live=defaultdict(int)
    size={len(fixed):full}
    for options in parts:
        positions=defaultdict(int)
        for expected in options:
            selection,bits=next(it)
            check(expected==selection,"ordered product")
            positions[len(selection)]|=bits
            for k in selection:
                live[k]|=bits
        future=defaultdict(int)
        for s,m in size.items():
            for n,band in positions.items():
                future[s+n]|=m&band
        size={n:s for n,s in future.items() if s}
    check(next(it,None) is None and sum(m.bit_count() for m in size.values())==full.bit_count()==prod(map(len,parts)),
          "incomplete addresses")
    return fixed,live,full,size


def run(folder,seven=True):
    u=Universe(HERE.parents[1])
    def table(file,*fields):
        return index(read(folder/file),"layer",*fields)
    entire=table("whole.tsv","plans")
    spectra=table("whole_hist.tsv","plans","retained")
    support=table("whole_coverage.tsv","matches")
    patterns=table("patterns.tsv.gz","panel","plan")
    complete=table("seven.tsv","plans") if seven else {}
    roots=table("seven_roots.tsv","id") if seven else {}
    positive=defaultdict(set)
    for r in read(folder/"whole_positive.tsv.gz"):
        pair=(r["node"],r["block"])
        s=positive[r["layer"],r["plans"]]
        check(pair not in s,"duplicate assignment")
        s.add(pair)
    for layer in LAYERS:
        whole,_=baseline(u,layer)
        frame=whole.frame
        paths=branches(frame)
        bands={k:[frozenset(s) for _,s in frame.targets[k].bands if s] for k in paths if k!=FOCUS}
        order={k:s for k,s in bands.items() if len(s)>1}
        constraints={}
        for panel in PANELS:
            file=u.study/("g40/scores/blocks.tsv.gz" if panel=="g40" else "g41/scores/"+panel+".blocks.tsv.gz")
            flags=requests(file,layer,frame,{})
            if panel=="g40":hard=flags["all"]
            constraints[panel]=flags["split"]
        union=set.union(*constraints.values())
        conflict=frame.solve(union).conflicts
        shared=frozenset().union(*conflict)&set.intersection(*constraints.values())
        for r in read44("plans.tsv.gz"):
            if r["layer"]==layer:
                k=layer,r["panel"],r["plan"]
                check(decode(patterns.pop(k)["pattern"])==shared&decode(r["dropped"]),"wrong common discard set")
        fixed,live,full,sizes=enumeration(frame,hard)
        pairs=frame.solve(union|hard).conflicts
        invalid=defaultdict(int)
        for a,b in pairs:
            for x,y in ((a,b),(b,a)):
                if x in union and y in hard:
                    invalid[x]|=full if y in fixed else live[y]
        overlap={0:full}
        locations=set()
        root_sets=set()
        for r in read(folder/"joint.tsv"):
            if r["layer"]!=layer:continue
            plan=r["plans"]
            demands=union-decode(r["dropped"])
            valid=full
            for key in invalid.keys()&demands:
                valid&=~invalid[key]
            future=defaultdict(int)
            for n,mask in overlap.items():
                future[n+1]|=mask&valid
                future[n]|=mask&~valid
            overlap={n:m for n,m in future.items() if m}
            histogram={n:(valid&mask).bit_count() for n,mask in sizes.items() if valid&mask}
            for n,c in histogram.items():match(spectra.pop((layer,plan,str(n))),compatible=c)
            widest=(valid&sizes[max(sizes)]).bit_count()
            row=entire.pop((layer,plan))
            match(row,total=full.bit_count(),compatible=valid.bit_count(),maximum=widest,
                  both_maximum=widest*int(r["maximum"]),min_retained=min(histogram,default=""),
                  max_retained=max(histogram,default=""),requests=len(hard),fixed=len(fixed))
            check(valid.bit_count()==1,"witness is not unique")
            selected=fixed|{x for x,m in live.items() if m&valid}
            result=frame.solve(demands|selected)
            check(not result.conflicts and len(selected)==min(histogram),"invalid projected choice")
            chosen={(n,b) for n,t in frame.targets.items() for b in result.lower[n]-t.low}
            check(positive.pop((layer,plan))==chosen,"different positive assignment")
            digest=sha256("".join(f"{n}\t{b}\n" for n,b in sorted(chosen)).encode()).hexdigest()
            match(row,example_requests=len(result.active),example_positive=len(chosen),example_sha256=digest)
            if seven:
                entry=complete.pop((layer,plan))
                coords=outermost(frame,paths,result)
                check(result.lower[FOCUS]==frame.targets[FOCUS].low,"missing original root")
                valid_roots=set()
                for g in powerset(result.upper[FOCUS]-result.lower[FOCUS]):
                    outside(frame,result,g)
                    valid_roots.add(whole.members(FOCUS,result.lower[FOCUS]|g)[0])
                root_sets.add(frozenset(valid_roots))
                locations.add(tuple(sorted(coords.items())))
                size=pattern_count(paths,coords,order)
                check(size==layout_count([coords]),"order restriction in seven-way choices")
                match(entry,roots=len(valid_roots),placements=size,**closed(whole,result))
                for key,field in (("extra_in","forced_in"),("extra_out","forced_out"),("extra_unique","unique")):
                    check(int(entry[key])==int(entry[field])-int(r[field]),("wrong increment",key))
        if seven:
            check(len(root_sets)==1,"different root options")
            domains=[dict(values) for values in locations]
            check(all(not layout_count([a,b]) for i,a in enumerate(domains) for b in domains[i+1:]),"shared layouts")
            n=sum(layout_count([s]) for s in domains)
            for key in root_sets.pop():
                entry=roots.pop((layer,key))
                match(entry,domains=len(locations),placements=n)
        for n,b in overlap.items():match(support.pop((layer,str(n))),count=b.bit_count())
        print(layer,{n:b.bit_count() for n,b in overlap.items()},len(locations),flush=True)
    check(not any((entire,spectra,support,patterns,positive,complete,roots)),"unverified results")


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--results",type=Path,default=HERE.parent/"results")
    cli.add_argument("--first",action="store_true",help="first addendum only")
    opts=cli.parse_args()
    run(opts.results,not opts.first)
