"""Brute-force all leaf exclusions for small plane trees, including soft polytomies."""
from itertools import product
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from tibo.systematics import ensure
from tibo.systematics.tree import Index
from tibo.systematics.label_sensitivity import optimize,POLICIES


def shapes(n):
    if n==1:
        yield None
    def forest(remaining,prev):
        if not remaining:
            yield prev
        for m in range(1,min(remaining,n-1)+1):
            for group in shapes(m):
                yield from forest(remaining-m,(*prev,group))
    yield from forest(n,())


def topology(shape):
    data=[]
    def visit(root,parent):
        node="s"+str(len(data))
        data.append(dict(id=node,parent=parent,sample="" if root else node))
        for c in root or ():
            visit(c,node)
    visit(shape,"")
    return Index(data)


def brute(tree):
    groups=[sum(1<<tree.position[s] for s in tree.descendants(k)) for k in tree.pre if tree.children[k]]
    states={}
    for colour in product("ABab.",repeat=len(tree.tips)):
        masks={c:sum(1<<i for i,x in enumerate(colour) if c==x) for c in "ABab"}
        a,b,x,y=[masks[c] for c in "ABab"]
        if a.bit_count()<2 or not b:
            continue
        if any(m&a and m&b and a&~m for m in groups):
            continue
        for p in POLICIES:
            if (x and p=="other_only") or (y and p=="target_only"):
                continue
            states.setdefault((a|x,b|y,p),set()).add(x|y)
    return states


def check(max_n=6):
    trees=0
    tests=0
    for n in range(3,max_n+1):
        for shape in shapes(n):
            tree=topology(shape)
            trees+=1
            truths=brute(tree)
            for colours in product("AB.",repeat=n):
                target=sum(1<<i for i,c in enumerate(colours) if c=="A")
                other=sum(1<<i for i,c in enumerate(colours) if c=="B")
                if target.bit_count()<2 or not other:
                    continue
                for p in POLICIES:
                    masks=truths.get((target,other,p))
                    expected=None
                    if masks:
                        cost=min(m.bit_count() for m in masks)
                        opt={m for m in masks if m.bit_count()==cost}
                        must=target|other
                        may=0
                        for m in opt:
                            must&=m
                            may|=m
                        expected=(cost,len(opt),must,may,min(opt))
                    result=optimize(tree,target,other,p)
                    ensure(result==expected,(shape,colours,p,result,expected))
                    tests+=1
    return dict(trees=trees,cases=tests)


if __name__=="__main__":
    print(check())
