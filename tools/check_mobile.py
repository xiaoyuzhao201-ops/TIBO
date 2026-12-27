"""Enumerate one-leaf changes and all their old clades as a disruption oracle."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from check_poly_regraft import references,index,candidates,require
from mobile_groups import Windows
from topology_search import Topology,adjacency


def clades(tree):
    groups={}
    def visit(t):
        if isinstance(t,int):
            return frozenset([t])
        group=frozenset().union(*(visit(x) for x in t))
        groups[t]=group
        return group
    visit(tree)
    return groups


def encode(tree):
    if isinstance(tree,int):
        return "x"+str(tree)
    return "("+",".join(encode(c) for c in tree)+")"


def check(upper=8):
    count=0
    cases=0
    moves=0
    for n in range(3,upper+1):
        for tree in references(1,n):
            count+=1
            nodes,rows=index(tree)
            t=Topology(adjacency("("+encode(tree)+",x"+str(n+1)+");"),n+1)
            w=Windows(t)
            groups=clades(tree)
            old=[]
            for node,ids in groups.items():
                a,b=w.region(ids)
                require(nodes[a]==node and b-a==2*len(ids)-2,"wrong old window")
                old.append((ids,a,b))
            for x in range(1,n+1):
                pos,by_edge=candidates(nodes,rows,x)
                require(len(by_edge)==2*n-3 and pos in by_edge,"wrong number of destinations")
                for i,candidate in by_edge.items():
                    moves+=1
                    after=set(clades(candidate).values())
                    for members,a,b in old:
                        cases+=1
                        require((members not in after)==w.disrupted(a,b,x,i),(tree,x,i,members,after))
    return dict(trees=count,moves=moves,clade_tests=cases)


if __name__=="__main__":
    print(check())
