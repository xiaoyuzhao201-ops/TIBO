"""Decorate the observed, source-specific projection of an anchor tree.

Only terminal labels and numeric position groups enter the construction.
All resulting groups are conditional on this panel's full-data placements.
"""
from collections import defaultdict,Counter
from . import DATA,GEN,ensure,rows
from .tree import Index
from .panels import PANELS
from .compare import signature
from .insertion import unpack
from .extensions import bits,peer_test


def profile(path,panel):
    peer=PANELS[panel][1]
    edges=list(rows(path/(peer+"-tree.tsv")))
    roster=list(rows(path/(peer+"-registry.tsv")))
    positions={int(r["query"]):r for r in rows(path/(panel+".tsv"))}
    anchors={}
    places=defaultdict(list)
    leaves={}
    for r in roster:
        if r["anchor"]:
            ensure(r["anchor"] not in anchors,"repeated shared material")
            anchors[r["anchor"]]=r
        else:
            i=int(r["query"])
            rec=positions[i]
            ensure(all(r[k]==rec[k] for k in ("record","unit","sample")),"wrong query binding")
            values=unpack(rec["optima"])
            ensure(len(values)==1,"multiple optimal projected edges")
            edge,=values
            ensure(1<=edge<=len(edges) and i not in leaves,"unstable ordering")
            leaves[i]=r
            places[edge].append(i)
    ensure(set(positions)==leaves.keys() and set(anchors)=={r["sample"] for r in edges if r["sample"]},
           "incomplete edge register")
    return edges,anchors,positions,{e:sorted(v) for e,v in sorted(places.items())}


def fixed_position(record):
    return all(record["optima"]==record[k] for k in ("even","odd","normalized","union","intersection"))


def codes(mask):
    """Drop the two ports, not the first two *samples*."""
    return bits(mask>>2)


def decorate(panel,profile,refinements):
    """All masks must be non-trivial and laminar within their own original edge."""
    edges,anchors,positions,places=profile
    top={0:""}
    result=[]
    for i,r in enumerate(edges,1):
        parent=int(r["parent"])
        ensure(int(r["edge"])==i and parent in top,"invalid projected edge order")
        ordered=places.get(i,())
        key=f"{panel}-b{i:05d}"
        outer=top[parent]
        if ordered:
            prefix=f"{panel}-e{i:05d}-"
            root=(1<<(len(ordered)+2))-2
            branch=sorted(refinements.get(i,set())|{root},key=lambda m:(-m.bit_count(),m))
            above={z:outer for z in bits(root)}
            for mask in branch:
                ensure(mask&root==mask and mask.bit_count()>=2,"noncanonical port split")
                parents={above[z] for z in bits(mask)}
                ensure(len(parents)==1,"incompatible resolutions")
                parent,=parents
                u=prefix+format(mask,"x")
                result.append(dict(id=u,parent=parent,sample="",edge=i,mask=mask))
                for z in bits(mask):
                    above[z]=u
            for j,q in enumerate(ordered,2):
                result.append(dict(id=f"{panel}-q{q:05d}",parent=above[j],sample=positions[q]["sample"],
                                   edge=i,mask=1<<j))
            outer=above[1]
        top[i]=key
        s=anchors[r["sample"]]["sample"] if r["sample"] else ""
        result.append(dict(id=key,parent=outer,sample=s,edge=i,mask=0))
    tree=Index(result)
    shared={r["sample"] for r in anchors.values()}
    ensure(set(tree.leaf)==shared|{r["sample"] for r in positions.values()} and
           len(tree.tips)==len(shared)+len(positions),"decoration changed its terminal set")
    # Verify removal of all new leaves restores precisely the original anchor groups.
    expected={}
    children=defaultdict(list)
    for i,r in reversed(list(enumerate(edges,1))):
        if s:=r["sample"]:
            expected[i]=frozenset({anchors[s]["sample"]})
        else:
            expected[i]=frozenset().union(*(expected[j] for j in children[i]))
        children[int(r["parent"])].append(i)
    local={}
    displayed=set()
    for k in reversed(tree.pre):
        s=tree.records[k]["sample"]
        group=frozenset({s}&shared) if s else frozenset().union(*(local.pop(child) for child in tree.children[k]))
        local[k]=group
        if group:
            displayed.add(group)
    ensure(len(expected)==len(edges)==len(displayed) and displayed==set(expected.values()),"anchor restriction differs")
    return tree


def common(panel,base,records):
    """Compare the exact local clade to the published tree, without transferring metrics."""
    ref=PANELS[panel][1]
    original=Index(rows(GEN/(ref+".tsv.gz")))
    edges,anchors,positions,places=base
    material={v["sample"]:v["unit"] for v in [*anchors.values(),*positions.values()]}
    mapping={v:k for k,v in material.items()}
    ensure(set(material)==original.leaf.keys() and len(mapping)==len(material),"inconsistent source tree")
    forced=defaultdict(set)
    for r in records:
        if int(r["forced"]):
            forced[int(r["edge"])].add(int(r["mask"]))
    result=decorate(panel,base,forced)
    for r in records:
        i,m=int(r["edge"]),int(r["mask"])
        local=places[i]
        query=[local[j] for j in codes(m)]
        units={positions[q]["unit"] for q in query}
        pure=not m&2
        if not pure:
            units.update(material[x] for x in result.descendants(f"{panel}-b{i:05d}"))
        candidate=f"{panel}-e{i:05d}-"+format(m,"x")
        if int(r["forced"]):
            ensure(units=={material[x] for x in result.descendants(candidate)},"wrong decorated clade")
        status,n,node,opposing=peer_test(original,units,mapping)
        ensure(n==len(units),"interrupted membership")
        yield dict(**r,node=candidate if int(r["forced"]) else "",kind="pure" if pure else "with_lower_port",
                   query=",".join(map(str,query)),local_units=",".join(positions[q]["unit"] for q in query),
                   members=n,group="tpu"+signature(units),published=status,source_node=node,opposing=opposing,
                   local_placements_stable=int(all(fixed_position(positions[q]) for q in query)),
                   edge_placements_stable=int(all(fixed_position(positions[q]) for q in local)))
