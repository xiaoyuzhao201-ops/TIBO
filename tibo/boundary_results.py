"""G40. Conditional membership bounds, two different tree products and independent checks."""
import argparse
import gzip
import io
from collections import Counter,defaultdict
from hashlib import sha256
from pathlib import Path

from .benchmark import deliver
from .boundary_input import FOCUS,G37,HOME,LAYERS,VERSION,Design
from .boundary_logic import POLICIES,Framework,requirements
from .boundary_scores import SCORES
from .early_decisions import source
from .registry import hierarchy
from .systematics import dump,ensure,rows
from .systematics.compare import signature
from .systematics.tree import Index

RESULTS=HOME/"results"
CHECK=HOME/"constraints/results"
FIELDS={
    "summary":"layer policy requests conflicts feasible unique newly_unique forced_in forced_out open tree_vertices witness_vertices root",
    "conflicts":"layer policy node block action other_node other_block other_action",
    "paths":"layer policy node block action other_node other_block other_action kind first_path second_path",
    "deferred":"layer policy node block action",
    "members":"layer policy node low high min_units max_units min_records max_records locked",
    "variables":"layer policy node block possible_in possible_out",
    "trees":"layer policy id parent sample source target",
    "witness":"layer policy id parent sample source target",
    "cross":"policy kind working_node working_state working_id strict_node strict_state strict_id working_only both strict_only",
    "marginals":"layer policy node target ways_before ways_after fixed_extra_in fixed_extra_out optional_units",
    "targets":"layer node target status kept",
    "new":"layer policy node target id units records original_ways shown",
    "movements":"layer policy id before_parent after_parent"
}
PLAIN={"summary","conflicts","paths","deferred"}


class Output:
    """Create matching text ledgers without relying on gzip version or headers."""
    def __init__(self):
        self.data={}
        self.arity={}
        self.sizes=Counter()
        for name,header in FIELDS.items():
            self.data[name]=io.StringIO()
            self.arity[name]=len(header.split())
            self.data[name].write("\t".join(header.split())+"\n")
        self.files={}

    def append(self,name,*fields):
        ensure(len(fields)==self.arity[name],"wrong table width: "+name)
        self.data[name].write("\t".join(map(str,fields))+"\n")
        self.sizes[name]+=1

    def finish(self):
        return self.files|{name+(".tsv" if name in PLAIN else ".tsv.gz"):table.getvalue() for name,table in self.data.items()}


def sibling_check(d,layer,groups):
    """Check actual sets against the G10 projection and all previously fixed memberships."""
    for node,(key,members) in groups.items():
        c=d.claims[layer][node]
        anchored={d.anchor[u] for u in members if u in d.anchor}
        ensure(anchored==set(d.tree.descendants(node)) and "tbc"+signature(anchored)==c.target,
               "incorrect projected group "+node)
        if c.ways==1:
            ensure(d.core(node)|c.low==members,"previous unique group changed")
        ensure(key==d.group(members),"wrong all-sample identity")


def whole_tree(d,layer,groups):
    root="tbg"+signature(d.unit)
    by_name={key:node for node,(key,_) in groups.items()}
    ensure(len(by_name)==len(groups),"group name collision")
    raw=list(hierarchy(root,d.records,{key:units for key,units in groups.values()}))
    tree=Index(raw)
    ensure(tree.root==root and set(tree.tips)==d.records.keys() and len(tree.pre)==22006+len(groups),
           "not all 22,005 units present")
    cover={}
    for r in raw:
        key=r["id"]
        node=by_name.get(key,"")
        target=d.claims[layer][node].target if node else ""
        if node:
            ensure(groups[node][1]==frozenset(tree.descendants(key)),"inexact parent assignment")
        cover[key]=(r["parent"],r["sample"],node,target)
    return tree,cover


def frozen(layer):
    return {r["id"]:tuple(r[x] for x in ("parent","sample","source","target"))
            for r in rows(source(G37,"whole_"+layer+".tsv.gz"))}


def projection(frame,result):
    """For one target, the union of admissible closures is feasible along its ancestor path."""
    ensure(result.feasible,"no projection for a contradiction")
    d=frame.d
    answer={}
    for node in sorted(frame.nodes):
        c=frame.nodes[node]
        lo,hi,n=frame.bounds(node,result)
        core=d.core(node)
        low=core|lo
        high=core|hi
        a=d.group(low)
        b=a if low==high else d.group(high)
        ensure((a==b)==(n==1) and (c.ways!=1 or c.ways==n),"marginal identity")
        answer[node]=(a,low,b,high,n)
    return answer


def crosscheck(d,policy,sides,out):
    """Count missing, unresolved and crossing hypotheses separately across the two layers."""
    if any(k not in sides for k in LAYERS):
        return {"jointly_testable":False}
    a,b=(sides[k] for k in LAYERS)
    stats=Counter()
    def state(layer,node,table):
        if node in table:
            return "one"
        c=d.claims[layer].get(node)
        if not c or not c.kept:
            return "absent"
        return "many" if c.ways else "none"
    for node in sorted(a.keys()|b.keys()):
        x=a[node][0] if node in a else ""
        y=b[node][0] if node in b else ""
        if x==y:
            stats["same"]+=1
        else:
            kind="different_members" if x and y else "one_layer"
            out.append("cross",policy,kind,node,state("working",node,a),x,node,state("strict",node,b),y,"","","")
            stats[kind if x and y else ("working_only" if x else "strict_only")]+=1
    # On a common set of leaves a crossing needs all three nonempty sets.
    # Enumerate overlapping candidates by a reverse owner index; disjoint
    # pairs cannot be crossings and are not materialized.
    owners=defaultdict(list)
    for node,(_,units) in b.items():
        for u in units:
            owners[u].append(node)
    for node,(x,units) in sorted(a.items()):
        for k in sorted({v for u in units for v in owners[u]}):
            y,tips=b[k]
            if not (units<=tips or tips<=units):
                out.append("cross",policy,"crossing",node,"one",x,k,"one",y,min(units-tips),min(units&tips),min(tips-units))
                stats["crossing"]+=1
    return {"jointly_testable":True,**dict(stats)}


def emit_layer(frame,policy,res,out,original,save_newick=False):
    d=frame.d
    tag=frame.layer,policy
    if not res.feasible:
        pairs=sorted(frame.conflicts(res))
        for line in pairs:
            out.append("conflicts",*tag,*line[:6])
            out.append("paths",*tag,*line)
        out.append("summary",*tag,len(res.requirements),len(pairs),0,*([""]*8))
        return None
    for req in sorted(map(frame.literals,res.deferred)):
        out.append("deferred",*tag,*req)
    for node,b in frame.order:
        i=frame.id[node,b]
        out.append("variables",*tag,node,b,int(i not in res.no),int(i not in res.yes))
    small={}
    unique={}
    for node,(a,low,b,high,n) in projection(frame,res).items():
        c=frame.nodes[node]
        s1=sum(len(d.records[u]) for u in low)
        s2=sum(len(d.records[u]) for u in high)
        out.append("members",*tag,node,a,b,len(low),len(high),s1,s2,int(c.ways==1))
        small[node]=(a,low)
        if c.ways>1:
            base=d.tree.n(node)
            out.append("marginals",*tag,node,c.target,c.ways,n,len(low)-base-len(c.low),base+len(c.high)-len(high),len(high)-len(low))
        if n==1:
            unique[node]=(a,low)
            if c.ways>1:
                out.append("new",*tag,node,c.target,a,len(low),s1,c.ways,int(a in c.history))
    sibling_check(d,frame.layer,small)
    tree,branches=whole_tree(d,frame.layer,unique)
    sample_tree,sample=whole_tree(d,frame.layer,small)
    if policy=="baseline":
        ensure(original==branches,"G37 identity or parent mismatch")
    for key,old in sorted(original.items()):
        ensure(key in branches and old[1:]==branches[key][1:],"changed G37 content")
        now=branches[key][0]
        if now!=old[0]:
            out.append("movements",*tag,key,old[0],now)
        while now and now not in original:
            now=branches[now][0]
        ensure(now==old[0],"original parent not recovered after contraction")
    for name,table in (("trees",branches),("witness",sample)):
        for k,v in sorted(table.items()):
            out.append(name,*tag,k,*v)
    if save_newick:
        out.files[frame.layer+"_"+policy+".nwk"]=tree.newick()
    ensure(tree.root==sample_tree.root,"different root")
    out.append("summary",*tag,len(res.requirements),0,1,len(unique),len(unique)-frame.base,len(res.yes),
               len(res.no),len(frame.id)-len(res.yes)-len(res.no),len(branches),len(sample),tree.root)
    return unique


def exchange(tables,reference=CHECK):
    """Compare both programs' entire logical tables and all parent edges."""
    items={r["file"]:r for r in rows(reference/"manifest.tsv")}
    result={}
    for key in ("summary","conflicts","variables","members","trees","witness","cross"):
        name=key+(".tsv" if key in PLAIN else ".tsv.gz")
        ref=items[key+(".tsv" if key=="summary" else ".tsv.gz")]
        data=tables[name].encode("ascii")
        digest=sha256(data).hexdigest()
        ensure(digest==ref["sha256"] and data.count(b"\n")-1==int(ref["rows"]),
               "independent output differs: "+name+" "+digest)
        result[name]={"rows":int(ref["rows"]),"sha256":digest}
    return result


def assemble(d,blocks,policies=POLICIES,keep_trees=True):
    out=Output()
    status=defaultdict(dict)
    meta={}
    for layer in LAYERS:
        frame=Framework(d,layer)
        original=frozen(layer)
        meta[layer]=frame.totals
        for node,c in sorted(d.claims[layer].items()):
            out.append("targets",layer,node,c.target,c.status,int(c.kept))
        for policy,res in frame.analyses(blocks[layer],policies):
            groups=emit_layer(frame,policy,res,out,original,keep_trees and policy in ("split","split_deferred","split_exclude"))
            if groups is not None:
                status[policy][layer]=groups
            print(layer,policy,len(res.conflicts),len(groups) if groups is not None else "infeasible",flush=True)
        del frame
    cross={p:crosscheck(d,p,status[p],out) for p in policies}
    return out.finish(),{"version":VERSION,"graph":meta,"cross":cross,"rows":dict(out.sizes)}


def run(out=None):
    d=Design()
    tables,meta=assemble(d,requirements(source(SCORES,"blocks.tsv.gz")))
    meta["independent"]=exchange(tables)
    tables["summary.json"]=dump(meta)
    return deliver(out or RESULTS,tables,out is None)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out",type=Path,help="export to a new directory, default verifies")
    print(run(parser.parse_args().out))
