"""G5 additionally compares public archive aliases. No plant name or rank is read."""
from collections import Counter, defaultdict
import json
from . import DATA,GEN,check_file,ensure,rows,tsv,dump
from .materials import Materials, STUDIES, inputs, identities
from .genetic import match

DIR=DATA/"registry"
FIXED=DIR/"hierarchy.tsv.gz"
VERSION="g20261226.5"


class Catalog:
    """Accession records are comparable only within this dated, finite catalog."""
    def __init__(self, report, codes):
        self.entry={}
        self.alias={}
        for r in report:
            run,primary,secondary = (r[k] for k in ("run_accession","sample_accession","secondary_sample_accession"))
            ensure(secondary and run and primary and secondary not in self.entry,"ambiguous archive sample")
            self.entry[secondary]=r
            for kind, value in (("run",run),("biosample",primary),("sample",secondary)):
                k=kind+":"+value
                ensure(k not in self.alias,"ambiguous archive alias")
                self.alias[k]="sample:"+secondary
        named,usage={},Counter()
        for r in codes:
            key=identities("onekp",r)
            if not key:
                ensure(not r["accession"],"unexpected non-FourCC OneKP row")
                continue
            k,=key
            items=r["accession"].split(",")
            ensure(set(items)<=self.entry.keys() and k not in named and len(set(items))==len(items),
                   "missing or duplicated OneKP archive entry")
            named[k]=items
            usage.update(items)
        self.by_sample={}
        self.review=[]
        for code,items in sorted(named.items()):
            reasons=[]
            if len(items)!=1:
                reasons.append("multiple_samples")
            if any(usage[z]>1 for z in items):
                reasons.append("reused_sample")
            if not reasons:
                self.alias[code]="sample:"+items[0]
                self.by_sample[items[0]]=code[6:]
            self.review.append(dict(code=code[6:],samples=",".join(items),eligible=int(not reasons),
                                    reason=",".join(reasons)))

    def resolve(self, direct, accession):
        if direct:
            return {self.alias.get(k,k) for k in direct}
        # Only a published sample identifier, never a project ID.
        for prefix in ("sample:","biosample:"):
            if prefix+accession in self.alias:
                return {self.alias[prefix+accession]}
        return set()

    def mappings(self):
        for secondary,r in sorted(self.entry.items()):
            yield dict(**r,onekp=self.by_sample.get(secondary,""))


def catalog():
    manifest=json.loads((DIR/"source.json").read_text())
    ensure(check_file(DIR/"ena.tsv")==manifest["sha256"],"registry checksum")
    x=Catalog(rows(DIR/"ena.tsv"),rows(GEN/"onekp_samples.tsv.gz"))
    ensure(len(x.entry)==manifest["rows"],"registry count")
    return x


def registered_inputs(replacement=None):
    trees,literal,register=inputs(replacement)
    mapping=catalog()
    keys={}
    for s in STUDIES:
        path=DATA/"kew4" if s=="kew4" else GEN
        keys[s]={r["sample"]:mapping.resolve(literal[s][r["sample"]],r.get("accession",""))
                 for r in rows(path/(s+"_samples.tsv.gz"))}
    return trees,keys,register,literal,mapping


class Registered(Materials):
    def __init__(self,trees,keys,register,literal,mapping):
        super().__init__(trees,keys,register,VERSION)
        self.keys,self.literal,self.catalog=keys,literal,mapping
        self.deltas=[]
        self.raw_exact={}
        self.summary["links_by_origin"]={}
        for s in STUDIES[1:]:
            old=match(literal["kew4"],literal[s])
            new=self.links[s]
            count=Counter()
            self.raw_exact[s]={x:y for x,y in new.items()
                               if literal["kew4"][x] and literal["kew4"][x]==literal[s][y]}
            for x,y in sorted(set(old.items())|set(new.items())):
                src,dst=literal["kew4"][x],literal[s][y]
                common=keys["kew4"][x]&keys[s][y]
                if old.get(x)==y and new.get(x)==y:
                    count["common"]+=1
                    continue
                reason="archive_link" if new.get(x)==y else "ambiguous_after_lookup"
                ensure(common,"archive substitution lost an alias")
                count[reason]+=1
                self.deltas.append(dict(study=s,sample=x,peer=y,status=reason,
                    normalized=",".join(sorted(common)),kew_literal=",".join(sorted(src)),
                    peer_literal=",".join(sorted(dst))))
            self.summary["links_by_origin"][s]=dict(count)
        for r in self.pairs:
            x,y,s=r["sample"],r["peer"],r["study"]
            common=literal["kew4"][x]&literal[s][y]
            r.update(basis="direct" if common else "archive",same_literal_set=int(x in self.raw_exact[s]),
                     shared_literal=",".join(sorted(common)))
        self.summary["distinct_kew"]=len(set().union(*(m.keys() for m in self.links.values())))
        self.summary["onekp_codes"]=dict(eligible=len(mapping.by_sample),
            ineligible=sum(not x["eligible"] for x in mapping.review))
        self.summary["registry_entries"]=len(mapping.entry)

    def verify(self):
        ensure(list(rows(FIXED))==list(self.table()),"registry hierarchy differs from frozen table")
        return True

    def secondary_ids(self):
        for study in STUDIES:
            for k,values in self.keys[study].items():
                for name in sorted(values):
                    if name.startswith("sample:"):
                        yield dict(secondary=name[7:],study=study,sample=k)


def changes(c):
    old,new=c.core,c.ena
    for k in old.tree.pre:
        if k not in new.keep:
            status="contracted"
        elif old.tree.parent[k]!=new.tree.parent[k]:
            status="new_parent"
        else:
            continue
        yield dict(node=k,id=old.identifiers[k],status=status,before=old.tree.parent[k],
                   after=new.tree.parent[k] if k in new.keep else "",tips=old.tree.n(k))


def products(c):
    group=c.ena
    yield "registry-joins.tsv",tsv(group.deltas)
    yield "onekp-codes.tsv",tsv(group.catalog.review)
    yield "registry-samples.tsv",tsv(group.secondary_ids())
    yield "aliases.tsv",tsv(group.catalog.mappings())
    yield "changes.tsv",tsv(changes(c))
    yield "new-crossings.tsv",tsv(r for r in group.crossings if r["node"] in c.core.keep)
    old={r["node"]:r for r in c.core.decisions}
    yield "support-shifts.tsv",tsv(dict(node=r["node"],id=r["id"],before=old[r["node"]]["decision"],
              after=r["decision"],retained=r["retained"],tips=r["sample_count"])
        for r in group.decisions if r["decision"]!=old[r["node"]]["decision"])
