"""G40. Rebuild G28 interval chains on the unchanged, binary G10 scaffold.

The G37 layer selects *which* groups are studied. Its collapsed children never
define the inner or outer arms. A sampled unit and a G28 block are different
objects, and the latter is never used to identify a leaf.
"""
from collections import Counter, defaultdict
from dataclasses import dataclass

from . import ROOT
from .early_decisions import source
from .systematics import ensure, rows
from .systematics.compare import signature
from .systematics.tree import Index

STUDY = ROOT / "study"
HOME = STUDY / "g40"
G27 = STUDY / "g27/g23/inputs"
G28 = STUDY / "g28/results"
G37 = STUDY / "g37/results"
G39 = STUDY / "g39/counts"
FOCUS = "i10-n00065"
VERSION = "g20261227.40"
LAYERS = ("working", "strict")
SOURCES = {"z24-loci": ("nuclear", 9524), "onekp-loci": ("onekp",1178), "chen-loci": ("chen",95)}
EXPECTED = {"z24-loci":136143, "onekp-loci":21401, "chen-loci":2187}
QUESTIONS = ("O","I")


@dataclass(frozen=True, slots=True)
class Claim:
    node: str
    target: str
    status: str
    kept: bool
    low: frozenset         # only non-anchor units
    high: frozenset
    bands: tuple           # block IDs per interval, including empty intervals
    ways: int
    history: tuple         # G28 expressions observed as a historical group

    @property
    def optional(self):
        return self.high - self.low


def intervals(bands, sizes, unit_block):
    """Represent the exact G28 family. A gap, repeated block or partial block is an error."""
    base = end = bands[0][0]
    stages = []
    for low,high in bands:
        ensure(end==low and low <= high, "non-contiguous G28 interval chain")
        extra = high-low
        group = frozenset(unit_block[u] for u in extra)
        ensure(sum(sizes[b] for b in group)==len(extra), "split block inside a G28 step")
        stages.append(group)
        end = high
    return base,end,tuple(stages),1+sum((1<<len(step))-1 for step in stages)


class Design:
    panel_map=SOURCES
    version=VERSION

    def __init__(self, *, read=None):
        """Use checked local study inputs, or a TEL reader over the same immutable row tables."""
        if read is None:
            def read(key):
                if key in ("voucher2.incidence", "g29.trees.nodes"):
                    return rows(STUDY / (key.replace(".", "/")+".tsv.gz"))
                folder, table = key.rsplit(".",1)
                parent={"g28.results":G28, "g27.g23.inputs":G27, "g37.results":G37}[folder]
                return rows(source(parent, table+".tsv.gz"))
        incidence = {r["record"]: r for r in read("voucher2.incidence")}
        self.unit, self.records, self.block, self.samples = {},{}, {},{}
        self.blocks = defaultdict(set)
        self.anchor = {}
        self.tips = defaultdict(dict)
        for r in read("g28.results.units"):
            u = r["unit"]
            records = tuple(r["records"].split(","))
            ensure(u not in self.records and u=="tbu"+signature(records), "unit identity")
            self.records[u] = records
            values = self.samples[u] = {}
            for m in records:
                item = incidence[m]
                s, i = item["study"], int(item["tip"])
                ensure(m not in self.unit and i not in self.tips[s] and s not in values, "non-injective sample mapping")
                self.unit[m] = u
                self.tips[s][i] = m
                values[s] = m,i
            if r["anchor"]:
                ensure(values["kew4"][0]==r["anchor"] and not r["block"],"wrong anchor")
                self.anchor[u] = r["anchor"]
            else:
                ensure("kew4" not in values and r["block"],"anchor in an additional unit")
                self.block[u] = r["block"]
                self.blocks[r["block"]].add(u)
        ensure(len(self.records)==22005 and self.unit.keys()==incidence.keys() and len(incidence)==30770
               and len(self.block)==1530 and len(self.anchor)==20475,"G28 population")
        ensure(all(k=="b"+signature(v) for k,v in self.blocks.items()), "historical block identity")
        for tips in self.tips.values():
            ensure(set(tips)==set(range(1,len(tips)+1)), "missing native tip")
        self.registered = {s:{} for s,_ in SOURCES.values()}
        for r in read("g27.g23.inputs.matching"):
            if r["policy"]!="same_unit":
                continue
            s = r["peer"]
            left = self.tips["kew4"][int(r["left"])]
            right = int(r["right"])
            m = self.tips[s][right]
            ensure(self.unit[left]==self.unit[m] and incidence[m]["sample"]==r["peer_sample"]
                   and left not in self.registered[s], "G27 correspondence")
            self.registered[s][left]=right
        for s,ref in self.registered.items():
            ensure(ref=={v:self.samples[u][s][1] for u,v in self.anchor.items() if s in self.samples[u]}, "G27 incomplete mapping")
        def hierarchy():
            for r in read("g27.g23.inputs.scaffold"):
                if r["sample"]:
                    ensure(self.tips["kew4"][int(r["left"])]==r["id"],"scaffold tip record")
                yield {"id":r["node"], "parent":r["parent"], "sample":r["id"] if r["sample"] else "", "key":r["id"]}
        self.tree = tree = Index(hierarchy())
        ensure(set(tree.tips)==set(self.anchor.values()) and len(tree.pre)==40949
               and all(len(v)==2 for v in tree.children.values() if v),"G10 scaffold")
        self.kept = {layer:{r["source"]:r["id"] for r in read("g37.results."+layer)
                            if r["parent"] and not r["sample"]} for layer in LAYERS}
        sets = {}
        for r in read("g28.results.sets"):
            units = frozenset(filter(None,r["units"].split(",")))
            ensure(len(units)==int(r["n"]) and units<=self.block.keys() and r["key"]=="e"+signature(units)
                   and r["key"] not in sets,"G28 extra set")
            sets[r["key"]] = units
        self.claims = {layer:{} for layer in LAYERS}
        self.candidates = defaultdict(set)
        sizes = {b:len(v) for b,v in self.blocks.items()}
        for r in read("g28.results.claims"):
            layer,node = r["layer"],r["node"]
            key = r["target"]
            retained = node in self.kept[layer]
            ensure(node not in self.claims[layer] and key==tree.records[node]["key"] and tree.n(node)==int(r["anchors"])
                   and (not retained or self.kept[layer][node]==key), "target mismatch")
            if r["bands"]:
                ranges=[tuple(sets[k] for k in s.split("/")) for s in r["bands"].split(",")]
                low, high, steps, ways = intervals(ranges, sizes, self.block)
                core = self.core(node)
                for col,limit,added in (("low","min",low),("high","max",high)):
                    all_units=core|added
                    ensure(self.group(all_units)==r[col] and len(all_units)==int(r[limit+"_units"])
                           and sum(len(self.records[u]) for u in all_units)==int(r[limit+"_records"]),
                           "G28 boundary mismatch "+node)
            else:
                low = high = frozenset()
                steps, ways = (),0
            ensure(ways==int(r["ways"]) and r["status"]==("none" if not ways else "one" if ways==1 else "many"),"wrong solution count")
            c = Claim(node,key,r["status"],retained,low,high,steps,ways,tuple(filter(None,r["historical"].split(","))))
            self.claims[layer][node]=c
            if retained and c.status=="many":
                self.candidates[node].update(c.optional)
        self.candidates = {k:tuple(sorted(v)) for k,v in sorted(self.candidates.items())}
        ensure(all(set(self.kept[l])<=self.claims[l].keys() for l in LAYERS)
               and len(self.candidates)==5995 and sum(map(len,self.candidates.values()))==150352, "G37 selection")
        focus = {r["unit"] for r in read("g29.trees.nodes") if r["view"]=="g28_working" and r["unit"]}
        ensure(len(focus)==362 and all(self.core(FOCUS)|self.claims[l][FOCUS].low==focus for l in LAYERS),
               "changed G29 subset")

    def group(self, units):
        return "tbg"+signature(m for u in units for m in self.records[u])

    def core(self, node):
        return frozenset(self.unit[m] for m in self.tree.descendants(node))

    def available(self, node, panel):
        s = (SOURCES.get(panel) or self.panel_map[panel])[0]
        return {u:self.samples[u][s] for u in self.candidates[node] if s in self.samples[u]}

    def arms(self, node, panel):
        """D is the complement of the original parent in the registered reference pool."""
        tree = self.tree
        refs=self.registered[self.panel_map[panel][0]]
        left,right=tree.children[node]
        sibling,=(k for k in tree.children[tree.parent[node]] if k!=node)
        return tuple(tuple(refs[m] for m in tree.descendants(k) if m in refs) for k in (left,right,sibling))

    def summary(self):
        stats={}
        for layer,claims in self.claims.items():
            counts=Counter(("kept_" if c.kept else "removed_")+c.status for c in claims.values())
            counts["blocks"]=sum(len(b) for c in claims.values() if c.kept for b in c.bands)
            counts["units"]=sum(len(c.optional) for c in claims.values() if c.kept)
            counts["ordered_steps"]=sum(sum(map(bool,c.bands))>1 for c in claims.values() if c.kept)
            stats[layer]=dict(counts)
        pairs = {panel:sum(len(self.available(n,panel)) for n in self.candidates) for panel in SOURCES}
        ensure(pairs==EXPECTED, "unregistered panel candidate")
        return {"version":VERSION,"layers":stats,"targets":len(self.candidates),
                "unit_pairs":sum(map(len,self.candidates.values())),"panel_pairs":pairs}
