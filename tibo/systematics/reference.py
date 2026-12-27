"""Bibliographic classifications as annotations, never as scaffolds of the empirical trees."""
from collections import defaultdict, Counter
from . import DATA, REF, ensure, rows
from .tree import read_figure


def keyed(path, name):
    data = list(rows(path))
    by = {v[name]:v for v in data}
    ensure(len(by)==len(data) and "" not in by, f"duplicate or blank {name} in {path}")
    return by


class Reference:
    def __init__(self):
        self.old = keyed(DATA/"apgiv.tsv","family")
        self.v = keyed(REF/"apgv.tsv","name")
        self.families = {k:v["order"] for k,v in self.v.items() if v["rank"]=="family"}
        self.orders = {k for k,v in self.v.items() if v["rank"]=="order"}
        self.clades = keyed(REF/"clades.tsv","name")
        self.unplaced = keyed(REF/"unplaced.tsv","genus")
        self.rules = keyed(REF/"family_rules.tsv","old")
        self.exceptions = keyed(DATA/"genus_exceptions.tsv","wcvp_id")
        self.by_genus = {v["genus"]:v for v in self.exceptions.values()}
        self.labels = defaultdict(list)
        self.zh = list(rows(DATA/"zh_names.tsv"))
        for lab in self.zh:
            ensure(lab["latin"] in self.v and lab["zh"] and lab["locator"],"invalid local name")
            self.labels[lab["latin"]].append(lab["zh"])
        self.fig = read_figure((REF/"apgv.nwk").read_text())
        self.scope = {}
        self.clade_path = {}
        self.verify()

    def verify(self):
        ensure(len(self.v)==473 and len(self.old)==416 and len(self.orders)==66,"reference coverage")
        for rank,n in [("family",407),("order",66)]:
            ensure(sorted(int(v["number"]) for v in self.v.values() if v["rank"]==rank)==list(range(1,n+1)),
                   f"bad APG V {rank} enumeration")
        ensure(set(self.families.values())==self.orders|{""},"undefined order")
        free = {k for k,v in self.families.items() if not v}
        ensure(free=={"Huaceae","Columelliaceae"},"unplaced families cannot inherit the previous order")
        ensure(set(self.fig.tips)==self.orders|free and self.fig.tips==(REF/"fig1-tips.txt").read_text().split(),
               "APG V figure differs from classification")
        ensure({r["target"] for r in self.rules.values()}<=self.families.keys(),"rule target")
        ensure(len(self.by_genus)==len(self.exceptions) and
               {r["target_family"] for r in self.exceptions.values()} <= self.families.keys()|{""},
               "unknown genus exception")
        old_numbers = {v["family_no"]:k for k,v in self.old.items()}
        ensure(set(map(int,old_numbers))==set(range(1,417)), "APG IV sequence")
        for name in self.families:
            row = self.v[name]
            if n := row["apgiv_number"]:
                old = old_numbers[n]
                ensure(old==name or self.rules.get(old,{}).get("target")==name, "wrong APG IV backlink")
            else:
                ensure(name in ("Strombosiaceae","Erythropalaceae","Tiganophytaceae"),"untracked addition")
        for name,clade in self.clades.items():
            a,b = int(clade["first"])-1, int(clade["last"])
            members = self.fig.tips[a:b]
            node = self.fig.mrca(members)
            ensure(self.fig.descendants(node)==members,f"{name} does not match a clade in Fig. 1")
            self.scope[name]=set(members)
        for tip in self.fig.tips:
            path = [k for k,v in self.scope.items() if tip in v]
            path.sort(key=lambda n:-len(self.scope[n]))
            ensure(path and all(self.scope[i]>self.scope[j] for i,j in zip(path,path[1:])), "non-nested clades")
            self.clade_path[tip]=path
        ensure("Magnoliids" not in self.clade_path["Chloranthales"],"Chloranthales is sister to magnoliids")
        ensure(not any({"Superrosids","Superasterids"} & set(self.clade_path[k])
                       for k in ("Santalales","Caryophyllales")),"unresolved superclade")
        ensure(len(self.unplaced)==4 and set(self.unplaced).isdisjoint(self.v),"unplaced genus")

    def route(self, name):
        if name in self.clades:
            return [item for item in self.clade_path[next(iter(self.scope[name]))]
                    if self.scope[item]>=self.scope[name]]
        if name in self.unplaced:
            return ["Angiosperms",name]
        if name in self.families:
            order = self.families[name]
            return self.clade_path[order or name]+([order] if order else [])+[name]
        if name in self.orders:
            return self.clade_path[name]+[name]
        raise ValueError("not a classification usage: "+name)

    def projection(self, family, genus="", wid=None):
        """A navigation hypothesis. Does not assert identical contents or identify a specimen."""
        exception = self.exceptions.get(wid) if wid is not None else self.by_genus.get(genus)
        if exception is not None:
            if wid is not None:
                ensure(genus==exception["genus"] and family==exception["source_family"],"stale exception")
            if family in (exception["source_family"],exception["target_family"]):
                g = exception["target_family"]
                return (g, "genus_review" if g else "unplaced_genus", exception["locator"])
        if genus in self.unplaced and wid is None:
            return "", "unplaced_genus", self.unplaced[genus]["locator"]
        if family in self.rules:
            r = self.rules[family]
            return r["target"], r["relation"], r["locator"]
        if family in self.families:
            r = self.v[family]
            return family, "label_only", "APG V p. "+r["b_page"]+" #"+r["number"]
        return "", "unmapped", ""

    def table(self):
        for name,row in self.v.items():
            yield dict(**row,zh=" | ".join(self.labels.get(name,[])),
                       placement="unplaced_order" if name in self.families and not row["order"] else "listed",
                       route=" > ".join(self.route(name)))

    def changes(self):
        """Include secondary split edges. Never compute merges just by subtracting counts."""
        for name,r in self.old.items():
            target,rel,where = self.projection(name)
            ensure(target,"APG IV family without target")
            if name==target:
                rel = ("unplaced_order" if not self.families[target] else
                       "moved_order" if self.families[target]!=r["order"] else "same_label")
            yield self._diff(name,target,rel,where)
        for target in ["Erythropalaceae","Strombosiaceae"]:
            yield self._diff("Olacaceae",target,"split_from","APG V p. 854 §11, 872")
        yield self._diff("","Tiganophytaceae","added","APG V p. 855 §17, 872")

    def _diff(self,name,target,rel,where):
        r = self.old.get(name,{})
        return dict(old_name=name,old_no=r.get("family_no",""),old_order=r.get("order",""),
                    new_name=target,new_no=self.v[target]["number"],new_order=self.families[target],
                    relation=rel,mark=self.v[target]["a_mark"],locator=where)
