"""Check and evaluate a TEL binary supertree resource without grafting by name."""
from collections import defaultdict
from itertools import product
from pathlib import Path, PurePosixPath

from .joint import frontiers, classes
from .fieldwork import COLUMNS, SCOPES
from .systematics import check_file, rows
from .systematics.common import Profile
from .systematics.tree import Index
from .validate import require


def declaration(model, idx):
    src = idx[model["extent"]]
    specs = [idx[x] for x in model["matrices"]]
    trees = {r["genealogy"] for r in specs}
    require(len(trees)==len(specs) and trees <= set(src["inputs"]) and
            all(r["format"]=="habitat-tsv-1" for r in specs),
            "joint matrix must be on a different original source each time")
    filename = model["file"]
    p = PurePosixPath(filename)
    require(p.parts and not p.is_absolute() and ".." not in p.parts and ":" not in filename and
            chr(92) not in filename and chr(0) not in filename, "invalid joint constraint path")


def subset(root, spec, field, digest):
    root = Path(root).resolve()
    path = (root / spec[field]).resolve()
    require(path.is_relative_to(root) and path.is_file() and check_file(path)==spec[digest],
            "unknown or changed joint resource")
    return rows(path)


def _source_tree(trace, original, occurrence, study):
    """Check that every input branch is literally retained from the cited study."""
    t = Index(trace)
    by_tip = {}
    for r in trace:
        k,m = r["id"],r["record"]
        require(k in original.records and bool(m)==bool(r["sample"]), "invented source branch")
        if m:
            require(m in occurrence and occurrence[m]["genealogy"]==study and
                    original.records[k]["sample"]==occurrence[m]["sample"], "incorrect study tip")
            by_tip[r["sample"]] = occurrence[m]["sample"]
        else:
            require(original.children[k], "internal ID is a source leaf")
    available = {r["sample"] for r in occurrence.values() if r["genealogy"]==study}
    require(len(t.tips)==len(available) and set(by_tip.values())==available, "wrong source occurrence coverage")
    for k in t.pre:
        if t.children[k]:
            tips = {by_tip[x] for x in t.descendants(k)}
            require(original.mrca(tips)==k and set(original.descendants(k)) & available == tips,
                    "profile introduced an unsupported split")
    return t


class Joint:
    """A local profile and coding table. Configuration paths and scopes are part of its identity."""
    def __init__(self, model, doc, cache, matrices, base):
        env = next(r for r in doc["extents"] if r["id"]==model["extent"])
        world, atoms = cache[env["consensus"]]
        anchor = model["anchor"]
        require(anchor in world.records and world.children[anchor], "invalid joint analysis anchor")
        self.anchor = anchor
        group = set(world.descendants(anchor))
        roster = {r["record"]:r for r in subset(base,env,"registryFile","registryDigest") if r["unit"] in group}
        self.roster = roster
        self.profiles, self.by_mode = {}, {}
        blocks = defaultdict(lambda:defaultdict(list))
        for r in subset(base,model,"file","digest"):
            require(set(r)=={"mode","genealogy","id","parent","sample","record"}, "profile header mismatch")
            blocks[r["mode"]][r["genealogy"]].append(r)
        require(set(blocks)=={x["key"] for x in env["settings"]}, "incomplete profile settings")
        assignments = defaultdict(set)
        for mode, sources in blocks.items():
            require(set(sources)==set(env["inputs"]), "incomplete profile sources")
            trees = {s:_source_tree(seq,cache[s][0],roster,s) for s,seq in sources.items()}
            by = {r["record"]:r["sample"] for seq in sources.values() for r in seq if r["record"]}
            require(by.keys()==roster.keys(), "unmatched profile tip")
            mapping = defaultdict(set)
            for m,u in by.items():
                mapping[roster[m]["unit"]].add(u)
                assignments[m].add((mode,u))
            require(all(len(v)==1 for v in mapping.values()), "stable unit split across comparison leaves")
            for key,units in mapping.items():
                # If the published unit register explicitly supplies the
                # complete treatment mapping, require the same assignments.
                field = mode.rsplit("_",1)[-1]
                if field in ("exact","overlap") and field in atoms[key]:
                    require(units=={atoms[key][field]}, "conditional unit assignment mismatch")
            p = Profile(trees)
            witness = Index(p.build())
            p.verify(witness)
            self.profiles[mode], self.by_mode[mode] = p, by
        stable = {frozenset(v) for v in assignments.values()}
        require(len(stable)==len(group), "indistinguishable stable units")
        studies = {m["id"]: m["genealogy"] for m in doc["matrices"]}
        self.tables = {studies[mid]: matrices[mid] for mid in model["matrices"]}
        for study,matrix in self.tables.items():
            selected = {r["sample"] for r in roster.values() if r["genealogy"]==study}
            require(selected==matrix.records.keys(), "matrix does not cover the projected study subtree")
        self._frontiers = {}

    def labels(self, mode, field, scope):
        by = defaultdict(dict)
        for m, item in self.roster.items():
            s = item["genealogy"]
            if s not in self.tables:
                continue
            r = self.tables[s].records[item["sample"]]
            if not r[field] or ("screened" in scope and r["possible_issues"]) or (
                    "direct" in scope and r["material_direct"]!="1"):
                continue
            by[self.by_mode[mode][m]][m] = int(r[field])
        require(by and all(len(set(v.values()))==1 for v in by.values()), "no coding or conflicting unit observations")
        return dict(by)

    def signatures(self, mode, field, scope):
        key = (mode,field,scope)
        if key not in self._frontiers:
            obs = {u:next(iter(v.values())) for u,v in self.labels(*key).items()}
            f = frontiers(self.profiles[mode],obs)
            self._frontiers[key] = len(obs),sum(obs.values()),f
        return self._frontiers[key]

    def grid(self):
        for mode,p in self.profiles.items():
            for field,scope in product(COLUMNS,SCOPES):
                n,y,f = self.signatures(mode,field,scope)
                for start,(gain,loss) in product((0,None,1), ((1,1),(2,1),(1,2))):
                    for val,states,pairs in classes(f,start,gain,loss):
                        yield dict(mode=mode,field=field,scope=scope,root="free" if start is None else start,
                                   gain=gain,loss=loss,units=len(p.leaves),coded=n,positive=y,signatures=len(f),
                                   minimum=val,root_states=",".join(map(str,states)),
                                   pairs=" ".join(f"{a}/{b}" for a,b in pairs))

    def compute(self, model):
        field,scope,states = (model[x] for x in ("field","scope","states"))
        allowed = model.get("root",states)
        start = states.index(allowed[0]) if len(allowed)==1 else None
        gain,loss = model["costs"][0][1],model["costs"][1][0]
        results = {}
        options = []
        for key,p in self.profiles.items():
            n,y,f = self.signatures(key,field,scope)
            kinds = []
            for val,choices,pairs in classes(f,start,gain,loss):
                options.append(set(pairs))
                kinds.append(dict(cost=val,root_states=[states[i] for i in choices],gains_losses=pairs))
            results[key] = dict(units=len(p.leaves),coded=n,positive=y,unknown=len(p.leaves)-n,classes=kinds)
        return dict(method=model["method"],model=model["id"],field=field,scope=scope,root=allowed,
                    costs=model["costs"],anchor=self.anchor,occurrences=len(self.roster),
                    possible=sorted(set.union(*options)),available_on_every_tree=sorted(set.intersection(*options)),
                    interpretation="Marginal sets of optimal gain/loss counts across trees. No topology frequencies.",
                    settings=results)


def families(doc, cache, matrices, base):
    groups, context = {}, {}
    for m in doc.get("reconstructions",()):
        if m["method"]=="joint_binary":
            key = (m["extent"],m["file"],m["digest"],m["anchor"],tuple(m["matrices"]))
            if key not in groups:
                groups[key] = Joint(m,doc,cache,matrices,base)
            context[m["id"]] = groups[key]
    return context
